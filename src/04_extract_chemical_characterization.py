import json
import re
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import pandas as pd
import pymupdf
from openpyxl.cell.cell import ILLEGAL_CHARACTERS_RE
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

BASE = Path.home() / "TrChemAtlas"
TEZ_DIR = BASE / "tezler"
DB_XLSX = BASE / "docs/data/TrChemAtlas_Extracted_Database.xlsx"
SUPP = BASE / "supplementary"
SUPP.mkdir(parents=True, exist_ok=True)
CACHE_PATH = SUPP / ".chem_char_cache.jsonl"
OUT_S5 = SUPP / "Supplementary_Table_S5_Chemical_Characterization.xlsx"

FORMULA_RE = re.compile(r"\b(C\d{1,3}H\d{1,3}(?:[A-Z][a-z]?\d{0,3})*)\b")
CODE_RE = re.compile(r"(?:Bileşik|Compound|Ligand|Kompleks|Complex|Türevi|Derivative|No\.?)\s*\(?([0-9]{1,3}[a-zA-Z]{0,2})\)?", re.I)
HNMR_RE = re.compile(r"(?:1H|¹H)\s*-?\s*NMR\s*(?:\(([^)]+)\))?\s*[:\-]?\s*(?:δ\s*=?)?\s*([0-9.,;\-\s\(\)a-zA-Z=HzJppmδ]{20,420})", re.I)
CNMR_RE = re.compile(r"(?:13C|¹³C)\s*-?\s*NMR\s*(?:\(([^)]+)\))?\s*[:\-]?\s*(?:δ\s*=?)?\s*([0-9.,;\-\s\(\)a-zA-Z=HzJppmδ]{20,420})", re.I)
FTIR_RE = re.compile(r"(?:FT-?IR|IR)\s*(?:\([^)]+\))?\s*[:\-]?\s*([0-9.,;\-\s\(\)a-zA-Z=/]{12,260}cm\s*[−-]?1)", re.I)
HRMS_RE = re.compile(r"(?:HRMS|ESI-?MS|LC-?MS|MALDI(?:-?TOF)?|EI-?MS|FAB-?MS|MS)\s*(?:\([^)]+\))?\s*[:\-]?\s*([0-9.,\s\(\)\[\]\+\-MNaKHm/z:=]{8,180})", re.I)
YIELD_RE = re.compile(r"(?:(?:Verim|Yield)\s*[:\-=]?\s*%?\s*(\d{1,3}(?:[.,]\d{1,2})?)\s*%|%\s*(\d{1,3}(?:[.,]\d{1,2})?)\s*(?:verim|yield))", re.I)
MP_RE = re.compile(r"(?:E\.\s*N\.|Erime\s+[Nn]oktası|m\.\s*p\.|mp)\s*[:\-=]?\s*(\d{2,3}(?:\s*[-–]\s*\d{2,3})?)\s*°?\s*C", re.I)
BAD_CODES = {"1H", "13C", "19F", "31P", "11B", "29SI", "00", "0", "1", "2", "3", "4", "5", "6", "7", "8", "9", "10"}

def norm_formula(f: str) -> str:
    return re.sub(r"\s+", "", str(f)).replace("₁", "1").replace("₂", "2").replace("₃", "3").replace("₄", "4").replace("₅", "5").replace("₆", "6").replace("₇", "7").replace("₈", "8").replace("₉", "9").replace("₀", "0")

def clean_str(s: str) -> str:
    return ILLEGAL_CHARACTERS_RE.sub("", str(s)).strip()

def is_toc_or_noise(txt: str) -> bool:
    if re.search(r"\.{5,}\s*\d+", txt):
        return True
    if re.search(r"\b(?:Ek|Appendix|Şekil|Figure|Tablo|Table)\s*[A-Z0-9.\-]{1,8}\s*$", txt, re.I):
        return True
    return False

def has_numeric_peaks(val: str, min_nums: int = 2) -> bool:
    nums = re.findall(r"\d+(?:[.,]\d+)?", val)
    return len(nums) >= min_nums

def index_pdfs():
    by_tno = {}
    if not TEZ_DIR.exists():
        return by_tno
    for p in TEZ_DIR.rglob("*.pdf"):
        if "_active" in str(p):
            continue
        tno = re.sub(r"\D", "", p.stem)
        if tno and tno not in by_tno:
            by_tno[tno] = str(p)
    return by_tno

def parse_single_pdf(args):
    tno, pdf_path = args
    records = []
    try:
        doc = pymupdf.open(pdf_path)
        full_txt = "\n".join(page.get_text("text") for page in doc)
        doc.close()
    except Exception:
        return tno, records

    raw_blocks = [re.sub(r"\s+", " ", b).strip() for b in re.split(r"\n\s*\n+", full_txt) if len(b.strip()) >= 20]
    for idx, blk in enumerate(raw_blocks):
        if is_toc_or_noise(blk):
            continue
        # Ust baslik blogunu da baglama dahil et (kapali formul ve bilesik kodu genelde 1 blok ustte olur)
        prev_hdr = raw_blocks[idx - 1][-180:] if idx > 0 and len(raw_blocks[idx - 1]) < 240 else ""
        ctx = f"{prev_hdr} {blk}".strip()

        h_m = HNMR_RE.search(blk)
        c13_m = CNMR_RE.search(blk)
        ir_m = FTIR_RE.search(blk)
        ms_m = HRMS_RE.search(blk)

        h_val = clean_str((f"({h_m.group(1)}) {h_m.group(2)}" if h_m.group(1) else h_m.group(2))[:360]) if h_m else ""
        c13_val = clean_str((f"({c13_m.group(1)}) {c13_m.group(2)}" if c13_m.group(1) else c13_m.group(2))[:360]) if c13_m else ""
        ir_val = clean_str(ir_m.group(1)[:240]) if ir_m else ""
        ms_val = clean_str(ms_m.group(1)[:180]) if ms_m else ""

        if h_val and not has_numeric_peaks(h_val, 2):
            h_val = ""
        if c13_val and not has_numeric_peaks(c13_val, 2):
            c13_val = ""
        if ir_val and not has_numeric_peaks(ir_val, 2):
            ir_val = ""
        if ms_val and not has_numeric_peaks(ms_val, 1):
            ms_val = ""

        if not (h_val or c13_val or ir_val or ms_val):
            continue

        f_m = FORMULA_RE.search(ctx)
        c_m = CODE_RE.search(ctx[:220])
        code_str = clean_str(c_m.group(1)) if c_m else ""
        if code_str.upper() in BAD_CODES:
            code_str = ""

        y_m = YIELD_RE.search(ctx)
        y_raw = (y_m.group(1) or y_m.group(2)).replace(",", ".") if y_m else ""
        try:
            y_val = f"{float(y_raw):.1f}" if y_raw and 1.0 <= float(y_raw) <= 100.0 else ""
        except ValueError:
            y_val = ""

        mp_m = MP_RE.search(ctx)
        mp_val = clean_str(mp_m.group(1)) if mp_m else ""

        records.append({
            "thesis_id": tno,
            "compound_code": code_str,
            "formula_text": norm_formula(f_m.group(1)) if f_m else "",
            "yield_pct": y_val,
            "mp_c": mp_val,
            "h_nmr": h_val,
            "c13_nmr": c13_val,
            "ftir_cm1": ir_val,
            "hrms_mz": ms_val,
        })
    return tno, records

def main():
    if not DB_XLSX.exists():
        print("[!] TrChemAtlas_Extracted_Database.xlsx bulunamadi.")
        return

    db = pd.read_excel(DB_XLSX)
    t_col = next((c for c in db.columns if "thesis" in c.lower() or "tez" in c.lower()), "thesis_id")
    s_col = next((c for c in db.columns if "smiles" in c.lower()), "smiles")
    i_col = next((c for c in db.columns if "inchikey" in c.lower()), "inchikey")
    id_col = next((c for c in db.columns if c.lower() in {"molecule_id", "id", "mol_id"}), None)
    yr_col = next((c for c in db.columns if "year" in c.lower() or "yil" in c.lower()), None)

    db["tno"] = db[t_col].astype(str).apply(lambda x: re.sub(r"\D", "", x))
    extracted_tnos = set(db["tno"].unique())

    thesis_formula_map = {}
    for idx, row in enumerate(db.itertuples()):
        tno = getattr(row, "tno")
        smi = str(getattr(row, s_col, "")).strip()
        ik = str(getattr(row, i_col, "")).strip()
        mol_id = str(getattr(row, id_col, "")).strip() if id_col else f"TR-{tno}-mol{idx+1}"
        yr = getattr(row, yr_col, "") if yr_col else ""
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        form = rdMolDescriptors.CalcMolFormula(mol)
        thesis_formula_map.setdefault(tno, {}).setdefault(form, []).append((mol_id, smi, ik, yr))

    cache = {}
    if CACHE_PATH.exists():
        with CACHE_PATH.open("r", encoding="utf-8") as f:
            for line in f:
                try:
                    obj = json.loads(line)
                    cache[obj["tno"]] = obj["records"]
                except Exception:
                    pass

    pdf_map = index_pdfs()
    to_scan = [(tno, pdf_map[tno]) for tno in sorted(extracted_tnos) if tno in pdf_map and tno not in cache]
    print(f"[*] Karakterizasyon icin taranacak yeni tez PDF sayisi: {len(to_scan):,} (Onbellekte hazir: {len(cache):,})")

    if to_scan:
        with ProcessPoolExecutor(max_workers=4) as ex, CACHE_PATH.open("a", encoding="utf-8") as cf:
            for tno, recs in ex.map(parse_single_pdf, to_scan, chunksize=10):
                cache[tno] = recs
                cf.write(json.dumps({"tno": tno, "records": recs}, ensure_ascii=False) + "\n")

    all_recs = []
    merged_linked = {}
    for tno, recs in cache.items():
        if tno not in extracted_tnos:
            continue
        f_map = thesis_formula_map.get(tno, {})
        for r in recs:
            all_recs.append(r)
            ft = r.get("formula_text", "")
            if ft and ft in f_map:
                mol_id, smi, ik, yr = f_map[ft][0]
                key = (tno, ik)
                if key not in merged_linked:
                    merged_linked[key] = {
                        "Molecule_ID": mol_id,
                        "Thesis_ID": f"TR-{tno}",
                        "Year": yr,
                        "Canonical_SMILES": smi,
                        "InChIKey": ik,
                        "Matched_Formula": ft,
                        "Compound_Code": r["compound_code"],
                        "Yield_Pct": r["yield_pct"],
                        "Melting_Point_C": r["mp_c"],
                        "H1_NMR": r["h_nmr"],
                        "C13_NMR": r["c13_nmr"],
                        "FTIR_cm1": r["ftir_cm1"],
                        "HRMS_mz": r["hrms_mz"],
                    }
                else:
                    cur = merged_linked[key]
                    for fld, rk in [("Compound_Code", "compound_code"), ("Yield_Pct", "yield_pct"), ("Melting_Point_C", "mp_c"), ("H1_NMR", "h_nmr"), ("C13_NMR", "c13_nmr"), ("FTIR_cm1", "ftir_cm1"), ("HRMS_mz", "hrms_mz")]:
                        if len(str(r[rk])) > len(str(cur[fld])):
                            cur[fld] = r[rk]

    df_linked = pd.DataFrame(list(merged_linked.values()))
    df_all = pd.DataFrame(all_recs)
    summary_df = pd.DataFrame([
        {"Metric": "Scanned Finished Theses in ~/TrChemAtlas/tezler", "Count": len([t for t in cache if t in extracted_tnos])},
        {"Metric": "Clean Experimental Spectroscopic Blocks", "Count": len(df_all)},
        {"Metric": "Unique Canonical_SMILES Linked via Formula", "Count": len(df_linked)},
        {"Metric": "SMILES-Linked Records with 1H NMR", "Count": int((df_linked["H1_NMR"] != "").sum()) if not df_linked.empty else 0},
        {"Metric": "SMILES-Linked Records with 13C NMR", "Count": int((df_linked["C13_NMR"] != "").sum()) if not df_linked.empty else 0},
        {"Metric": "SMILES-Linked Records with FTIR", "Count": int((df_linked["FTIR_cm1"] != "").sum()) if not df_linked.empty else 0},
        {"Metric": "SMILES-Linked Records with HRMS/MS", "Count": int((df_linked["HRMS_mz"] != "").sum()) if not df_linked.empty else 0},
        {"Metric": "SMILES-Linked Records with Yield (%)", "Count": int((df_linked["Yield_Pct"] != "").sum()) if not df_linked.empty else 0},
        {"Metric": "SMILES-Linked Records with Melting Point (C)", "Count": int((df_linked["Melting_Point_C"] != "").sum()) if not df_linked.empty else 0},
    ])

    with pd.ExcelWriter(OUT_S5, engine="openpyxl") as writer:
        df_linked.to_excel(writer, sheet_name="SMILES_Linked_Characterization", index=False)
        df_all.to_excel(writer, sheet_name="Thesis_Level_Spectra", index=False)
        summary_df.to_excel(writer, sheet_name="Coverage_Summary", index=False)

    print(f"[+] S5 Tamamlandi -> {OUT_S5}")
    print(summary_df.to_string(index=False))

if __name__ == "__main__":
    main()
