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
LLM_CACHE = SUPP / ".llm_char_cache.jsonl"
FAST_CACHE = SUPP / ".fast_char_cache.jsonl"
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

def has_nums(val: str, n: int = 2) -> bool:
    return len(re.findall(r"\d+(?:[.,]\d+)?", val)) >= n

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

def parse_pdf_fast(args):
    tno, pdf_path = args
    records = []
    try:
        doc = pymupdf.open(pdf_path)
        pages = [(i + 1, p.get_text("text") or "") for i, p in enumerate(doc)]
        doc.close()
    except Exception:
        return tno, records

    for pno, ptxt in pages:
        raw_blocks = [re.sub(r"\s+", " ", b).strip() for b in re.split(r"\n\s*\n+", ptxt) if len(b.strip()) >= 20]
        for idx, blk in enumerate(raw_blocks):
            if re.search(r"\.{5,}\s*\d+", blk):
                continue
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

            if h_val and not has_nums(h_val, 2): h_val = ""
            if c13_val and not has_nums(c13_val, 2): c13_val = ""
            if ir_val and not has_nums(ir_val, 2): ir_val = ""
            if ms_val and not has_nums(ms_val, 1): ms_val = ""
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

            page_formulas = list(dict.fromkeys(norm_formula(x) for x in FORMULA_RE.findall(ptxt)))
            records.append({
                "thesis_id": tno,
                "compound_code": code_str,
                "formula_text": norm_formula(f_m.group(1)) if f_m else "",
                "page_formulas": page_formulas,
                "yield_pct": y_val,
                "mp_c": mp_val,
                "h_nmr": h_val,
                "c13_nmr": c13_val,
                "ftir_cm1": ir_val,
                "hrms_mz": ms_val,
                "page": pno,
            })
    return tno, records

def main():
    if not DB_XLSX.exists():
        return
    db = pd.read_excel(DB_XLSX)
    t_col = next((c for c in db.columns if "thesis" in c.lower() or "tez" in c.lower()), "thesis_id")
    s_col = next((c for c in db.columns if "smiles" in c.lower()), "smiles")
    i_col = next((c for c in db.columns if "inchikey" in c.lower()), "inchikey")
    id_col = next((c for c in db.columns if c.lower() in {"molecule_id", "id", "mol_id"}), None)
    yr_col = next((c for c in db.columns if "year" in c.lower() or "yil" in c.lower()), None)
    pg_col = next((c for c in db.columns if "page" in c.lower() or "sayfa" in c.lower()), None)

    db["tno"] = db[t_col].astype(str).apply(lambda x: re.sub(r"\D", "", x))
    extracted_tnos = set(db["tno"].unique())

    thesis_formula_map, thesis_mols_list, thesis_page_map = {}, {}, {}
    for idx, row in enumerate(db.itertuples()):
        tno = getattr(row, "tno")
        smi = str(getattr(row, s_col, "")).strip()
        ik = str(getattr(row, i_col, "")).strip()
        mol_id = str(getattr(row, id_col, "")).strip() if id_col else f"TR-{tno}-mol{idx+1}"
        yr = getattr(row, yr_col, "") if yr_col else ""
        pg = getattr(row, pg_col, None) if pg_col else None
        mol = Chem.MolFromSmiles(smi)
        form = rdMolDescriptors.CalcMolFormula(mol) if mol is not None else ""
        item = (mol_id, smi, ik, yr, form)
        thesis_mols_list.setdefault(tno, []).append(item)
        if pg is not None and pd.notna(pg):
            try:
                thesis_page_map.setdefault(tno, {}).setdefault(int(pg), []).append(item)
            except Exception:
                pass
        if form:
            thesis_formula_map.setdefault(tno, {}).setdefault(form, []).append(item)

    cache = {}
    for cp in (LLM_CACHE, FAST_CACHE):
        if cp.exists():
            with cp.open("r", encoding="utf-8") as f:
                for line in f:
                    try:
                        obj = json.loads(line)
                        if obj.get("records") or obj["tno"] not in cache:
                            cache[obj["tno"]] = obj["records"]
                    except Exception:
                        pass

    pdf_map = index_pdfs()
    to_scan = [(tno, pdf_map[tno]) for tno in sorted(extracted_tnos) if tno in pdf_map and tno not in cache]
    if to_scan:
        with ProcessPoolExecutor(max_workers=4) as ex, FAST_CACHE.open("a", encoding="utf-8") as cf:
            for tno, recs in ex.map(parse_pdf_fast, to_scan, chunksize=12):
                cache[tno] = recs
                cf.write(json.dumps({"tno": tno, "records": recs}, ensure_ascii=False) + "\n")

    all_recs, merged_linked = [], {}
    for tno, recs in cache.items():
        if tno not in extracted_tnos or not recs:
            continue
        f_map = thesis_formula_map.get(tno, {})
        p_map = thesis_page_map.get(tno, {})
        m_list = thesis_mols_list.get(tno, [])

        # Tez ici sayfa bazli benzersiz kapali formul indeksi
        by_pg_forms = {}
        all_thesis_forms = set()
        for r in recs:
            pg_i = int(r.get("page", 0))
            pfs = r.get("page_formulas") or ([r["formula_text"]] if r.get("formula_text") else [])
            for pf in pfs:
                if pf:
                    by_pg_forms.setdefault(pg_i, set()).add(pf)
                    all_thesis_forms.add(pf)

        unique_thesis_formula_hits = [
            pf for pf in all_thesis_forms if pf in f_map and len(f_map[pf]) == 1
        ]

        for r in recs:
            all_recs.append(r)
            ft = r.get("formula_text", "")
            pno = int(r.get("page", 0))
            matched, conf = None, ""

            if ft and ft in f_map:
                matched, conf = f_map[ft][0], "Block_Formula_Exact_Match"
            else:
                same_pg_hits = [pf for pf in by_pg_forms.get(pno, set()) if pf in f_map and len(f_map[pf]) == 1]
                if len(same_pg_hits) == 1:
                    matched, conf = f_map[same_pg_hits[0]][0], "Page_Unique_Formula_Match"
                else:
                    adj_forms = by_pg_forms.get(pno - 1, set()) | by_pg_forms.get(pno + 1, set())
                    adj_hits = [pf for pf in adj_forms if pf in f_map and len(f_map[pf]) == 1]
                    if len(adj_hits) == 1:
                        matched, conf = f_map[adj_hits[0]][0], "Adjacent_Page_Formula_Match"
                    elif pno in p_map and len(p_map[pno]) == 1:
                        matched, conf = p_map[pno][0], "Same_Page_Single_Molecule"
                    elif len(unique_thesis_formula_hits) == 1 and len(recs) == 1:
                        matched, conf = f_map[unique_thesis_formula_hits[0]][0], "Thesis_Unique_Formula_Match"
                    elif len(m_list) == 1:
                        matched, conf = m_list[0], "Single_Molecule_Thesis"

            if matched:
                mol_id, smi, ik, yr, form_rd = matched
                key = (tno, ik)
                if key not in merged_linked:
                    merged_linked[key] = {
                        "Molecule_ID": mol_id, "Thesis_ID": f"TR-{tno}", "Year": yr,
                        "Canonical_SMILES": smi, "InChIKey": ik, "Link_Method": conf,
                        "Matched_Formula": ft or form_rd, "Compound_Code": r.get("compound_code", ""),
                        "Yield_Pct": r.get("yield_pct", ""), "Melting_Point_C": r.get("mp_c", ""),
                        "H1_NMR": r.get("h_nmr", ""), "C13_NMR": r.get("c13_nmr", ""),
                        "FTIR_cm1": r.get("ftir_cm1", ""), "HRMS_mz": r.get("hrms_mz", ""),
                    }
                else:
                    cur = merged_linked[key]
                    for fld, rk in [("Compound_Code", "compound_code"), ("Yield_Pct", "yield_pct"), ("Melting_Point_C", "mp_c"), ("H1_NMR", "h_nmr"), ("C13_NMR", "c13_nmr"), ("FTIR_cm1", "ftir_cm1"), ("HRMS_mz", "hrms_mz")]:
                        if len(str(r.get(rk, ""))) > len(str(cur[fld])):
                            cur[fld] = r.get(rk, "")

    df_linked = pd.DataFrame(list(merged_linked.values()))
    df_all = pd.DataFrame(all_recs)
    summary_df = pd.DataFrame([
        {"Metric": "Scanned Finished Theses in ~/TrChemAtlas/tezler", "Count": len([t for t in cache if t in extracted_tnos])},
        {"Metric": "Clean Experimental Spectroscopic Blocks", "Count": len(df_all)},
        {"Metric": "Unique Canonical_SMILES Linked Records", "Count": len(df_linked)},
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
