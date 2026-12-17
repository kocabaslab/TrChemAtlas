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
S5_XLSX = BASE / "supplementary/Supplementary_Table_S5_Chemical_Characterization.xlsx"
SUPP = BASE / "supplementary"
CACHE_PATH = SUPP / ".bioactivity_cache.jsonl"
OUT_S6 = SUPP / "Supplementary_Table_S6_Compound_Bioactivity_Links.xlsx"

ENDPOINT_RE = re.compile(
    r"(?:\b(IC\s*[5₅][0₀]|K\s*[iᵢd]|EC\s*[5₅][0₀]|GI\s*[5₅][0₀]|LC\s*[5₅][0₀]|MIC|MBC|LD\s*[5₅][0₀])\b\s*(?:değer(?:i|leri)?|value[s]?)?\s*[=:≈<>≤≥]?\s*([<>≤≥~]?\s*\d+(?:[.,]\d+)?(?:\s*±\s*\d+(?:[.,]\d+)?)?)\s*(nM|µM|uM|mM|µg/mL|ug/mL|mg/mL|ng/mL))",
    re.I
)
TARGET_PAT = re.compile(
    r"\b(hCA\s*I{1,2}|CA\s*I{1,2}|karbonik\s+anhidraz\s*I{0,2}|AChE|BChE|asetilkolinesteraz|bütirilkolinesteraz|α-glikozidaz|alfa-glikozidaz|alpha-glucosidase|tirozinaz|tyrosinase|üreaz|urease|ksantin\s+oksidaz|glutatyon\s+redüktaz|aldolaz\s+redüktaz|paraoksonaz|PON1|COX-[12]|LOX|VEGFR-?2|EGFR|CDK\d?|kinaz|kinase|MCF-7|MDA-MB-231|A549|HeLa|HT-29|HCT-116|PC-3|DU-145|HepG2|Caco-2|SH-SY5Y|L929|HEK-293|BEAS-2B|S\.\s*aureus|E\.\s*coli|P\.\s*aeruginosa|B\.\s*subtilis|C\.\s*albicans|M\.\s*tuberculosis|Enterococcus|Klebsiella|Acinetobacter|Plasmodium\s+falciparum|P\.\s*falciparum|Trypanosoma\s+brucei|T\.\s*b\.\s*rhodesiense|Leishmania|DPPH|ABTS|FRAP|antimalaryal|antileishmanial|antiviral|antibakteriyel|antifungal|sitotoksik)\b",
    re.I
)
COMP_PAT = re.compile(
    r"(?:\[?\b(?:bileşik|compound|formül|formula|türev(?:i)?|derivative|ligand|kompleks|complex|kodlu|numaralı|no\.?)\s*([0-9]{1,3}[a-zA-Z]{0,2})\b\]?|\b([0-9]{1,2}[a-z])\b(?=[’']?(?:nın|nin|nun|nün|ın|in|un|ün|ye|ya|e|a|da|de|ta|te)?\s*(?:bileşiği|türevi|için|ile|nolu|kodlu|:|\(|IC|Ki|MIC|EC)))",
    re.I
)
LIT_CIT_RE = re.compile(r"(?:ve\s+ark\.|et\s+al\.|\((?:19|20)\d{2}\)|bildirmişlerdir|rapor\s+edilmiştir|saptamışlardır)", re.I)
STD_DRUG_RE = re.compile(r"\b(albendazol|mebendazol|pentamidin|metronidazol|kuinakrin|kinakrin|takrin|tacrine|galantamin|donepezil|asetazolamid|acetazolamide|akarboz|acarbose|kojik\s+asit|doksorubisin|doxorubicin|sisplatin|cisplatin|5-fluorourasil|askorbik\s+asit|trolox|BHT|BHA|α-tokoferol|ampisilin|siprofloksasin|gentamisin|flukonazol|ketokonazol|amfoterisin)\b", re.I)
FORMULA_RE = re.compile(r"\b(C\d{1,3}H\d{1,3}(?:[A-Z][a-z]?\d{0,3})*)\b")
BAD_CODES = {"1H", "13C", "19F", "31P", "00", "0"}

def clean_str(s: str) -> str:
    return ILLEGAL_CHARACTERS_RE.sub("", str(s)).strip()

def norm_ep(ep: str) -> str:
    return re.sub(r"\s+", "", ep).upper().replace("₅", "5").replace("₀", "0").replace("ᵢ", "I")

def norm_formula(f: str) -> str:
    return re.sub(r"\s+", "", str(f)).replace("₁", "1").replace("₂", "2").replace("₃", "3").replace("₄", "4").replace("₅", "5").replace("₆", "6").replace("₇", "7").replace("₈", "8").replace("₉", "9").replace("₀", "0")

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

def parse_bioactivity_pdf(args):
    tno, pdf_path = args
    records = []
    try:
        doc = pymupdf.open(pdf_path)
        pages_txt = [(i + 1, p.get_text("text")) for i, p in enumerate(doc)]
        doc.close()
    except Exception:
        return tno, records

    seen = set()
    for pno, txt in pages_txt:
        clean = " ".join(txt.split())
        if not clean:
            continue
        for m in ENDPOINT_RE.finditer(clean):
            ep_type = norm_ep(m.group(1))
            val_raw = m.group(2).strip().replace(",", ".")
            unit = m.group(3).strip().replace("uM", "µM").replace("ug/mL", "µg/mL")
            start, end = m.span()
            win_before = clean[max(0, start - 220):start]
            win_full = clean[max(0, start - 280):min(len(clean), end + 200)]

            comps = [g1 or g2 for g1, g2 in COMP_PAT.findall(win_before) if (g1 or g2)]
            comp_label = comps[-1] if comps else ""
            if comp_label.upper() in BAD_CODES:
                comp_label = ""
            if not comp_label:
                comp_label = "Unspecified / Series"

            targs = [t.strip() for t in TARGET_PAT.findall(win_full)]
            target_label = targs[-1] if targs else "General Bioassay"

            std_m = STD_DRUG_RE.search(win_before[-120:])
            if std_m:
                role = f"Reference_Control ({std_m.group(1)})"
            elif LIT_CIT_RE.search(win_full):
                role = "Literature_Review_Citation"
            else:
                role = "Thesis_Synthesized_Compound"

            f_m = FORMULA_RE.search(win_full)
            form_txt = norm_formula(f_m.group(1)) if f_m else ""

            key = (tno, comp_label, target_label, ep_type, val_raw, unit)
            if key in seen:
                continue
            seen.add(key)

            records.append({
                "thesis_id": tno,
                "record_role": role,
                "compound_label": clean_str(comp_label),
                "biological_target": clean_str(target_label),
                "endpoint_type": ep_type,
                "potency_value": clean_str(val_raw),
                "unit": clean_str(unit),
                "formula_text": form_txt,
                "page": pno,
                "context_snippet": clean_str(win_full[:260]),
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
    pg_col = next((c for c in db.columns if "page" in c.lower() or "sayfa" in c.lower()), None)

    db["tno"] = db[t_col].astype(str).apply(lambda x: re.sub(r"\D", "", x))
    extracted_tnos = set(db["tno"].unique())

    thesis_formula_map = {}
    thesis_mols_list = {}
    thesis_page_map = {}
    for idx, row in enumerate(db.itertuples()):
        tno = getattr(row, "tno")
        smi = str(getattr(row, s_col, "")).strip()
        ik = str(getattr(row, i_col, "")).strip()
        mol_id = str(getattr(row, id_col, "")).strip() if id_col else f"TR-{tno}-mol{idx+1}"
        yr = getattr(row, yr_col, "") if yr_col else ""
        pg = getattr(row, pg_col, None) if pg_col else None
        thesis_mols_list.setdefault(tno, []).append((mol_id, smi, ik, yr))
        if pg is not None and pd.notna(pg):
            try:
                thesis_page_map.setdefault(tno, {}).setdefault(int(pg), []).append((mol_id, smi, ik, yr))
            except Exception:
                pass
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        form = rdMolDescriptors.CalcMolFormula(mol)
        thesis_formula_map.setdefault(tno, {}).setdefault(form, []).append((mol_id, smi, ik, yr))

    code_bridge = {}
    if S5_XLSX.exists():
        try:
            s5_df = pd.read_excel(S5_XLSX, sheet_name="SMILES_Linked_Characterization")
            for r in s5_df.itertuples():
                tno = re.sub(r"\D", "", str(getattr(r, "Thesis_ID", "")))
                cc = str(getattr(r, "Compound_Code", "")).strip().lower()
                if tno and cc and cc != "nan":
                    code_bridge[(tno, cc)] = (
                        str(getattr(r, "Molecule_ID", "")),
                        str(getattr(r, "Canonical_SMILES", "")),
                        str(getattr(r, "InChIKey", "")),
                        getattr(r, "Year", ""),
                    )
        except Exception:
            pass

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
    print(f"[*] Biyoaktivite icin taranacak yeni tez PDF sayisi: {len(to_scan):,} (Onbellekte hazir: {len(cache):,})")

    if to_scan:
        with ProcessPoolExecutor(max_workers=4) as ex, CACHE_PATH.open("a", encoding="utf-8") as cf:
            for tno, recs in ex.map(parse_bioactivity_pdf, to_scan, chunksize=10):
                cache[tno] = recs
                cf.write(json.dumps({"tno": tno, "records": recs}, ensure_ascii=False) + "\n")

    rows = []
    for tno, recs in cache.items():
        if tno not in extracted_tnos or not recs:
            continue
        f_map = thesis_formula_map.get(tno, {})
        m_list = thesis_mols_list.get(tno, [])
        p_map = thesis_page_map.get(tno, {})
        for r in recs:
            ft = r.get("formula_text", "")
            cc_low = r.get("compound_label", "").strip().lower()
            pno = int(r.get("page", 0))
            if ft and ft in f_map:
                mol_id, smi, ik, yr = f_map[ft][0]
                conf = "Formula_Exact_Match"
            elif (tno, cc_low) in code_bridge:
                mol_id, smi, ik, yr = code_bridge[(tno, cc_low)]
                conf = "S5_CompoundCode_Exact_Match"
            elif pno in p_map and len(p_map[pno]) == 1:
                mol_id, smi, ik, yr = p_map[pno][0]
                conf = "Same_Page_Single_Molecule"
            elif len(m_list) == 1:
                mol_id, smi, ik, yr = m_list[0]
                conf = "Single_Molecule_Thesis"
            elif m_list:
                mol_id, smi, ik, yr = m_list[0][0], m_list[0][1], m_list[0][2], m_list[0][3]
                conf = f"Thesis_Series_Pool ({len(m_list)} mols)"
            else:
                mol_id, smi, ik, yr, conf = "", "", "", "", "Unmatched"

            rows.append({
                "Year": yr,
                "Thesis_ID": f"TR-{tno}",
                "Record_Role": r["record_role"],
                "Molecule_ID": mol_id,
                "Canonical_SMILES": smi,
                "InChIKey": ik,
                "Match_Confidence": conf,
                "Compound_Label": r["compound_label"],
                "Biological_Target": r["biological_target"],
                "Endpoint_Type": r["endpoint_type"],
                "Potency_Value": r["potency_value"],
                "Unit": r["unit"],
                "Page": pno,
                "Context_Snippet": r["context_snippet"],
            })

    df_s6 = pd.DataFrame(rows)
    if not df_s6.empty:
        targ_df = (
            df_s6.groupby("Biological_Target")
            .agg(Endpoint_Records=("Thesis_ID", "count"), Unique_Theses=("Thesis_ID", "nunique"))
            .reset_index()
            .sort_values("Endpoint_Records", ascending=False)
        )
        cov_df = pd.DataFrame([
            {"Metric": "Scanned Finished Theses in ~/TrChemAtlas/tezler", "Count": len([t for t in cache if t in extracted_tnos])},
            {"Metric": "Theses with Quantitative Bioactivity (IC50/Ki/MIC/EC50)", "Count": int(df_s6["Thesis_ID"].nunique())},
            {"Metric": "Total Extracted Compound-Target-Endpoint Records", "Count": len(df_s6)},
            {"Metric": "Thesis-Synthesized Compound Records (vs Literature/Control)", "Count": int((df_s6["Record_Role"] == "Thesis_Synthesized_Compound").sum())},
            {"Metric": "Direct Molecule-Level SMILES Links", "Count": int(df_s6["Match_Confidence"].isin(["Formula_Exact_Match", "S5_CompoundCode_Exact_Match", "Same_Page_Single_Molecule", "Single_Molecule_Thesis"]).sum())},
            {"Metric": "Thesis-Series Linked Records", "Count": int(df_s6["Match_Confidence"].str.startswith("Thesis_Series_Pool").sum())},
        ])
    else:
        targ_df = pd.DataFrame()
        cov_df = pd.DataFrame()

    with pd.ExcelWriter(OUT_S6, engine="openpyxl") as writer:
        df_s6.to_excel(writer, sheet_name="Bioactivity_Endpoints", index=False)
        targ_df.to_excel(writer, sheet_name="Target_Summary", index=False)
        cov_df.to_excel(writer, sheet_name="Coverage_Summary", index=False)

    print(f"[+] S6 Tamamlandi -> {OUT_S6}")
    if not cov_df.empty:
        print(cov_df.to_string(index=False))

if __name__ == "__main__":
    main()
