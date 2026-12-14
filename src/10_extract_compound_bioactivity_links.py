import re
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import pymupdf
import pandas as pd

BASE = Path.home() / "TrChemAtlas"
TEZ_DIR = BASE / "tezler"
SUPP = BASE / "supplementary"
S3_PATH = SUPP / "Supplementary_Table_S3_Bioactivity_Characterization.xlsx"
OUT_S4 = SUPP / "Supplementary_Table_S4_Compound_Bioactivity_Links.xlsx"

ENDPOINT_RE = re.compile(
    r"\b(IC50|IC₅₀|Ki|Kd|EC50|EC₅₀|MIC|MBC|LD50)\b\s*(?:değer(?:i|leri)?|value[s]?)?\s*[=:≈<>≤≥]?\s*(\d+(?:[.,]\d+)?(?:\s*±\s*\d+(?:[.,]\d+)?)?)\s*(nM|µM|uM|mM|µg/mL|ug/mL|mg/mL|ng/mL)",
    re.I
)
TARGET_PAT = re.compile(
    r"\b(hCA\s*I{1,2}|CA\s*I{1,2}|karbonik\s+anhidraz\s*I{0,2}|AChE|BChE|asetilkolinesteraz|bütirilkolinesteraz|α-glikozidaz|alfa-glikozidaz|alpha-glucosidase|tirozinaz|tyrosinase|üreaz|urease|ksantin\s+oksidaz|glutatyon\s+redüktaz|aldolaz\s+redüktaz|paraoksonaz|PON1|COX-[12]|LOX|VEGFR-?2|EGFR|CDK\d?|kinaz|kinase|MCF-7|MDA-MB-231|A549|HeLa|HT-29|HCT-116|PC-3|DU-145|HepG2|Caco-2|SH-SY5Y|L929|HEK-293|BEAS-2B|S\.\s*aureus|E\.\s*coli|P\.\s*aeruginosa|B\.\s*subtilis|C\.\s*albicans|M\.\s*tuberculosis)\b",
    re.I
)
COMP_PAT = re.compile(
    r"(?:\b(?:bileşik|compound|türev(?:i)?|derivative|kodlu|numaralı|no\.?)\s*([0-9]{1,3}[a-zA-Z]{0,3})\b|\b([0-9]{1,2}[a-z])\b(?=\s*(?:bileşiği|türevi|için|ile|nolu|kodlu|:|\(|IC50|Ki|MIC)))",
    re.I
)

def process_thesis(row_dict: dict) -> list:
    tid_str = str(row_dict["Thesis_ID"])
    tid_num = re.sub(r"\D", "", tid_str)
    yr = int(row_dict["Year"])
    fname = str(row_dict["File"])
    pdf_path = TEZ_DIR / str(yr) / fname
    if not pdf_path.exists():
        matches = list(TEZ_DIR.rglob(fname))
        if not matches:
            return []
        pdf_path = matches[0]

    try:
        doc = pymupdf.open(pdf_path)
        pages_txt = [(i + 1, p.get_text("text")) for i, p in enumerate(doc)]
        doc.close()
    except Exception:
        return []

    results = []
    seen = set()
    for pno, txt in pages_txt:
        clean = " ".join(txt.split())
        if not clean:
            continue
        for m in ENDPOINT_RE.finditer(clean):
            ep_type = m.group(1).upper().replace("₅₀", "50")
            val_raw = m.group(2).strip()
            unit = m.group(3).strip().replace("uM", "µM").replace("ug/mL", "µg/mL")
            start, end = m.span()
            win_before = clean[max(0, start - 220):start]
            win_full = clean[max(0, start - 240):min(len(clean), end + 160)]

            # En yakin bileşik kodunu bul (ornegin 4a, 12b, Bileşik 5)
            comps = [g1 or g2 for g1, g2 in COMP_PAT.findall(win_before) if (g1 or g2)]
            comp_label = comps[-1] if comps else "Unspecified / Series"

            # En yakin biyolojik hedefi bul
            targs = [t.strip() for t in TARGET_PAT.findall(win_full)]
            target_label = targs[-1] if targs else str(row_dict.get("Biological_Targets_Assays", "")).split(";")[0].strip() or "General Bioassay"

            key = (tid_str, comp_label, target_label, ep_type, val_raw, unit)
            if key in seen:
                continue
            seen.add(key)

            results.append({
                "Year": yr,
                "Thesis_ID": tid_str,
                "Compound_Label": comp_label,
                "Biological_Target": target_label,
                "Endpoint_Type": ep_type,
                "Potency_Value": val_raw,
                "Unit": unit,
                "Page": pno,
                "Context_Snippet": win_full[:260]
            })
    return results

if __name__ == "__main__":
    s3 = pd.read_excel(S3_PATH)
    sub = s3[s3["Bioactivity_Endpoints"].fillna("") != ""].copy()
    print(f"[*] Sayisal IC50/Ki/MIC bulunan {len(sub)} tezde bilesik-hedef-potens cikarimi basliyor (6 cekirdek)...")

    with ProcessPoolExecutor(max_workers=6) as ex:
        nested = list(ex.map(process_thesis, sub.to_dict("records"), chunksize=15))

    flat = [item for grp in nested for item in grp]
    df_s4 = pd.DataFrame(flat)

    # Mevcut cikarilmis moleküllerle (Thesis_ID uzerinden) eslesen benzersiz SMILES sayisini ekle
    mol_files = sorted(SUPP.glob("*Molecules*.xlsx"))
    if mol_files and len(df_s4) > 0:
        mols = pd.concat([pd.read_excel(f) for f in mol_files], ignore_index=True)
        id_col = "Thesis_ID" if "Thesis_ID" in mols.columns else "Tez_No"
        mols["Norm_ID"] = mols[id_col].astype(str).apply(lambda x: "TR-" + re.sub(r"\D", "", x))
        mols_u = mols.drop_duplicates(subset=["InChIKey"])
        cnt_map = mols_u.groupby("Norm_ID").size().to_dict()
        smi_map = mols_u.groupby("Norm_ID")["Canonical_SMILES"].first().to_dict()
        df_s4["Extracted_Thesis_Molecules"] = df_s4["Thesis_ID"].map(cnt_map).fillna(0).astype(int)
        df_s4["Representative_SMILES"] = df_s4["Thesis_ID"].map(smi_map).fillna("")

    from openpyxl.cell.cell import ILLEGAL_CHARACTERS_RE
    for col in df_s4.select_dtypes(include=["object"]).columns:
        df_s4[col] = df_s4[col].astype(str).apply(lambda s: ILLEGAL_CHARACTERS_RE.sub("", s))
    df_s4.to_excel(OUT_S4, index=False)
    print(f"[+] Tamamlandi -> {OUT_S4}")
    print(f"    - Toplam bilesik-hedef-aktivite kaydi : {len(df_s4):,}")
    if len(df_s4) > 0:
        print(f"    - Kapsanan benzersiz tez sayisi       : {df_s4['Thesis_ID'].nunique():,}")
        print(f"    - En sik 10 biyolojik hedef           :")
        print(df_s4["Biological_Target"].value_counts().head(10).to_string())
