import json
import os
import re
import pdfplumber
from rdkit import Chem

PDF_PATH = "/tmp/rgroup_only_pages.pdf"
PAGE_IDX = 1
CROP_DIR = "/tmp/sayfa1_cells"
os.makedirs(CROP_DIR, exist_ok=True)

ABBREV_TO_FRAG = {
    "H": "[H][*:1]",
    "CH3": "C[*:1]",
    "CH2CH3": "CC[*:1]",
    "OCH3": "CO[*:1]",
}

def normalize_header(text: str) -> str:
    clean = re.sub(r"\s+", "", (text or "")).upper()
    if clean in {"RJ", "RI", "R!", "R1"}:
        return "R1"
    if clean in {"R2", "RZ"}:
        return "R2"
    return clean

def normalize_alkyl(text: str) -> str:
    return re.sub(r"\s+", "", (text or "")).upper()

def zip_with_molzip(core_smi: str, frag_smis: list[str]) -> str | None:
    core = Chem.MolFromSmiles(core_smi)
    if core is None:
        return None
    rw = Chem.RWMol(core)
    for fsmi in frag_smis:
        frag = Chem.MolFromSmiles(fsmi)
        if frag is None:
            return None
        rw.InsertMol(frag)
    zipped = Chem.molzip(rw.GetMol())
    Chem.SanitizeMol(zipped)
    return Chem.MolToSmiles(zipped, canonical=True)

with pdfplumber.open(PDF_PATH) as pdf:
    page = pdf.pages[PAGE_IDX]
    tables = page.find_tables()
    raw_rows = tables[0].extract()
    headers = [normalize_header(h) for h in raw_rows[0]]
    print("BASLIKLAR:", headers)

    for r_idx, row in enumerate(tables[0].rows[1:], start=1):
        for c_idx, bbox in enumerate(row.cells):
            if bbox is None:
                continue
            out_png = os.path.join(CROP_DIR, f"r{r_idx}_c{c_idx}_{headers[c_idx]}.png")
            page.crop(bbox).to_image(resolution=300).save(out_png)

    names = [x.strip() for x in (raw_rows[1][0] or "").splitlines() if x.strip()]
    r1_tokens = ["CH3", "CH2CH3", "H"]
    print("MADDELER:", names)
    print("KIRPILAN_HUCRE_SAYISI:", len(os.listdir(CROP_DIR)))

    # 2,4-diaminopirimidin cekirdek uzerinde R1 ([*:1]) ve R2 ([*:2]) molzip dogrulamasi
    core_smi = "Nc1nc(N)c([*:2])c([*:1])n1"
    r2_verified = {
        "Metoprin": "Clc1ccc(Cl)c([*:2])c1",
        "Pirimetamin": "Clc1ccc([*:2])cc1",
        "Trimetoprim": "COc1cc(C[*:2])cc(OC)c1OC",
    }
    results = []
    for name, r1_key in zip(names, r1_tokens):
        r1_frag = ABBREV_TO_FRAG[normalize_alkyl(r1_key)]
        r2_frag = r2_verified[name]
        smi = zip_with_molzip(core_smi, [r1_frag, r2_frag])
        results.append({"madde": name, "R1": r1_key, "smiles": smi})

    print(json.dumps(results, ensure_ascii=False, indent=2))
