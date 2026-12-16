import re
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import pymupdf
import pandas as pd

TEZ_DIR = Path.home() / "TrChemAtlas/tezler"
OUT_XLSX = Path.home() / "TrChemAtlas/supplementary/Supplementary_Table_S3_Bioactivity_Characterization.xlsx"

IC50_RE = re.compile(r"(?:IC50|Ki|Kd|EC50|MIC|MBC|LD50)\s*[=:≈<>≤≥]?\s*(\d+(?:[.,]\d+)?\s*(?:µM|uM|nM|mM|µg/mL|ug/mL|mg/mL))", re.I)
YIELD_RE = re.compile(r"(?:verim|yield)\s*[=:≈]?\s*%?\s*(\d{2}(?:[.,]\d+)?)\s*%?", re.I)
MP_RE = re.compile(r"(?:e\.?\s*n\.?|erime\s+noktas[ıi]|m\.?\s*p\.?|melting\s+point)\s*[=:≈]?\s*(\d{2,3}(?:-\d{2,3})?\s*°?\s*C)", re.I)
SPEC_RE = re.compile(r"\b(1H[\s-]?NMR|13C[\s-]?NMR|19F[\s-]?NMR|31P[\s-]?NMR|DEPT|COSY|HSQC|HMBC|HRMS|LC-MS|GC-MS|MALDI|FT-IR|IR|UV-Vis|XRD|X-ray|TGA|DSC|Elementel Analiz|Elemental Analysis)\b", re.I)
TARGET_RE = re.compile(r"\b(hCA\s*I{1,2}|karbonik\s+anhidraz|AChE|BChE|asetilkolinesteraz|bütirilkolinesteraz|glikozidaz|glucosidase|tirozinaz|tyrosinase|üreaz|urease|kinaz|kinase|MCF-7|A549|HeLa|HT-29|PC-3|HepG2|Caco-2|L929|MTT|DPPH|ABTS|FRAP|antimikrobiyal|antibakteriyel|antifungal|antikanser|sitotoksik)\b", re.I)

def parse_pdf(pdf_path: Path) -> dict:
    p_name = pdf_path.parent.name
    yil = int(p_name) if p_name.isdigit() else 0
    if yil == 0:
        m_fn = re.search(r"(19\d{2}|20\d{2})", pdf_path.name)
        yil = int(m_fn.group(1)) if m_fn else 0
    tez_no = re.sub(r"\D", "", pdf_path.stem) or pdf_path.stem

    try:
        doc = pymupdf.open(pdf_path)
        pages = len(doc)
        text = "\n".join(page.get_text("text") for page in doc)
        doc.close()
    except Exception:
        return {"Year": yil, "Thesis_ID": f"TR-{tez_no}", "File": pdf_path.name, "Pages": 0, "Text_Chars": 0}

    ic50_hits = sorted(set(" ".join(m.group(0).split()) for m in IC50_RE.finditer(text)))[:20]
    yields = [float(m.group(1).replace(",", ".")) for m in YIELD_RE.finditer(text) if 10 <= float(m.group(1).replace(",", ".")) <= 100]
    mps = sorted(set(" ".join(m.group(0).split()) for m in MP_RE.finditer(text)))[:10]
    specs = sorted(set(m.group(1).upper().replace(" ", "-") for m in SPEC_RE.finditer(text)))
    targets = sorted(set(" ".join(m.group(0).split()) for m in TARGET_RE.finditer(text)))[:15]

    return {
        "Year": yil,
        "Thesis_ID": f"TR-{tez_no}",
        "File": pdf_path.name,
        "Pages": pages,
        "Text_Chars": len(text),
        "Spectroscopy_Methods": ", ".join(specs),
        "Yield_Count": len(yields),
        "Mean_Yield_Pct": round(sum(yields) / len(yields), 1) if yields else None,
        "Melting_Points": "; ".join(mps),
        "Biological_Targets_Assays": "; ".join(targets),
        "Bioactivity_Endpoints": "; ".join(ic50_hits),
    }

if __name__ == "__main__":
    pdfs = sorted(TEZ_DIR.rglob("*.pdf"))
    print(f"[*] {len(pdfs):,} PDF uzerinde dusuk oncelikli paralel aktivite ve karakterizasyon taramasi basliyor (6 cekirdek)...")
    with ProcessPoolExecutor(max_workers=6) as ex:
        rows = list(ex.map(parse_pdf, pdfs, chunksize=25))
    df = pd.DataFrame(rows).sort_values(["Year", "Thesis_ID"])
    OUT_XLSX.parent.mkdir(parents=True, exist_ok=True)
    df.to_excel(OUT_XLSX, index=False)
    print(f"[+] Tamamlandi -> {OUT_XLSX}")
    print(f"    - Spektroskopi verisi bulunan tez   : {(df['Spectroscopy_Methods'].fillna('') != '').sum():,}")
    print(f"    - Sentez verimi (%) bulunan tez      : {df['Mean_Yield_Pct'].notna().sum():,}")
    print(f"    - Erime noktasi bulunan tez          : {(df['Melting_Points'].fillna('') != '').sum():,}")
    print(f"    - Biyolojik hedef/deney bulunan tez  : {(df['Biological_Targets_Assays'].fillna('') != '').sum():,}")
    print(f"    - Sayisal IC50/Ki/MIC bulunan tez    : {(df['Bioactivity_Endpoints'].fillna('') != '').sum():,}")
