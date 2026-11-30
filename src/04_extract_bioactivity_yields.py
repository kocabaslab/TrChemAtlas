import re
from pathlib import Path
import pymupdf
import pandas as pd

TEZ_DIR = Path.home() / "TrChemAtlas/tezler"
OUT_XLSX = Path.home() / "TrChemAtlas/data/TrChemAtlas_Extracted_Bioactivity_Yields.xlsx"

IC50_RE = re.compile(r"(?:IC50|Ki|EC50|MIC|LD50)\s*[=:≈<>≤≥]?\s*(\d+(?:[.,]\d+)?\s*(?:µM|uM|nM|mM|µg/mL|ug/mL|mg/mL))", re.I)
YIELD_RE = re.compile(r"(?:verim|yield)\s*[=:≈]?\s*%?\s*(\d{2}(?:[.,]\d+)?)\s*%?", re.I)
SPEC_RE = re.compile(r"\b(1H[\s-]?NMR|13C[\s-]?NMR|HRMS|LC-MS|GC-MS|FT-IR|XRD|X-ray)\b", re.I)

def parse_pdf(pdf_path: Path) -> dict:
    m_fn = re.match(r"YOKTEZ_(\d{4})_(\d+)\.pdf", pdf_path.name)
    yil = int(m_fn.group(1)) if m_fn else 0
    tez_no = m_fn.group(2) if m_fn else pdf_path.stem
    doc = pymupdf.open(pdf_path)
    text = "\n".join(page.get_text("text") for page in doc)
    pages = len(doc)
    doc.close()

    ic50_hits = sorted(set(m.group(0).strip() for m in IC50_RE.finditer(text)))[:15]
    yields = [float(m.group(1).replace(",", ".")) for m in YIELD_RE.finditer(text) if 10 <= float(m.group(1).replace(",", ".")) <= 100]
    specs = sorted(set(m.group(1).upper() for m in SPEC_RE.finditer(text)))
    return {
        "Year": yil, "Thesis_ID": tez_no, "File": pdf_path.name, "Pages": pages,
        "Spectroscopy": ", ".join(specs),
        "Mean_Yield_Pct": round(sum(yields)/len(yields), 1) if yields else None,
        "Bioactivity_Endpoints": "; ".join(ic50_hits),
    }

if __name__ == "__main__":
    pdfs = sorted(TEZ_DIR.rglob("*.pdf"), reverse=True)
    if pdfs:
        pd.DataFrame([parse_pdf(p) for p in pdfs]).to_excel(OUT_XLSX, index=False)
        print(f"[+] Extracted bioactivity/yields for {len(pdfs)} PDFs -> {OUT_XLSX}")
    else:
        print(f"[*] Ready: place thesis PDFs in {TEZ_DIR} and run again.")
