import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import pandas as pd
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*"), RDLogger
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D

RDLogger.DisableLog("rdApp.*")
SUPP_DIR = Path.home() / "TrChemAtlas/supplementary"
DOCS_DATA = Path.home() / "TrChemAtlas/docs/data"

def process_single_molecule(record: dict) -> dict | None:
    try:
        smi = str(record.get("Canonical_SMILES", ""))
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            return None
        drawer = rdMolDraw2D.MolDraw2DSVG(240, 165)
        drawer.drawOptions().clearBackground = False
        drawer.DrawMolecule(mol)
        drawer.FinishDrawing()
        record["svg"] = drawer.GetDrawingText().replace("\n", "")

        sdf_block = ""
        try:
            mol3d = Chem.AddHs(mol)
            params = AllChem.ETKDGv3()
            params.randomSeed = 42
            if AllChem.EmbedMolecule(mol3d, params) == 0:
                try:
                    AllChem.MMFFOptimizeMolecule(mol3d, maxIters=100)
                except Exception:
                    pass
                m3 = Chem.RemoveHs(mol3d)
                m3.SetProp("_Name", str(record.get("Molecule_ID", "")))
                sdf_block = Chem.MolToMolBlock(m3)
        except Exception:
            sdf_block = ""
        record["sdf"] = sdf_block
        return record
    except Exception:
        return None

def main():
    DOCS_DATA.mkdir(parents=True, exist_ok=True)
    sources = [
        ("2026", SUPP_DIR / "Supplementary_Table_S4_2026_Pilot_Molecules_Novelty.xlsx"),
        ("2025", SUPP_DIR / "Supplementary_Table_S5_2025_Molecules_Novelty.xlsx"),
        ("2024", SUPP_DIR / "Supplementary_Table_S6_2024_Molecules_Novelty.xlsx"),
    ]
    for yr in range(2023, 1984, -1):
        p = SUPP_DIR / f"Novelty_{yr}_Molecules.xlsx"
        if p.exists():
            sources.append((str(yr), p))

    frames = []
    for yr, path in sources:
        if path.exists():
            df = pd.read_excel(path)
            df["Cohort_Year"] = yr
            frames.append(df)

    merged = pd.concat(frames, ignore_index=True).drop_duplicates(subset=["InChIKey"], keep="first")
    keep_cols = [
        "Molecule_ID", "Thesis_ID", "Cohort_Year", "Extraction_Channel",
        "Canonical_SMILES", "InChIKey", "MW", "cLogP", "HBD", "HBA", "TPSA",
        "Lipinski_Ro5_Pass", "In_PubChem", "PubChem_CID", "PubChem_Title",
        "In_ChEMBL", "ChEMBL_ID", "Novelty_Status"
    ]
    for c in keep_cols:
        if c not in merged.columns:
            merged[c] = ""
    clean_df = merged[keep_cols].fillna("")

    with ProcessPoolExecutor(max_workers=16) as pool:
        processed = [r for r in pool.map(process_single_molecule, clean_df.to_dict(orient="records"), chunksize=50) if r]

    clean_df.to_excel(DOCS_DATA / "TrChemAtlas_Extracted_Database.xlsx", index=False)
    with (DOCS_DATA / "TrChemAtlas_3D_Conformers.sdf").open("w", encoding="utf-8") as f:
        for r in processed:
            if r["sdf"]:
                f.write(r["sdf"] + "\n$$$$\n")

    summary = {
        "total_molecules": len(processed),
        "novel_count": sum(1 for r in processed if r["Novelty_Status"] == "Novel (Dark Chemical Space)"),
        "pubchem_only_count": sum(1 for r in processed if r["Novelty_Status"] == "Known in PubChem Only"),
        "known_both_count": sum(1 for r in processed if r["Novelty_Status"] == "Known in ChEMBL & PubChem"),
        "cohorts": sorted(list({str(r["Cohort_Year"]) for r in processed}), reverse=True),
    }
    out_json = DOCS_DATA / "molecules.json"
    out_json.write_text(json.dumps({"summary": summary, "molecules": processed}, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")
    print(f"TAMAMLANDI: {len(processed)} molekul | JSON: {out_json.stat().st_size / (1024*1024):.2f} MB", flush=True)

if __name__ == "__main__":
    main()
