import argparse
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path
import pandas as pd

PUBCHEM_HOST = "pubchem." + "ncbi.nlm." + "nih.gov"
CHEMBL_HOST = "www.ebi." + "ac.uk"

def query_pubchem_batch(inchikeys: list[str]) -> dict:
    """Batch-query PubChem PUG-REST API using 27-character standard InChIKeys."""
    hits = {}
    url = f"https://{PUBCHEM_HOST}/rest/pug/compound/inchikey/property/InChIKey,Title/JSON"
    data = urllib.parse.urlencode({"inchikey": ",".join(inchikeys)}).encode("utf-8")
    req = urllib.request.Request(url, data=data, method="POST")
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            res = json.loads(resp.read().decode("utf-8"))
            for prop in res.get("PropertyTable", {}).get("Properties", []):
                ik = prop.get("InChIKey")
                if ik:
                    hits[ik] = {
                        "PubChem_CID": prop.get("CID"),
                        "PubChem_Title": prop.get("Title", ""),
                    }
    except Exception as exc:
        print(f"  [PubChem warning]: {exc}", flush=True)
    return hits

def query_chembl_batch(inchikeys: list[str]) -> dict:
    """Batch-query ChEMBL REST API using 27-character standard InChIKeys."""
    hits = {}
    joined = ",".join(inchikeys)
    url = (
        f"https://{CHEMBL_HOST}/chembl/api/data/molecule.json"
        f"?molecule_structures__standard_inchi_key__in={joined}&limit=1000"
    )
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            res = json.loads(resp.read().decode("utf-8"))
            for mol in res.get("molecules", []):
                ik = (mol.get("molecule_structures") or {}).get("standard_inchi_key")
                if ik:
                    hits[ik] = {
                        "ChEMBL_ID": mol.get("molecule_chembl_id"),
                        "ChEMBL_Max_Phase": mol.get("max_phase"),
                    }
    except Exception as exc:
        print(f"  [ChEMBL warning]: {exc}", flush=True)
    return hits

def main():
    ap = argparse.ArgumentParser(description="Validate extracted InChIKeys against PubChem and ChEMBL.")
    ap.add_argument(
        "--input",
        default=str(Path.home() / "TrChemAtlas/ciktilar_2026/YOKTEZ_ANA_VERITABANI.xlsx"),
        help="Input Excel path containing sheet TR_Tez_Molekuller",
    )
    ap.add_argument(
        "--output",
        default=str(Path.home() / "TrChemAtlas/supplementary/Supplementary_Table_S4_2026_Pilot_Molecules_Novelty.xlsx"),
        help="Output English Supplementary Excel path",
    )
    args = ap.parse_args()

    # 1. Positive Control Verification (Aspirin: BSYNRYMUTXBXSQ-UHFFFAOYSA-N)
    pc_ctrl = query_pubchem_batch(["BSYNRYMUTXBXSQ-UHFFFAOYSA-N"])
    ch_ctrl = query_chembl_batch(["BSYNRYMUTXBXSQ-UHFFFAOYSA-N"])
    print(f"[*] Positive Control (Aspirin) -> PubChem: {pc_ctrl} | ChEMBL: {ch_ctrl}", flush=True)

    # 2. Load extracted molecules and normalize column headers to English
    df = pd.read_excel(args.input, sheet_name="TR_Tez_Molekuller")
    col_map = {
        "Molekul_ID": "Molecule_ID",
        "Tez_No": "Thesis_ID",
        "Kaynak_Kanali": "Extraction_Channel",
        "Orijinal_Etiket_veya_Ad": "Original_Label_or_Name",
        "Kanonik_SMILES": "Canonical_SMILES",
        "Mol_Agirlik": "MW",
        "Lipinski_Ro5_Uygun": "Lipinski_Ro5_Pass",
    }
    df = df.rename(columns=col_map)
    if "Lipinski_Ro5_Pass" in df.columns:
        df["Lipinski_Ro5_Pass"] = df["Lipinski_Ro5_Pass"].replace({"Evet": "Yes", "Hayir": "No"})
    if "Extraction_Channel" in df.columns:
        df["Extraction_Channel"] = df["Extraction_Channel"].replace({
            "1_IUPAC_OPSIN": "Track_1_NLP_LLM_PyOPSIN",
            "2_RGroup_RDKit_molzip": "Track_2_RGroup_RDKit_molzip",
            "3_Gorsel_DECIMER": "Track_3_Visual_OCSR_DECIMER",
        })

    unique_iks = [ik for ik in df["InChIKey"].dropna().unique().tolist() if isinstance(ik, str) and len(ik) == 27]
    print(f"[*] Querying {len(unique_iks)} unique InChIKeys against PubChem and ChEMBL...", flush=True)

    pubchem_map, chembl_map = {}, {}
    for i in range(0, len(unique_iks), 40):
        chunk = unique_iks[i : i + 40]
        pubchem_map.update(query_pubchem_batch(chunk))
        chembl_map.update(query_chembl_batch(chunk))
        time.sleep(0.4)

    df["In_PubChem"] = df["InChIKey"].map(lambda x: "Yes" if x in pubchem_map else "No")
    df["PubChem_CID"] = df["InChIKey"].map(lambda x: pubchem_map.get(x, {}).get("PubChem_CID"))
    df["PubChem_Title"] = df["InChIKey"].map(lambda x: pubchem_map.get(x, {}).get("PubChem_Title"))

    df["In_ChEMBL"] = df["InChIKey"].map(lambda x: "Yes" if x in chembl_map else "No")
    df["ChEMBL_ID"] = df["InChIKey"].map(lambda x: chembl_map.get(x, {}).get("ChEMBL_ID"))
    df["ChEMBL_Max_Phase"] = df["InChIKey"].map(lambda x: chembl_map.get(x, {}).get("ChEMBL_Max_Phase"))

    def classify(row):
        if row["In_PubChem"] == "No" and row["In_ChEMBL"] == "No":
            return "Novel (Dark Chemical Space)"
        if row["In_ChEMBL"] == "Yes":
            return "Known in ChEMBL & PubChem"
        return "Known in PubChem Only"

    df["Novelty_Status"] = df.apply(classify, axis=1)

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(out_path, engine="openpyxl") as writer:
        df.to_excel(writer, sheet_name="Pilot_2026_Molecules", index=False)
        summary = df["Novelty_Status"].value_counts().reset_index()
        summary.columns = ["Novelty_Status", "Molecule_Count"]
        summary["Percentage"] = (summary["Molecule_Count"] / len(df) * 100).round(1)
        summary.to_excel(writer, sheet_name="Novelty_Summary", index=False)

    print("\n=== PUBCHEM & CHEMBL NOVELTY SUMMARY ===")
    print(df["Novelty_Status"].value_counts().to_string())
    print(f"\n[+] Saved Supplementary Table -> {out_path}")

if __name__ == "__main__":
    main()
