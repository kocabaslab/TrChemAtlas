import re
from collections import Counter, defaultdict
from pathlib import Path
import pandas as pd
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold

BASE = Path.home() / "TrChemAtlas"
CAT_XLSX = BASE / "data/TrChemAtlas_Curated_7945_Theses.xlsx"
DB_XLSX = BASE / "docs/data/TrChemAtlas_Extracted_Database.xlsx"
SUPP = BASE / "supplementary"
SUPP.mkdir(parents=True, exist_ok=True)
OUT_S2 = SUPP / "Supplementary_Table_S4_Scaffold_Target_Matrix.xlsx"

SCAFFOLD_SPECS = [
    ("Schiff Base / Imine / Hydrazone", r"schiff|imin|imine|hidrazon|hydrazone|semikarbazon|semicarbazone|tiyosemikarbazon|thiosemicarbazone", "[#6]=[#7]-[#6,#7]"),
    ("Metal Complex (Cu/Ni/Zn/Pd/Ru/Pt)", r"kompleks|complex|ligand|şelat|chelate|rutenyum|ruthenium|paladyum|palladium|platin|platinum|bakır|copper|çinko|zinc|nikel|nickel|kobalt|cobalt", "[Cu,Ni,Zn,Pd,Ru,Pt,Co,Fe,Mn,Ag,Au]"),
    ("Phthalocyanine / Porphyrin / BODIPY", r"ftalosiyanin|phthalocyanine|porfirin|porphyrin|bodipy|subftalosiyanin|subphthalocyanine", "[#7]1~[#6]~[#6]~[#6]~[#6]1~[#6,#7]~[#6]2~[#7]~[#6]~[#6]~[#6]2"),
    ("Triazole / Oxadiazole / Tetrazole", r"triazol|triazole|oksadiazol|oxadiazole|tetrazol|tetrazole", "[$(c1nn[nH]n1),$(c1ncnn1),$(c1nnco1),$(c1ncno1),$(c1nnnn1)]"),
    ("Benzimidazole / Imidazole", r"benzimidazol|benzimidazole|imidazol(?!in)|imidazole(?!in)|imidazolin|imidazoline", "c1cnc[nH]1"),
    ("Thiazole / Thiadiazole / Thiourea", r"tiyazol|thiazole|tiyadiazol|thiadiazole|tiyoüre|thiourea|rodonin|rhodanine|tiyazolidin|thiazolidine", "[$(c1cscn1),$(c1nncs1),$([#7]-[#6](=[#16])-[#7])]"),
    ("Coumarin / Chalcone / Flavone / Chromone", r"kumarin|coumarin|kalkon|chalcone|flavon|flavone|izoflavon|isoflavone|kromon|chromone", "[$(O=c1ccc2ccccc2o1),$(O=c1ccoc2ccccc12),$([#6]=[#6]-[#6](=[#8])-c1ccccc1)]"),
    ("Pyridine / Pyrimidine / Quinoline", r"piridin|pyridine|pirimidin|pyrimidine|kinolin|quinoline|izokinolin|isoquinoline|kinazolin|quinazoline", "[$(c1ccncc1),$(c1cncnc1),$(c1ccc2ncccc2c1)]"),
    ("Pyrazole / Pyrazoline / Isoxazole", r"pirazol|pyrazole|pirazolin|pyrazoline|izoksazol|isoxazole", "[$(c1cc[nH]n1),$(c1ccon1),$(C1=NNCC1)]"),
    ("Sulfonamide / Urea / Amide", r"sülfonamid|sulfonamide|sülfonilüre|sulfonylurea|karboksamid|carboxamide|acetamid|acetamide|benzamid|benzamide", "[$([#16](=[#8])(=[#8])-[#7]),$([#7]-[#6](=[#8])-[#7]),$([#6](=[#8])-[#7])]"),
    ("Indole / Pyrrole / Carbazole / Thiophene", r"indol|indole|pirol|pyrrole|karbazol|carbazole|tiyofen|thiophene|benzofuran", "[$(c1cc[nH]c1),$(c1ccsc1),$(c1ccoc1)]"),
    ("Benzoxazole / Benzothiazole", r"benzoksazol|benzoxazole|benzotiyazol|benzothiazole", "[$(c1ccc2ncoc2c1),$(c1ccc2ncsc2c1)]"),
    ("Polymer / Hydrogel / Copolymer", r"polimer|polymer|kopolimer|copolymer|hidrojel|hydrogel|dendrimer", None),
    ("Boronic Acid / Phosphonate / Silane", r"boronik|boronic|fosfonat|phosphonate|fosfin|phosphine|silan|silane", "[#5,#15,#14]"),
]

TARGETS = {
    "Cholinesterase (AChE / BChE)": r"kolinesteraz|cholinesterase|\bache\b|\bbche\b|asetilkolinesteraz|acetylcholinesterase|bütirilkolinesteraz|butyrylcholinesterase|alzheimer",
    "Carbonic Anhydrase (hCA I/II/IX)": r"karbonik\s+anhidraz|carbonic\s+anhydrase|\bhca\b|\bca-?i\b|\bca-?ii\b",
    "Anticancer / Cytotoxic": r"antikanser|anticancer|sitotoksi|cytotox|antiproliferat|tümör|tumor|kanser|cancer|mcf-?7|a549|hela|ht-?29|pc-?3|apoptoz|apoptosis",
    "Antimicrobial / Antibacterial": r"antimikrobiy|antimicrobial|antibakteri|antibacterial|antifungal|antimycobacterial|antitüberkül|staphylococcus|escherichia|candida",
    "Antioxidant": r"antioksidan|antioxidant|dpph|abts|frap|radikal\s+süpür|radical\s+scaveng",
    "Alpha-Glucosidase / Antidiabetic": r"glukozidaz|glucosidase|amilaz|amylase|antidiyabet|antidiabetic|diyabet|diabetes",
    "Tyrosinase / Elastase / Collagenase": r"tirozinaz|tyrosinase|elastaz|elastase|kollajenaz|collagenase",
    "COX / LOX / Anti-inflammatory": r"siklooksijenaz|cyclooxygenase|\bcox-?1\b|\bcox-?2\b|lipoksijenaz|lipoxygenase|inflamatuar|inflammatory",
    "Kinase / Protease / Topoisomerase": r"kinaz|kinase|proteaz|protease|topoizomeraz|topoisomerase|egfr|vegfr|cdk",
    "Antiviral (SARS-CoV-2 / HIV)": r"antiviral|sars-?cov|covid|hiv|influenza|hepatit|hepatitis",
    "Molecular Docking / ADME / SAR": r"docking|kenetleme|yerleştirme|adme|qsar|\bsar\b|in\s+siliko|in\s+silico",
}

def decade_bin(y) -> str:
    try:
        yi = int(float(y))
    except Exception:
        return "Unknown"
    if yi <= 1999:
        return "1983-1999"
    if yi <= 2009:
        return "2000-2009"
    if yi <= 2019:
        return "2010-2019"
    return "2020-2026"

def load_extracted_molecules():
    mol_counts = {}
    unique_smiles = {}
    ik_theses = defaultdict(set)

    if DB_XLSX.exists():
        df = pd.read_excel(DB_XLSX)
        t_col = next((c for c in df.columns if "thesis" in c.lower() or "tez" in c.lower()), None)
        s_col = next((c for c in df.columns if "smiles" in c.lower()), None)
        i_col = next((c for c in df.columns if "inchikey" in c.lower()), None)
        if t_col and s_col:
            df["tno"] = df[t_col].astype(str).apply(lambda x: re.sub(r"\D", "", x))
            if i_col:
                mol_counts = df.groupby("tno")[i_col].nunique().to_dict()
                for tno, ik, smi in zip(df["tno"], df[i_col].fillna(""), df[s_col].fillna("")):
                    ik_s = str(ik).strip() or str(smi).strip()
                    if ik_s:
                        ik_theses[ik_s].add(tno)
                        if ik_s not in unique_smiles:
                            unique_smiles[ik_s] = str(smi).strip()
            else:
                mol_counts = df.groupby("tno")[s_col].nunique().to_dict()

    smarts_pats = {name: Chem.MolFromSmarts(sma) for name, _, sma in SCAFFOLD_SPECS if sma}
    smarts_hits = Counter()
    murcko_mols = Counter()
    murcko_theses = defaultdict(set)

    for ik, smi in unique_smiles.items():
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        for s_name, pat in smarts_pats.items():
            if pat is not None and mol.HasSubstructMatch(pat):
                smarts_hits[s_name] += 1
        try:
            core = MurckoScaffold.GetScaffoldForMol(mol)
            core_smi = Chem.MolToSmiles(core, canonical=True) if core and core.GetNumAtoms() > 0 else "Acyclic / Non-ring"
            murcko_mols[core_smi] += 1
            murcko_theses[core_smi].update(ik_theses[ik])
        except Exception:
            pass

    murcko_df = pd.DataFrame([
        {
            "Murcko_Scaffold_SMILES": k,
            "Unique_Molecule_Count": v,
            "Thesis_Count": len(murcko_theses[k]),
            "Share_Pct": round(v / max(1, len(unique_smiles)) * 100, 3),
        }
        for k, v in murcko_mols.most_common(250)
    ])
    return mol_counts, len(unique_smiles), smarts_hits, murcko_df

def main():
    mol_counts, total_unique_mols, smarts_hits, murcko_df = load_extracted_molecules()
    df = pd.read_excel(CAT_XLSX)
    df["Tez_No_Clean"] = df["Thesis_ID"].astype(str).apply(lambda x: re.sub(r"\D", "", x))
    df["Extracted_Unique_Molecules"] = df["Tez_No_Clean"].map(mol_counts).fillna(0).astype(int)
    df["Decade"] = df["Year"].apply(decade_bin)

    text_cols = [c for c in ["Original_Title", "Title_EN", "Department_Subject", "Research_Category"] if c in df.columns]
    text = df[text_cols].fillna("").agg(" ".join, axis=1).str.lower()

    scaf_m = {name: text.str.contains(rx, regex=True) for name, rx, _ in SCAFFOLD_SPECS}
    targ_m = {k: text.str.contains(v, regex=True) for k, v in TARGETS.items()}

    rows = []
    decade_rows = []
    for s_name, _, _ in SCAFFOLD_SPECS:
        s_mask = scaf_m[s_name]
        row = {
            "Chemical_Scaffold": s_name,
            "Total_Theses_Catalog": int(s_mask.sum()),
            "Theses_With_Extracted_SMILES": int((s_mask & (df["Extracted_Unique_Molecules"] > 0)).sum()),
            "Molecules_In_Matched_Theses": int(df.loc[s_mask, "Extracted_Unique_Molecules"].sum()),
            "SMARTS_Verified_Unique_Molecules": smarts_hits[s_name],
        }
        for t_name, t_mask in targ_m.items():
            row[t_name] = int((s_mask & t_mask).sum())
        rows.append(row)

        sub_dec = df.loc[s_mask, "Decade"].value_counts()
        decade_rows.append({
            "Chemical_Scaffold": s_name,
            "1983-1999": int(sub_dec.get("1983-1999", 0)),
            "2000-2009": int(sub_dec.get("2000-2009", 0)),
            "2010-2019": int(sub_dec.get("2010-2019", 0)),
            "2020-2026": int(sub_dec.get("2020-2026", 0)),
            "Total_Theses_Catalog": int(s_mask.sum()),
            "SMARTS_Verified_Molecules": smarts_hits[s_name],
        })

    mat_df = pd.DataFrame(rows).sort_values("Total_Theses_Catalog", ascending=False)
    dec_df = pd.DataFrame(decade_rows).sort_values("Total_Theses_Catalog", ascending=False)

    with pd.ExcelWriter(OUT_S2, engine="openpyxl") as writer:
        mat_df.to_excel(writer, sheet_name="Scaffold_Target_Matrix", index=False)
        dec_df.to_excel(writer, sheet_name="Decade_Scaffold_Trends", index=False)
        murcko_df.to_excel(writer, sheet_name="RDKit_Murcko_Scaffolds", index=False)

    print(f"[+] S4 Tamamlandi -> {OUT_S2}")
    print(f"    - Katalog Tez Sayisi      : {len(df):,}")
    print(f"    - Benzersiz SMILES Sayisi : {total_unique_mols:,}")
    print(mat_df[["Chemical_Scaffold", "Total_Theses_Catalog", "Theses_With_Extracted_SMILES", "SMARTS_Verified_Unique_Molecules"]].head(8).to_string(index=False))

if __name__ == "__main__":
    main()
