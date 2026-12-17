import re
from pathlib import Path
import pandas as pd

BASE = Path.home() / "TrChemAtlas"
CAT_XLSX = BASE / "data/TrChemAtlas_Curated_7945_Theses.xlsx"
DB_XLSX = BASE / "docs/data/TrChemAtlas_Extracted_Database.xlsx"
OUT_S2 = BASE / "supplementary/Supplementary_Table_S2_Statistical_Summary.xlsx"

SCAFFOLDS = {
    "Metal Complex (Cu/Ni/Zn/Pd/Ru/Pt)": r"kompleks|complex|ligand|şelat|chelate|rutenyum|ruthenium|paladyum|palladium|platin|platinum|bakır|copper|çinko|zinc|nikel|nickel|kobalt|cobalt",
    "Polymer / Hydrogel / Copolymer": r"polimer|polymer|kopolimer|copolymer|hidrojel|hydrogel|dendrimer",
    "Schiff Base / Imine / Hydrazone": r"schiff|imin|imine|hidrazon|hydrazone|semikarbazon|semicarbazone|tiyosemikarbazon|thiosemicarbazone",
    "Indole / Pyrrole / Carbazole / Thiophene": r"indol|indole|pirol|pyrrole|karbazol|carbazole|tiyofen|thiophene|benzofuran",
    "Phthalocyanine / Porphyrin / BODIPY": r"ftalosiyanin|phthalocyanine|porfirin|porphyrin|bodipy|subftalosiyanin|subphthalocyanine",
    "Pyridine / Pyrimidine / Quinoline": r"piridin|pyridine|pirimidin|pyrimidine|kinolin|quinoline|izokinolin|isoquinoline|kinazolin|quinazoline",
    "Thiazole / Thiadiazole / Thiourea": r"tiyazol|thiazole|tiyadiazol|thiadiazole|tiyoüre|thiourea|rodonin|rhodanine|tiyazolidin|thiazolidine",
    "Triazole / Oxadiazole / Tetrazole": r"triazol|triazole|oksadiazol|oxadiazole|tetrazol|tetrazole",
    "Coumarin / Chalcone / Flavone / Chromone": r"kumarin|coumarin|kalkon|chalcone|flavon|flavone|izoflavon|isoflavone|kromon|chromone",
    "Sulfonamide / Urea / Amide": r"sülfonamid|sulfonamide|sülfonilüre|sulfonylurea|karboksamid|carboxamide|acetamid|acetamide|benzamid|benzamide",
    "Benzimidazole / Imidazole": r"benzimidazol|benzimidazole|imidazol(?!in)|imidazole(?!in)|imidazolin|imidazoline",
    "Pyrazole / Pyrazoline / Isoxazole": r"pirazol|pyrazole|pirazolin|pyrazoline|izoksazol|isoxazole",
    "Benzoxazole / Benzothiazole": r"benzoksazol|benzoxazole|benzotiyazol|benzothiazole",
    "Boronic Acid / Phosphonate / Silane": r"boronik|boronic|fosfonat|phosphonate|fosfin|phosphine|silan|silane",
}

TARGETS = {
    "Anticancer / Cytotoxic": r"antikanser|anticancer|sitotoksi|cytotox|antiproliferat|tümör|tumor|kanser|cancer|mcf-?7|a549|hela|ht-?29|pc-?3|apoptoz|apoptosis",
    "Antimicrobial / Antibacterial": r"antimikrobiy|antimicrobial|antibakteri|antibacterial|antifungal|antimycobacterial|antitüberkül|staphylococcus|escherichia|candida",
    "Cholinesterase (AChE / BChE)": r"kolinesteraz|cholinesterase|\bache\b|\bbche\b|asetilkolinesteraz|acetylcholinesterase|bütirilkolinesteraz|butyrylcholinesterase|alzheimer",
    "Antioxidant": r"antioksidan|antioxidant|dpph|abts|frap|radikal\s+süpür|radical\s+scaveng",
    "Carbonic Anhydrase (hCA I/II/IX)": r"karbonik\s+anhidraz|carbonic\s+anhydrase|\bhca\b|\bca-?i\b|\bca-?ii\b",
    "Molecular Docking / ADME / SAR": r"docking|kenetleme|yerleştirme|adme|qsar|\bsar\b|in\s+siliko|in\s+silico",
    "Alpha-Glucosidase / Antidiabetic": r"glukozidaz|glucosidase|amilaz|amylase|antidiyabet|antidiabetic|diyabet|diabetes",
    "Tyrosinase / Elastase / Collagenase": r"tirozinaz|tyrosinase|elastaz|elastase|kollajenaz|collagenase",
    "COX / LOX / Anti-inflammatory": r"siklooksijenaz|cyclooxygenase|\bcox-?1\b|\bcox-?2\b|lipoksijenaz|lipoxygenase|inflamatuar|inflammatory",
    "Kinase / Protease / Topoisomerase": r"kinaz|kinase|proteaz|protease|topoizomeraz|topoisomerase|egfr|vegfr|cdk",
    "Antiviral (SARS-CoV-2 / HIV)": r"antiviral|sars-?cov|covid|hiv|influenza|hepatit|hepatitis",
}

DEGREE_MAP = {
    "Yüksek Lisans": "Master's (MSc)",
    "Doktora": "Doctoral (PhD)",
    "Tıpta Uzmanlık": "Medical Specialty",
    "Sanatta Yeterlik": "Proficiency in Art",
}

def main():
    cat = pd.read_excel(CAT_XLSX)
    cat["Tez_No_Clean"] = cat["Thesis_ID"].astype(str).apply(lambda x: re.sub(r"\D", "", x))
    total_theses = len(cat)

    mol_per_thesis = {}
    novel_per_thesis = {}
    db = pd.DataFrame()
    if DB_XLSX.exists():
        db = pd.read_excel(DB_XLSX)
        t_col = next((c for c in db.columns if "thesis" in c.lower() or "tez" in c.lower()), None)
        i_col = next((c for c in db.columns if "inchikey" in c.lower()), None)
        n_col = next((c for c in db.columns if "novelty" in c.lower()), None)
        if t_col:
            db["tno"] = db[t_col].astype(str).apply(lambda x: re.sub(r"\D", "", x))
            if i_col:
                mol_per_thesis = db.groupby("tno")[i_col].nunique().to_dict()
            if n_col and i_col:
                nov_df = db[db[n_col].astype(str).str.contains("Novel", case=False, na=False)]
                novel_per_thesis = nov_df.groupby("tno")[i_col].nunique().to_dict()

    cat["Extracted_Molecules"] = cat["Tez_No_Clean"].map(mol_per_thesis).fillna(0).astype(int)
    cat["Novel_Molecules"] = cat["Tez_No_Clean"].map(novel_per_thesis).fillna(0).astype(int)

    # 1. Categories
    s1 = (
        cat.groupby("Research_Category", dropna=False)
        .agg(
            Thesis_Count=("Thesis_ID", "count"),
            Theses_With_Molecules=("Extracted_Molecules", lambda s: int((s > 0).sum())),
            Extracted_Unique_Molecules=("Extracted_Molecules", "sum"),
            Novel_Molecules=("Novel_Molecules", "sum"),
        )
        .reset_index()
        .sort_values("Thesis_Count", ascending=False)
    )
    s1["Share_Pct"] = (s1["Thesis_Count"] / total_theses * 100).round(2)

    # 2. Degree Types
    cat["Degree_EN"] = cat["Degree"].map(DEGREE_MAP).fillna(cat["Degree"].fillna("Other"))
    s2 = (
        cat.groupby("Degree_EN", dropna=False)
        .agg(
            Thesis_Count=("Thesis_ID", "count"),
            Theses_With_Molecules=("Extracted_Molecules", lambda s: int((s > 0).sum())),
            Extracted_Unique_Molecules=("Extracted_Molecules", "sum"),
            Novel_Molecules=("Novel_Molecules", "sum"),
        )
        .reset_index()
        .sort_values("Thesis_Count", ascending=False)
    )
    s2["Share_Pct"] = (s2["Thesis_Count"] / total_theses * 100).round(2)

    # 3. Top 25 Universities
    s3 = (
        cat.groupby("University_Institute", dropna=False)
        .agg(
            Thesis_Count=("Thesis_ID", "count"),
            Theses_With_Molecules=("Extracted_Molecules", lambda s: int((s > 0).sum())),
            Extracted_Unique_Molecules=("Extracted_Molecules", "sum"),
            Novel_Molecules=("Novel_Molecules", "sum"),
        )
        .reset_index()
        .sort_values("Thesis_Count", ascending=False)
        .head(25)
    )
    s3["Share_Pct"] = (s3["Thesis_Count"] / total_theses * 100).round(2)

    # 4. Yearly Trends
    s4 = (
        cat.groupby("Year", dropna=False)
        .agg(
            Thesis_Count=("Thesis_ID", "count"),
            Theses_With_Molecules=("Extracted_Molecules", lambda s: int((s > 0).sum())),
            Extracted_Unique_Molecules=("Extracted_Molecules", "sum"),
            Novel_Molecules=("Novel_Molecules", "sum"),
        )
        .reset_index()
        .sort_values("Year", ascending=True)
    )

    text_cols = [c for c in ["Original_Title", "Title_EN", "Department_Subject", "Research_Category"] if c in cat.columns]
    text = cat[text_cols].fillna("").agg(" ".join, axis=1).str.lower()

    # 5. Chemical Scaffolds
    scaf_rows = []
    for name, rx in SCAFFOLDS.items():
        m = text.str.contains(rx, regex=True)
        scaf_rows.append({
            "Chemical_Scaffold": name,
            "Thesis_Count": int(m.sum()),
            "Share_Pct": round(int(m.sum()) / total_theses * 100, 2),
            "Theses_With_Molecules": int((m & (cat["Extracted_Molecules"] > 0)).sum()),
            "Extracted_Unique_Molecules": int(cat.loc[m, "Extracted_Molecules"].sum()),
        })
    s5 = pd.DataFrame(scaf_rows).sort_values("Thesis_Count", ascending=False)

    # 6. Biological Targets
    targ_rows = []
    for name, rx in TARGETS.items():
        m = text.str.contains(rx, regex=True)
        targ_rows.append({
            "Biological_Target": name,
            "Thesis_Count": int(m.sum()),
            "Share_Pct": round(int(m.sum()) / total_theses * 100, 2),
            "Theses_With_Molecules": int((m & (cat["Extracted_Molecules"] > 0)).sum()),
            "Extracted_Unique_Molecules": int(cat.loc[m, "Extracted_Molecules"].sum()),
        })
    s6 = pd.DataFrame(targ_rows).sort_values("Thesis_Count", ascending=False)

    # 7. Dataset & Physicochemical Summary
    ov_rows = [
        {"Metric": "Curated Synthesis Theses (1983-2026)", "Value": f"{total_theses:,}"},
        {"Metric": "Theses Yielding Validated Structures", "Value": f"{int((cat['Extracted_Molecules'] > 0).sum()):,}"},
        {"Metric": "Total Unique Canonical Molecules (InChIKey)", "Value": f"{len(db):,}" if not db.empty else "0"},
    ]
    if not db.empty and "novelty" in [c.lower() for c in db.columns]:
        n_col = next(c for c in db.columns if c.lower() == "novelty")
        for tier, cnt in db[n_col].value_counts().items():
            ov_rows.append({"Metric": f"Novelty Tier: {tier}", "Value": f"{int(cnt):,} ({cnt/len(db)*100:.1f}%)"})
    for col, label in [("mw", "Molecular Weight (Da)"), ("clogp", "Calculated LogP (cLogP)"), ("tpsa", "Topological Polar Surface Area (TPSA, A^2)"), ("hbd", "H-Bond Donors (HBD)"), ("hba", "H-Bond Acceptors (HBA)")]:
        m_col = next((c for c in db.columns if c.lower() == col), None)
        if m_col:
            ser = pd.to_numeric(db[m_col], errors="coerce").dropna()
            if len(ser):
                ov_rows.append({
                    "Metric": f"{label} [Mean +/- SD | Median (IQR)]",
                    "Value": f"{ser.mean():.2f} +/- {ser.std():.2f} | {ser.median():.2f} ({ser.quantile(0.25):.2f}-{ser.quantile(0.75):.2f})"
                })
    s7 = pd.DataFrame(ov_rows)

    with pd.ExcelWriter(OUT_S2, engine="openpyxl") as writer:
        s1.to_excel(writer, sheet_name="1_Categories", index=False)
        s2.to_excel(writer, sheet_name="2_Degree_Types", index=False)
        s3.to_excel(writer, sheet_name="3_Top25_Universities", index=False)
        s4.to_excel(writer, sheet_name="4_Yearly_Trends", index=False)
        s5.to_excel(writer, sheet_name="5_Chemical_Scaffolds", index=False)
        s6.to_excel(writer, sheet_name="6_Biological_Targets", index=False)
        s7.to_excel(writer, sheet_name="7_Dataset_PhysChem_Summary", index=False)

    print(f"[+] S2 Statistical Summary Guncellendi -> {OUT_S2} ({len(db):,} molekul, {total_theses:,} tez)")

if __name__ == "__main__":
    main()
