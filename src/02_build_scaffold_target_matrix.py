import re, pandas as pd
from pathlib import Path

base_dir = Path.home() / "TrChemAtlas/data"
df = pd.read_excel(base_dir / "TrChemAtlas_Curated_7944_Theses.xlsx", dtype={"Tez_No": str})
df["Yil"] = pd.to_numeric(df["Yil"], errors="coerce").fillna(0).astype(int)
df["Tur_Temiz"] = df["Tur"].fillna("Belirtilmemiş").replace({"": "Belirtilmemiş"})
uni_col = next((c for c in df.columns if "uni" in c.lower() or "kurum" in c.lower()), None)
text = (df["Baslik"].fillna("") + " " + df["Konu"].fillna("")).str.lower()

SCAFFOLDS = {
    "Schiff Bazı / İmin / Hidrazon": r"schiff|imin|imine|hidrazon|hydrazone|semikarbazon|tiyosemikarbazon",
    "Metal Kompleksi (Cu/Ni/Zn/Pd/Ru/Pt)": r"kompleks|complex|ligand|şelat|chelate|rutenyum|paladyum|platin|bakır|çinko|nikel|kobalt",
    "Ftalosiyanin / Porfirin / BODIPY": r"ftalosiyanin|phthalocyanine|porfirin|porphyrin|bodipy|subftalosiyanin",
    "Triazol / Oksadiazol / Tetrazol": r"triazol|oksadiazol|oxadiazol|tetrazol",
    "Benzimidazol / İmidazol": r"benzimidazol|imidazol(?!in)|imidazolin",
    "Tiyazol / Tiyadiazol / Tiyoüre": r"tiyazol|thiazol|tiyadiazol|thiadiazol|tiyoüre|thiourea|rodonin|tiyazolidin",
    "Kumarin / Kalkon / Flavon / Kromon": r"kumarin|coumarin|kalkon|chalcone|flavon|izoflavon|kromon|chromone",
    "Piridin / Pirimidin / Kinolin": r"piridin|pyridin|pirimidin|pyrimidin|kinolin|quinolin|izokinolin|kinazolin",
    "Pirazol / Pirazolin / İzoksazol": r"pirazol|pyrazol|pirazolin|pyrazolin|izoksazol|isoxazol",
    "Sülfonamid / Üre / Amid": r"sülfonamid|sulfonamid|sülfonilüre|karboksamid|acetamid|benzamid",
    "İndol / Pirol / Karbazol / Tiyofen": r"indol|indole|pirol|pyrrol|karbazol|carbazole|tiyofen|thiophen|benzofuran",
    "Benzoksazol / Benzotiyazol": r"benzoksazol|benzoxazol|benzotiyazol|benzothiazol",
    "Polimer / Hidrojel / Kopolimer": r"polimer|polymer|kopolimer|copolymer|hidrojel|hydrogel|dendrimer",
    "Boronik Asit / Fosfonat / Silan": r"boronik|boronic|fosfonat|phosphonat|fosfin|silan|silane",
}
TARGETS = {
    "Kolinesteraz (AChE / BChE)": r"kolinesteraz|cholinesterase|\bache\b|\bbche\b|asetilkolinesteraz|bütirilkolinesteraz|alzheimer",
    "Karbonik Anhidraz (hCA I/II/IX)": r"karbonik\s+anhidraz|carbonic\s+anhydrase|\bhca\b|\bca-?i\b|\bca-?ii\b",
    "Antikanser / Sitotoksik": r"antikanser|anticancer|sitotoksi|cytotox|antiproliferat|tümör|tumor|kanser|cancer|mcf-?7|a549|hela|ht-?29|pc-?3|apoptoz",
    "Antimikrobiyal / Antibakteriyel": r"antimikrobiy|antibakteri|antibacterial|antifungal|antimycobacterial|antitüberkül|staphylococcus|escherichia|candida",
    "Antioksidan": r"antioksidan|antioxidant|dpph|abts|frap|radikal\s+süpür",
    "α-Glukozidaz / Antidiyabetik": r"glukozidaz|glucosidase|amilaz|amylase|antidiyabet|antidiabetic|diyabet|diabetes",
    "Tirozinaz / Elastaz / Kollajenaz": r"tirozinaz|tyrosinase|elastaz|elastase|kollajenaz|collagenase",
    "COX / LOX / Anti-inflamatuar": r"siklooksijenaz|cyclooxygenase|\bcox-?1\b|\bcox-?2\b|lipoksijenaz|inflamatuar|inflammatory",
    "Kinaz / Proteaz / Topoizomeraz": r"kinaz|kinase|proteaz|protease|topoizomeraz|topoisomerase|egfr|vegfr|cdk",
    "Antiviral (SARS-CoV-2 / HIV)": r"antiviral|sars-?cov|covid|hiv|influenza|hepatit",
    "Docking / ADME / SAR": r"docking|kenetleme|yerleştirme|adme|qsar|\bsar\b|in\s+siliko|in\s+silico",
}

scaf_m = {k: text.str.contains(p, regex=True) for k, p in SCAFFOLDS.items()}
targ_m = {k: text.str.contains(p, regex=True) for k, p in TARGETS.items()}

cat_df = df["Kategori"].value_counts().reset_index().set_axis(["Kategori", "Tez_Sayisi"], axis=1)
cat_df["Yuzde (%)"] = (cat_df["Tez_Sayisi"] / len(df) * 100).round(2)
tur_df = df["Tur_Temiz"].value_counts().reset_index().set_axis(["Tez_Turu", "Tez_Sayisi"], axis=1)
tur_df["Yuzde (%)"] = (tur_df["Tez_Sayisi"] / len(df) * 100).round(2)
uni_df = df[uni_col].fillna("Belirtilmemiş").value_counts().head(25).reset_index().set_axis(["Universite", "Tez_Sayisi"], axis=1) if uni_col else pd.DataFrame()
yil_df = df[df["Yil"] >= 1985]["Yil"].value_counts().sort_index(ascending=False).reset_index().set_axis(["Yil", "Tez_Sayisi"], axis=1)

scaf_df = pd.DataFrame([{"Iskelet": k, "Tez": int(m.sum()), "Yuzde": round(m.sum()/len(df)*100, 2)} for k, m in scaf_m.items()]).sort_values("Tez", ascending=False)
targ_df = pd.DataFrame([{"Hedef": k, "Tez": int(m.sum()), "Yuzde": round(m.sum()/len(df)*100, 2)} for k, m in targ_m.items()]).sort_values("Tez", ascending=False)

mat_df = pd.DataFrame([{"Iskelet": s, "Toplam": int(sm.sum()), **{t.split(" (")[0]: int((sm & tm).sum()) for t, tm in targ_m.items()}} for s, sm in scaf_m.items()]).sort_values("Toplam", ascending=False)

df["Iskeletler"] = ["; ".join(k for k, m in scaf_m.items() if m.iloc[i]) for i in range(len(df))]
df["Hedefler"] = ["; ".join(k for k, m in targ_m.items() if m.iloc[i]) for i in range(len(df))]

with pd.ExcelWriter(base_dir / "TrChemAtlas_Statistical_Summary.xlsx", engine="openpyxl") as w:
    cat_df.to_excel(w, sheet_name="1_Kategori", index=False)
    tur_df.to_excel(w, sheet_name="2_Tez_Turu", index=False)
    if not uni_df.empty: uni_df.to_excel(w, sheet_name="3_Top25_Uni", index=False)
    yil_df.to_excel(w, sheet_name="4_Yillar", index=False)
    scaf_df.to_excel(w, sheet_name="5_Iskeletler", index=False)
    targ_df.to_excel(w, sheet_name="6_Hedefler", index=False)

with pd.ExcelWriter(base_dir / "TrChemAtlas_Scaffold_Target_Matrix.xlsx", engine="openpyxl") as w:
    mat_df.to_excel(w, sheet_name="Iskelet_x_Hedef", index=False)
    df[df["Hedefler"] != ""].to_excel(w, sheet_name="Hedef_Etiketli", index=False)
    df.to_excel(w, sheet_name="Tum_7944_Etiketli", index=False)

print(f"=== NİHAİ TEMİZ KATALOG: {len(df):,} TEZ ===")
print("\n--- KATEGORİ ---\n" + cat_df.to_string(index=False))
print("\n--- TEZ TÜRÜ ---\n" + tur_df.to_string(index=False))
print("\n--- EN YAYGIN İSKELETLER ---\n" + scaf_df.to_string(index=False))
print("\n--- HEDEF PROTEİN & AKTİVİTE ---\n" + targ_df.to_string(index=False))
print("\n--- İSKELET × HEDEF MATRİSİ (İLK 8) ---\n" + mat_df.iloc[:8, :7].to_string(index=False))
