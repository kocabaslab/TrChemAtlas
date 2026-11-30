from pathlib import Path
import pandas as pd

BASE = Path.home() / "TrChemAtlas"
SRC_RAW = Path.home() / "kimya_pipeline_YEDEK/ciktilar/yoktez_ai"
DATA = BASE / "data"
SUPP = BASE / "supplementary"
SUPP.mkdir(parents=True, exist_ok=True)

COL_MAP = {
    "Yil": "Year",
    "Tez_No": "Thesis_ID",
    "Baslik": "Original_Title",
    "Yazar": "Author",
    "Danisman": "Advisor",
    "Tur": "Degree_Raw",
    "Tur_Temiz": "Degree_Level",
    "Dil": "Language",
    "Universite": "University",
    "Universite_Enstitu": "University_Institute",
    "Konu": "Department_Subject",
    "Ozet_TR": "Abstract_TR",
    "Ozet_EN": "Abstract_EN",
    "PDF_Dosyasi": "PDF_Filename",
    "Kategori": "Research_Category",
    "Iskelet": "Chemical_Scaffold",
    "Iskeletler": "Chemical_Scaffolds",
    "Hedef": "Biological_Target",
    "Hedefler": "Biological_Targets",
    "Toplam": "Total",
    "Tez_Sayisi": "Thesis_Count",
    "Sayi": "Count",
    "Adet": "Count",
    "Yuzde": "Percentage",
    "Oran": "Percentage",
    "Metrik": "Metric",
    "Deger": "Value",
}

PHRASE_REPLACEMENTS = [
    ("I. İlaç Adayı / Biyolojik Aktivite / Farmasötik Kimya", "Category I (Drug Candidate / Bioactivity)"),
    ("II. Yeni Organik / Heterosiklik Bileşik Sentezi", "Category II (Novel Organic / Heterocyclic Synthesis)"),
    ("Kategori I", "Category I (Drug Candidate / Bioactivity)"),
    ("Kategori II", "Category II (Novel Organic / Heterocyclic Synthesis)"),
    ("Yüksek Lisans", "M.Sc."),
    ("Doktora", "Ph.D."),
    ("Tıpta Uzmanlık", "Medical Specialty"),
    ("Diş Hekimliğinde Uzmanlık", "Dentistry Specialty"),
    ("Eczacılıkta Uzmanlık", "Pharmacy Specialty"),
    ("Belirtilmemiş", "Unspecified"),
    ("Türkçe", "Turkish"),
    ("İngilizce", "English"),
    ("Metal Kompleksleri", "Metal Complexes (Cu/Ni/Zn/Pd/Ru/Pt)"),
    ("Polimer / Hidrojel / Kopolimer", "Polymers / Hydrogels / Copolymers"),
    ("Schiff Bazları / İmin / Hidrazon", "Schiff Bases / Imines / Hydrazones"),
    ("Ftalosiyanin / Porfirin / BODIPY", "Phthalocyanines / Porphyrins / BODIPY"),
    ("İndol / Pirol / Karbazol / Tiyofen", "Indole / Pyrrole / Carbazole / Thiophene"),
    ("Piridin / Pirimidin / Kinolin", "Pyridine / Pyrimidine / Quinoline"),
    ("Tiyazol / Tiyadiazol / Tiyoüre", "Thiazole / Thiadiazole / Thiourea"),
    ("Triazol / Oksadiazol / Tetrazol", "Triazole / Oxadiazole / Tetrazole"),
    ("Benzimidazol / İmidazol", "Benzimidazole / Imidazole"),
    ("Kumarin / Kalkon / Flavon / Kromon", "Coumarin / Chalcone / Flavone / Chromone"),
    ("Pirazol / Pirazolin / İzoksazol", "Pyrazole / Pyrazoline / Isoxazole"),
    ("Boronik Asit / Fosfonat / Silan", "Boronic Acid / Phosphonate / Silane"),
    ("Benzoksazol / Benzotiyazol", "Benzoxazole / Benzothiazole"),
    ("Sülfonamid / Üre / Amid", "Sulfonamide / Urea / Amide"),
    ("Kolinesteraz (AChE / BChE)", "Cholinesterases (AChE/BChE)"),
    ("Kolinesteraz (AChE/BChE)", "Cholinesterases (AChE/BChE)"),
    ("Kolinesteraz", "Cholinesterases (AChE/BChE)"),
    ("Karbonik Anhidraz (hCA)", "Carbonic Anhydrases (hCA I/II/IX)"),
    ("Karbonik Anhidraz", "Carbonic Anhydrases (hCA I/II/IX)"),
    ("Antikanser / Sitotoksik", "Anticancer / Cytotoxic"),
    ("Antimikrobiyal / Antibakteriyel", "Antimicrobial / Antibacterial"),
    ("Antioksidan", "Antioxidant (DPPH/ABTS/FRAP)"),
    ("Alfa-Glukozidaz / Antidiyabetik", "α-Glucosidase / Antidiabetic"),
    ("α-Glukozidaz / Antidiyabetik", "α-Glucosidase / Antidiabetic"),
    ("Tirozinaz / Elastaz / Kollajenaz", "Tyrosinase / Elastase / Collagenase"),
    ("Tirozinaz / Elastaz", "Tyrosinase / Elastase"),
    ("COX / LOX / Anti-inflamatuar", "COX / LOX / Anti-inflammatory"),
    ("Kinaz / Proteaz / Topoizomeraz", "Kinases / Proteases / Topoisomerases"),
    ("Antiviral", "Antiviral (SARS-CoV-2 / HIV)"),
    ("Docking / ADME / SAR", "Molecular Docking / ADME / SAR"),
    ("Toplam Ham Tez", "Total Raw Candidate Theses"),
    ("Temiz Sentez Tezi", "Curated Synthetic Chemistry Theses"),
    ("Elenen Gürültü Tezi", "Filtered Non-Chemical Records"),
    ("Toplam", "Total"),
        ("Tıbbi Biyoloji", "Medical Biology"),
    ("Tıbbi Biology", "Medical Biology"),
    ("Moleküler Tıp", "Molecular Medicine"),
    ("Farmasötik Toksikoloji", "Pharmaceutical Toxicology"),
    ("Polimer Bilim ve Teknolojisi", "Polymer Science and Technology"),
    ("Fizik ve Fizik Mühendisliği", "Physics and Physics Engineering"),
    ("Tekstil ve Tekstil Mühendisliği", "Textile and Textile Engineering"),
    ("Savunma ve Savunma Teknolojileri", "Defense and Defense Technologies"),
    ("Besin Hijyeni ve Teknolojisi", "Food Hygiene and Technology"),
    ("Radyoloji ve Nükleer Tıp", "Radiology and Nuclear Medicine"),
    ("Metalurji Mühendisliği", "Metallurgical Engineering"),
    ("Otomotiv Mühendisliği", "Automotive Engineering"),
    ("Çevre Mühendisliği", "Environmental Engineering"),
    ("Gıda Mühendisliği", "Food Engineering"),
    ("Mühendislik Bilimleri", "Engineering Sciences"),
    ("Bilim ve Teknoloji", "Science and Technology"),
    ("Mikrobiyoloji", "Microbiology"),
    ("Diş Hekimliği", "Dentistry"),
    ("Kamu Yönetimi", "Public Administration"),
    ("Su Ürünleri", "Aquaculture and Fisheries"),
    ("Adli Tıp", "Forensic Medicine"),
    ("Acil Tıp", "Emergency Medicine"),
    ("Biyofizik", "Biophysics"),
    ("Genetik", "Genetics"),
    ("Onkoloji", "Oncology"),
    ("Botanik", "Botany"),
    ("Zooloji", "Zoology"),
    ("Enerji", "Energy"),
    ("Eczacılık ve Farmakoloji", "Pharmacy and Pharmacology"),
    ("Biyoteknoloji", "Biotechnology"),
    ("Biyomühendislik", "Bioengineering"),
    ("Biyokimya", "Biochemistry"),
    ("Biyoloji", "Biology"),
    ("Kimya Mühendisliği", "Chemical Engineering"),
    ("Kimya", "Chemistry"),
    ("Malzeme Bilimi ve Mühendisliği", "Materials Science and Engineering"),
    ("Polimer Bilimi ve Teknolojisi", "Polymer Science and Technology"),
    ("Nanoteknoloji", "Nanotechnology"),
    ("Tez", "Thesis"),
]

SHEET_MAP = {
    "Tum_Tezler": "Curated_7944_Theses",
    "Sayfa1": "Curated_7944_Theses",
    "Genel_Ozet": "Executive_Summary",
    "Kategori_Ozeti": "Category_Summary",
    "Derece_Ozeti": "Degree_Summary",
    "Yil_Ozeti": "Yearly_Distribution",
    "Iskelet_Ozeti": "Scaffold_Distribution",
    "Hedef_Ozeti": "Target_Distribution",
    "Iskelet_x_Hedef": "Scaffold_x_Target_Matrix",
}

PRESERVE_COLS = {"Original_Title", "Abstract_TR", "Abstract_EN", "Author", "Advisor", "University", "University_Institute", "PDF_Filename"}

def translate_cell(val):
    if pd.isna(val) or not isinstance(val, str):
        return val
    out = val
    for tr_s, en_s in PHRASE_REPLACEMENTS:
        if tr_s in out:
            out = out.replace(tr_s, en_s)
    return out

def translate_df(df: pd.DataFrame) -> pd.DataFrame:
    df = df.rename(columns={c: translate_cell(COL_MAP.get(str(c).strip(), str(c).strip())) for c in df.columns})
    for col in df.columns:
        if col in PRESERVE_COLS:
            continue
        if df[col].dtype == object:
            df[col] = df[col].apply(translate_cell)
    return df

MAP_FILES = [
    ("YOKTEZ_AI_TUM_YILLAR_TEMIZ.xlsx", "TrChemAtlas_Curated_7944_Theses.xlsx", "Supplementary_Table_S1_Curated_7944_Theses.xlsx"),
    ("YOKTEZ_7944_TEMIZ_ISTATISTIK_OZETI.xlsx", "TrChemAtlas_Statistical_Summary.xlsx", "Supplementary_Table_S2_Statistical_Summary.xlsx"),
    ("YOKTEZ_7944_ISKELET_HEDEF_MATRISI.xlsx", "TrChemAtlas_Scaffold_Target_Matrix.xlsx", "Supplementary_Table_S3_Scaffold_Target_Matrix.xlsx"),
]

for raw_fn, data_fn, supp_fn in MAP_FILES:
    xl = pd.ExcelFile(SRC_RAW / raw_fn, engine="openpyxl")
    with pd.ExcelWriter(DATA / data_fn, engine="openpyxl") as w1, pd.ExcelWriter(SUPP / supp_fn, engine="openpyxl") as w2:
        for sh in xl.sheet_names:
            df_en = translate_df(xl.parse(sh))
            new_sh = SHEET_MAP.get(sh, sh)
            df_en.to_excel(w1, sheet_name=new_sh, index=False)
            df_en.to_excel(w2, sheet_name=new_sh, index=False)
    print(f"[+] Translated all sheets in {data_fn} -> Sheets: {[SHEET_MAP.get(s, s) for s in xl.sheet_names]}")
