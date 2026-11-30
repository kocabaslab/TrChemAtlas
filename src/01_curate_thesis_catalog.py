import re
from pathlib import Path
import pandas as pd

base_dir = Path.home() / "TrChemAtlas/data"
master_path = base_dir / "YOKTEZ_AI_TUM_YILLAR.xlsx"
clean_path = base_dir / "TrChemAtlas_Curated_7944_Theses.xlsx"
dropped_path = base_dir / "YOKTEZ_ELENEN_KIMYA_DISI.xlsx"

df = pd.read_excel(master_path, dtype={"Tez_No": str})

CHEM_WORDS = [
    "kimya", "chem", "eczacılık", "farmasötik", "pharmac", "biyokimya", "biochem",
    "molekül", "molecul", "bileşik", "compound", "türev", "derivative", "analog",
    "izomer", "isomer", "enantiomer", "kiral", "chiral", "kompleks", "complex",
    "ligand", "şelat", "chelate", "kataliz", "cataly", "organik", "organic",
    "anorganik", "inorganic", "heterosiklik", "heterocyclic", "aromatik", "aromatic",
    "polimer", "polymer", "kopolimer", "copolymer", "monomer", "reçine", "resin",
    "hidrojel", "hydrogel", "nanopartik", "nanoparçacık", "nanomalzeme", "nanomaterial",
    "nanoparticle", "nanokompozit", "nanocomposite", "nanotaşıyıcı", "nanocarrier",
    "kuantum nokta", "grafen", "graphene", "zeolit", "schiff", "imin", "imine",
    "amin", "amine", "amid", "amide", "ester", "eter", "ether", "alkol", "keton",
    "aldehit", "karboksilik", "sülfonamid", "sulfonamid", "fosfonat", "fosfin",
    "boronik", "silan", "silane", "tiyoüre", "thiourea", "benzimidazol", "benzoksazol",
    "benzotiyazol", "imidazol", "tiyazol", "thiazol", "pirazol", "pyrazol", "triazol",
    "tetrazol", "oksadiazol", "tiyadiazol", "piridin", "pyridin", "pirimidin",
    "kinolin", "quinolin", "indol", "indole", "pirol", "pyrrol", "tiyofen", "thiophen",
    "furan", "kumarin", "coumarin", "kalkon", "chalcone", "flavon", "karbazol",
    "carbazole", "akridin", "ftalosiyanin", "phthalocyanine", "porfirin", "porphyrin",
    "bodipy", "boyar madde", "floresan", "fluorescen", "lüminesans", "luminescen",
    "ilaç", "drug", "antikanser", "anticancer", "sitotoksi", "cytotox", "antiproliferat",
    "antimikrobiy", "antibakteri", "antifungal", "antiviral", "antioksidan", "antidiyabet",
    "inhibit", "inhibis", "enzim", "enzimatik", "enzyme", "kolinesteraz",
    "karbonik anhidraz", "docking", "kenetleme", "adme", "qsar", "peptid", "peptide",
    "nükleozid", "steroid", "alkaloid", "terpen", "glikozid", "siklodekstrin",
    "rutenyum", "ruthenium", "paladyum", "palladium", "platin", "platinum",
    "bakır", "çinko", "nikel", "kobalt", "demir", "gümüş", "altın", "titanyum",
    "sübstitüe", "substituted", "flor", "klor", "brom", "iyot", "metil", "etil",
    "fenil", "naftil", "antrasen", "sentez", "synthes"
]

BAN_WORDS = [
    "grafik tasarım", "basın ilan", "videoklip", "afiş", "tipografi", "alfabe tasarım",
    "sayfa tasarım", "takı kültür", "seramik tasarım", "endüstriyel seramik", "mobilya",
    "iç mekan", "tiyatro", "sıhhi tesisat", "uçak tasarım", "motorlu çapa", "disk tasarım",
    "soğutma kulesi", "su yapıları", "taşkın hidrograf", "atıksu arıtma tesisi",
    "odyometre", "ultrasonik alıcı", "instrument design", "cihaz tasarım", "eğri ve yüzey",
    "besleyici tasarım", "social justice", "teacher education", "language teaching",
    "curriculum", "pedagog", "eğitim", "öğretim", "mimarlık", "kentsel",
    "şehir ve bölge", "user interface", "flight envelope", "motor yacht", "manufacturing",
    "masonry", "montaj hattı", "piliç", "nugget", "ses sentez", "konuşma sentez",
    "türbülans", "rüzgar tüneli", "takım tasarımı", "web tasarım", "oyun tasarım"
]

CHEM_RE = re.compile("|".join(re.escape(w) for w in CHEM_WORDS), re.I)
BAN_RE = re.compile("|".join(re.escape(w) for w in BAN_WORDS), re.I)

birlesik = df["Baslik"].fillna("") + " " + df["Konu"].fillna("")
keep_mask = birlesik.str.contains(CHEM_RE, regex=True) & (~birlesik.str.contains(BAN_RE, regex=True))

df_clean = df[keep_mask].copy()
df_drop = df[~keep_mask].copy()

df_clean.to_excel(clean_path, index=False)
df_drop.to_excel(dropped_path, index=False)

print(f"Önceki Toplam Tez       : {len(df):,}")
print(f"Net Temiz Kimya Tezi    : {len(df_clean):,}")
print(f"Elenen Kimya Dışı Tez   : {len(df_drop):,}\n")
print(df_clean["Kategori"].value_counts().to_string())
print("\n--- YENİ ELENENLERDEN ÖRNEK 10 BAŞLIK ---")
for t in df_drop["Baslik"].head(10):
    print("  x", t[:115])
