import re
from pathlib import Path
import pandas as pd
from playwright.sync_api import sync_playwright

CHEM_WORDS = [
    "kimya", "chem", "eczacılık", "farmasötik", "pharmac", "biyokimya", "biochem",
    "molekül", "molecul", "bileşik", "compound", "türev", "derivative", "analog",
    "organik", "organic", "heterosiklik", "heterocyclic", "aromatik", "aromatic",
    "polimer", "polymer", "kompleks", "complex", "ligand", "şelat", "kataliz",
    "schiff", "imin", "amin", "amid", "ester", "eter", "keton", "aldehit",
    "sülfonamid", "tiyoüre", "benzimidazol", "benzoksazol", "benzotiyazol",
    "imidazol", "tiyazol", "pirazol", "triazol", "tetrazol", "oksadiazol",
    "tiyadiazol", "piridin", "pirimidin", "kinolin", "indol", "pirol", "tiyofen",
    "furan", "kumarin", "kalkon", "flavon", "ftalosiyanin", "porfirin",
    "ilaç", "drug", "antikanser", "sitotoksi", "antimikrobiy", "antibakteri",
    "antifungal", "antiviral", "antioksidan", "inhibit", "enzim", "peptid",
    "steroid", "alkaloid", "terpen", "glikozid", "sübstitüe", "difenil", "fenil",
    "metil", "etil", "sentez", "synthes"
]
BAN_WORDS = [
    "grafik tasarım", "mimarlık", "kentsel", "eğitim", "öğretim", "tiyatro",
    "mobilya", "iç mekan", "ses sentez", "konuşma sentez", "türbülans"
]
CHEM_RE = re.compile("|".join(re.escape(w) for w in CHEM_WORDS), re.I)
BAN_RE = re.compile("|".join(re.escape(w) for w in BAN_WORDS), re.I)

QUERIES = ["1,3-difenil", "sentez", "türev", "bileşik", "kompleks", "reaksiyon", "kataliz", "polimer", "alkaloid", "ester", "amin", "keton", "asit"]
rows = {}

with sync_playwright() as p:
    browser = p.chromium.launch(headless=False)
    page = browser.new_page()
    for q in QUERIES:
        try:
            page.goto("https://yok.gov.tr", wait_until="commit", timeout=45000)
            page.wait_for_selector("input[type='text']", timeout=15000)
            inp = page.locator("input[type='text']").first
            inp.fill(q)
            btn = page.locator("input[value*='Bul'], button:has-text('Bul'), input[type='submit']").first
            btn.click()
            page.wait_for_timeout(4000)
            trs = page.locator("table tr")
            for r_idx in range(trs.count()):
                tds = [" ".join(t.split()) for t in trs.nth(r_idx).locator("td").all_text_contents()]
                row_txt = " | ".join(tds)
                m_yr = re.search(r"\b(1983|1984)\b", row_txt)
                if m_yr and len(tds) >= 4:
                    tid = next((c for c in tds if c.isdigit()), "")
                    if tid:
                        rows[tid] = {
                            "Tez_No": tid,
                            "Yil": int(m_yr.group(1)),
                            "Ham_Satir": row_txt,
                            "Arama_Terimi": q
                        }
            print(f"[{q}] -> su ana kadar benzersiz 1983-1984 kaydi: {len(rows)}")
        except Exception as e:
            print(f"[Uyari - {q}]: {e}")
    browser.close()

df = pd.DataFrame(list(rows.values()))
out_path = Path.home() / "TrChemAtlas/supplementary/Missing_1983_1984_Theses_List.xlsx"
if len(df) > 0:
    df = df[df["Ham_Satir"].str.contains(CHEM_RE, regex=True) & (~df["Ham_Satir"].str.contains(BAN_RE, regex=True))].sort_values(["Yil", "Tez_No"])
    df.to_excel(out_path, index=False)
    print(f"\nTAMAMLANDI: {len(df)} adet 1983-1984 kimya/ecza tezi -> {out_path}")
    print(df[["Tez_No", "Yil", "Ham_Satir"]].to_string(index=False))
else:
    print("\n1983-1984 icin kayit bulunamadi.")
