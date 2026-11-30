import argparse, random, time
from pathlib import Path
import pandas as pd
from playwright.sync_api import sync_playwright

YOKTEZ_URL = "https://tez.yok.gov.tr/UlusalTezMerkezi/"

def download_theses(excel_path: Path, out_dir: Path, year: int | None, limit: int):
    df = pd.read_excel(excel_path)
    year_col = next(c for c in df.columns if c.lower() in ("year", "yil", "yıl"))
    id_col = next(c for c in df.columns if c.lower() in ("thesis_id", "tez_no", "tezno", "id"))

    if year is not None:
        df = df[df[year_col] == year]
    df = df.sort_values(by=year_col, ascending=False)

    out_dir.mkdir(parents=True, exist_ok=True)
    existing = {p.stem.split("_")[-1] for p in out_dir.rglob("*.pdf")}

    targets = []
    for _, row in df.iterrows():
        tid = str(row[id_col]).strip().split(".")[0]
        yr = int(row[year_col])
        if tid.isdigit() and tid not in existing:
            targets.append((yr, tid))
        if len(targets) >= limit:
            break

    print(f"[*] Indirilecek yeni tez sayisi: {len(targets)} (Mevcut atlanan: {len(existing)})", flush=True)
    if not targets:
        return

    with sync_playwright() as p:
        browser = p.chromium.launch(
            channel="chrome",
            headless=False,
            args=["--disable-blink-features=AutomationControlled", "--ignore-certificate-errors"],
        )
        context = browser.new_context(
            accept_downloads=True,
            ignore_https_errors=True,
            viewport={"width": 1366, "height": 860},
            locale="tr-TR",
            user_agent="Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/124.0.0.0 Safari/537.36",
        )
        page = context.new_page()

        for idx, (yr, tid) in enumerate(targets, 1):
            yr_dir = out_dir / str(yr)
            yr_dir.mkdir(parents=True, exist_ok=True)
            target_pdf = yr_dir / f"YOKTEZ_{yr}_{tid}.pdf"
            if target_pdf.exists():
                continue

            print(f"[{idx}/{len(targets)}] Tez No {tid} ({yr}) araniyor...", end=" ", flush=True)
            try:
                page.goto(YOKTEZ_URL, wait_until="commit", timeout=45000)
                page.wait_for_selector("input[type='text']", timeout=15000)

                # "Tez No" kriterini sec (hem standart <select> hem ozel acilir menu destegi)
                select_loc = page.locator("select").first
                if select_loc.count() > 0 and select_loc.is_visible():
                    try:
                        select_loc.select_option(value="8")
                    except Exception:
                        select_loc.select_option(label="Tez No")
                else:
                    # Ozel dropdown acilir menusu varsa tikla ve "Tez No" sec
                    dd = page.locator("text=Tümü").first
                    if dd.count() > 0:
                        dd.click()
                        page.wait_for_timeout(400)
                        page.locator("text=Tez No").first.click()

                # Arama kutusuna Tez No yaz ve Enter / Bul butonuna bas
                search_input = page.locator("input[type='text']:visible").first
                search_input.fill(tid)
                page.wait_for_timeout(400)
                bul_btn = page.locator("input[value*='Bul']:visible, button:has-text('Bul'):visible").first
                if bul_btn.count() > 0:
                    bul_btn.click()
                else:
                    search_input.press("Enter")

                # Sonuc tablosunda Tez No baglantisini bekle ve tikla
                tez_link = page.locator(f"a:has-text('{tid}'), td:has-text('{tid}')").first
                tez_link.wait_for(state="visible", timeout=15000)
                tez_link.click()
                page.wait_for_timeout(1800)

                # Acilan detay penceresindeki PDF ikonunu / linkini bul
                pdf_link = page.locator("a[href*='tezDetay'], a[href*='.pdf'], img[src*='pdf']").first
                if pdf_link.count() == 0:
                    print("-> Kisitli / PDF linki yok (atlandi).", flush=True)
                else:
                    with page.expect_download(timeout=45000) as dl_info:
                        pdf_link.click()
                    download = dl_info.value
                    download.save_as(str(target_pdf))
                    kb = target_pdf.stat().st_size // 1024
                    print(f"-> INDIRILDI ({kb} KB)", flush=True)

            except Exception as e:
                print(f"-> Hata: {str(e).splitlines()[0]}", flush=True)

            time.sleep(random.uniform(3.2, 5.5))

        browser.close()

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--excel", default=str(Path.home() / "TrChemAtlas/data/TrChemAtlas_Curated_7944_Theses.xlsx"))
    ap.add_argument("--out", default=str(Path.home() / "TrChemAtlas/tezler"))
    ap.add_argument("--year", type=int, default=2024)
    ap.add_argument("--limit", type=int, default=5)
    args = ap.parse_args()
    download_theses(Path(args.excel), Path(args.out), args.year, args.limit)
