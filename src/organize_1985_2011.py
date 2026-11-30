import re, shutil, zipfile
from pathlib import Path

BASE_TEZLER = Path.home() / "TrChemAtlas/tezler"
TARGET_YEARS = {str(y) for y in range(1985, 2012)}

# 1. ZIP arsivlerini ilgili yil klasorlerine ac
for zpath in sorted(BASE_TEZLER.glob("*.zip")):
    ym = re.search(r"(198[5-9]|199\d|200\d|201[01])", zpath.name)
    if not ym:
        continue
    yr = ym.group(1)
    yr_dir = BASE_TEZLER / yr
    yr_dir.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(zpath, "r") as zf:
        for member in zf.infolist():
            if member.is_dir() or not member.filename.lower().endswith(".pdf"):
                continue
            fname = Path(member.filename).name
            out_pdf = yr_dir / fname
            if not out_pdf.exists():
                with zf.open(member) as src_f, out_pdf.open("wb") as dst_f:
                    shutil.copyfileobj(src_f, dst_f)

# 2. Alt klasorleri (orn. 1985_12 veya 1998_tezler) standart 1985..2011 klasorlerine tasi
for item in sorted(BASE_TEZLER.iterdir()):
    if not item.is_dir():
        continue
    if item.name in TARGET_YEARS or item.name.endswith("_active") or item.name in {"2024", "2025", "2026"}:
        continue
    ym = re.search(r"(198[5-9]|199\d|200\d|201[01])", item.name)
    if ym:
        yr = ym.group(1)
        yr_dir = BASE_TEZLER / yr
        yr_dir.mkdir(parents=True, exist_ok=True)
        for pdf in item.rglob("*.pdf"):
            dst = yr_dir / pdf.name
            if not dst.exists():
                shutil.move(str(pdf), str(dst))

# 3. Kok dizine dogrudan atilmis PDF varsa yilina gore tasi
for pdf in sorted(BASE_TEZLER.glob("*.pdf")):
    ym = re.search(r"(198[5-9]|199\d|200\d|201[01])", pdf.name)
    if ym:
        yr = ym.group(1)
        yr_dir = BASE_TEZLER / yr
        yr_dir.mkdir(parents=True, exist_ok=True)
        dst = yr_dir / pdf.name
        if not dst.exists():
            shutil.move(str(pdf), str(dst))

print("=== 1985 - 2011 YIL BAZLI PDF ENVANTERI ===")
total = 0
for y in range(1985, 2012):
    ydir = BASE_TEZLER / str(y)
    cnt = len(list(ydir.glob("*.pdf"))) if ydir.exists() else 0
    total += cnt
    if cnt > 0:
        print(f"  Yil {y}: {cnt:4d} PDF")
print(f"TOPLAM 1985-2011 PDF SAYISI: {total}")
