import csv
import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path.home() / "TrChemAtlas"
ARCHIVE = ROOT / "data" / "Archive"
CHEM_PY = str(Path.home() / "miniforge3/envs/chem_core/bin/python")
STEP3_RUNNER = str(ROOT / "src/step3_runner.py")
WORKER = str(ROOT / "src/step3_molscribe_worker.py")
CHUNK_SIZE = 40


def find_year_dirs():
    matched = []
    for p in sorted(ARCHIVE.iterdir()):
        if not p.is_dir():
            continue
        m = re.match(r"^(\d{4})_", p.name)
        if m and 2008 <= int(m.group(1)) <= 2009:
            matched.append((int(m.group(1)), p))
    return matched


def main():
    year_dirs = find_year_dirs()
    print(f"Bulunan arsiv klasoru (1984-2009): {len(year_dirs)}", flush=True)
    summary = []

    for year, src_dir in year_dirs:
        pdfs = sorted(src_dir.glob("*.pdf"))
        per_tez = ROOT / f"ciktilar_{year}" / "tez_bazli_raporlar"
        per_tez.mkdir(parents=True, exist_ok=True)
        out_csv = ROOT / f"ciktilar_{year}" / "YOKTEZ_TOPLU_RGROUP_TABLOSU.csv"

        print(f"\n=== [{year}] {src_dir.name} | {len(pdfs)} PDF ===", flush=True)
        items = [{"path": str(pdf), "tez_no": pdf.stem} for pdf in pdfs]

        for i in range(0, len(items), CHUNK_SIZE):
            chunk = items[i:i + CHUNK_SIZE]
            print(f"  >>> SCAN parti {i // CHUNK_SIZE + 1} ({len(chunk)} PDF)", flush=True)
            subprocess.run(
                [CHEM_PY, STEP3_RUNNER, "scan", str(per_tez), json.dumps(chunk)],
                check=True,
            )

        non_empty_raw = sum(
            1 for f in per_tez.glob("TR-*/.step3_rgroup_raw.json") if f.stat().st_size > 10
        )
        print(f"  >>> Dolu .step3_rgroup_raw.json: {non_empty_raw}", flush=True)

        if non_empty_raw > 0:
            subprocess.run(
                ["conda", "run", "--no-capture-output", "-n", "ocsr_gpu", "python", WORKER, str(per_tez)],
                check=True,
            )

        subprocess.run(
            [
                CHEM_PY,
                "-c",
                (
                    f"import sys; sys.path.insert(0, {str(ROOT / 'src')!r}); "
                    f"from step3_runner import build_molzip; build_molzip({str(per_tez)!r})"
                ),
            ],
            check=True,
        )

        csv_rows = 0
        if out_csv.exists():
            with out_csv.open("r", encoding="utf-8-sig", newline="") as fh:
                csv_rows = sum(1 for _ in csv.DictReader(fh))
        summary.append((year, src_dir.name, len(pdfs), non_empty_raw, csv_rows))

    print("\n=== 1984-2009 R-GROUP OZETI ===", flush=True)
    for year, name, n_pdf, n_raw, n_csv in summary:
        print(f"{year} ({name}): PDF={n_pdf} | dolu_raw={n_raw} | csv_satir={n_csv}", flush=True)


if __name__ == "__main__":
    main()
