import argparse, datetime, shutil, subprocess, time
from pathlib import Path

def fmt_dur(sec: float) -> str:
    sec = int(max(0, sec))
    h, rem = divmod(sec, 3600)
    m, s = divmod(rem, 60)
    return f"{h:02d}:{m:02d}:{s:02d}"

def run_single_year(year: int, batch_size: int, py_bin: str):
    src_dir = Path.home() / f"TrChemAtlas/tezler/{year}"
    work_in = Path.home() / f"TrChemAtlas/tezler/{year}_active"
    out_dir = Path.home() / f"TrChemAtlas/ciktilar_{year}"
    nov_out = Path.home() / f"TrChemAtlas/supplementary/Novelty_{year}_Molecules.xlsx"

    pdfs = sorted(src_dir.glob("*.pdf")) if src_dir.exists() else []
    total = len(pdfs)
    if total == 0:
        print(f"[ATLANDI] Yil {year}: PDF bulunamadi.", flush=True)
        return

    # Eger bu yil zaten tamamen islendi ve novelty dosyasi olustuysa atla
    done_dirs = len(list((out_dir / "tez_bazli_raporlar").glob("TR-*"))) if (out_dir / "tez_bazli_raporlar").exists() else 0
    if nov_out.exists() and done_dirs >= total:
        print(f"[ZATEN TAMAMLANMIS] Yil {year}: {done_dirs}/{total} tez ve {nov_out.name} mevcut, sonraki yila geciliyor.", flush=True)
        return

    work_in.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    base_script = Path.home() / "TrChemAtlas/src/05_extract_2d_3d_smiles.py"
    runner_script = Path.home() / f"TrChemAtlas/src/_runner_{year}.py"
    txt = base_script.read_text(encoding="utf-8")
    txt = txt.replace('INPUT_DIR = Path.home() / "TrChemAtlas/tezler/2026"', f'INPUT_DIR = Path("{work_in}")')
    txt = txt.replace('OUTPUT_DIR = Path.home() / "TrChemAtlas/ciktilar_2026"', f'OUTPUT_DIR = Path("{out_dir}")')
    runner_script.write_text(txt, encoding="utf-8")

    t0 = time.time()
    print(f"\n================================================================================", flush=True)
    print(f"[YIL BASLADI: {year}] Toplam {total} PDF | Parti: {batch_size} | Saat: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    print(f"================================================================================", flush=True)

    for idx in range(0, total, batch_size):
        batch = pdfs[idx : idx + batch_size]
        for pdf in batch:
            dst = work_in / pdf.name
            if not dst.exists():
                shutil.copy2(pdf, dst)

        b_start = time.time()
        subprocess.run([py_bin, "-u", str(runner_script)], check=False)

        done = min(idx + len(batch), total)
        elapsed = time.time() - t0
        avg_sec = elapsed / done
        rem_sec = avg_sec * (total - done)
        eta_dt = datetime.datetime.now() + datetime.timedelta(seconds=rem_sec)
        pct = (done / total) * 100.0

        print(
            f">>> [YIL {year} | {done}/{total} (%{pct:.1f})] "
            f"Parti: {fmt_dur(time.time() - b_start)} | "
            f"Gecen: {fmt_dur(elapsed)} | "
            f"Hiz: {avg_sec:.1f} sn/tez | "
            f"Kalan: {fmt_dur(rem_sec)} | "
            f"YIL ETA: {eta_dt.strftime('%Y-%m-%d %H:%M:%S')} <<<",
            flush=True,
        )

    # Yil bitince otomatik PubChem & ChEMBL Novelty kontrolu
    ana_xlsx = out_dir / "YOKTEZ_ANA_VERITABANI.xlsx"
    nov_script = Path.home() / "TrChemAtlas/src/08_check_novelty_pubchem_chembl.py"
    if ana_xlsx.exists() and nov_script.exists():
        print(f"[NOVELTY KONTROLU: {year}] PubChem & ChEMBL sorgulaniyor...", flush=True)
        subprocess.run([py_bin, "-u", str(nov_script), "--input", str(ana_xlsx), "--output", str(nov_out)], check=False)

    if runner_script.exists():
        runner_script.unlink()
    print(f"[YIL TAMAMLANDI: {year}] Toplam Sure: {fmt_dur(time.time() - t0)}", flush=True)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start-year", type=int, default=2011)
    ap.add_argument("--end-year", type=int, default=2026)
    ap.add_argument("--batch-size", type=int, default=25)
    args = ap.parse_args()

    py_bin = str(Path.home() / "miniforge3/envs/chem_core/bin/python")
    q_start = time.time()
    years = list(range(args.start_year, args.end_year + 1))
    print(f"*** SIRALI YIL KUYRUGU BASLATILDI ({args.start_year} -> {args.end_year}) ***", flush=True)

    for i, yr in enumerate(years, 1):
        print(f"\n[KUYRUK DURUMU: {i}/{len(years)} -> Siradaki Yil: {yr}]", flush=True)
        run_single_year(yr, args.batch_size, py_bin)

    print(f"\n*** TUM 2011-2026 KUYRUGU TAMAMLANDI | TOPLAM SURE: {fmt_dur(time.time() - q_start)} ***", flush=True)

if __name__ == "__main__":
    main()
