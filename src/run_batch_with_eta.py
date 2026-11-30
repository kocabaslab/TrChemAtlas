import argparse, datetime, shutil, subprocess, time
from pathlib import Path

def fmt_duration(sec: float) -> str:
    sec = int(max(0, sec))
    h, rem = divmod(sec, 3600)
    m, s = divmod(rem, 60)
    return f"{h:02d}:{m:02d}:{s:02d}"

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src-dir", required=True)
    ap.add_argument("--work-input", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--novelty-out", default="")
    ap.add_argument("--batch-size", type=int, default=5)
    args = ap.parse_args()

    src_dir = Path(args.src_dir).expanduser()
    work_in = Path(args.work_input).expanduser()
    out_dir = Path(args.out_dir).expanduser()
    work_in.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    base_script = Path.home() / "TrChemAtlas/src/05_extract_2d_3d_smiles.py"
    runner_script = Path.home() / "TrChemAtlas/src/_active_batch_runner.py"
    txt = base_script.read_text(encoding="utf-8")
    txt = txt.replace('INPUT_DIR = Path.home() / "TrChemAtlas/tezler/2026"', f'INPUT_DIR = Path("{work_in}")')
    txt = txt.replace('OUTPUT_DIR = Path.home() / "TrChemAtlas/ciktilar_2026"', f'OUTPUT_DIR = Path("{out_dir}")')
    runner_script.write_text(txt, encoding="utf-8")

    all_pdfs = sorted(src_dir.glob("*.pdf"))
    total = len(all_pdfs)
    if total == 0:
        print(f"[!] {src_dir} icinde PDF bulunamadi.", flush=True)
        return

    t0 = time.time()
    est_init_sec = total * 435.0
    eta_init = (datetime.datetime.now() + datetime.timedelta(seconds=est_init_sec)).strftime("%H:%M:%S")
    print("================================================================================", flush=True)
    print(f"[BASLADI] Toplam {total} PDF | Parti boyutu: {args.batch_size} | Baslangic: {datetime.datetime.now().strftime('%H:%M:%S')}", flush=True)
    print(f"[ILK TAHMIN] 2026 pilot hizina (435 sn/tez) gore tahmini sure: {fmt_duration(est_init_sec)} | Ilk ETA: {eta_init}", flush=True)
    print("================================================================================", flush=True)

    py_bin = str(Path.home() / "miniforge3/envs/chem_core/bin/python")
    for idx in range(0, total, args.batch_size):
        batch = all_pdfs[idx : idx + args.batch_size]
        for pdf in batch:
            dst = work_in / pdf.name
            if not dst.exists():
                shutil.copy2(pdf, dst)

        b_start = time.time()
        subprocess.run([py_bin, "-u", str(runner_script)], check=False)

        done = min(idx + len(batch), total)
        elapsed = time.time() - t0
        avg_per_pdf = elapsed / done
        rem_sec = avg_per_pdf * (total - done)
        eta_dt = datetime.datetime.now() + datetime.timedelta(seconds=rem_sec)
        pct = (done / total) * 100.0

        print(
            f"\n>>> [ILERLEME: {done}/{total} (%{pct:.1f})] "
            f"Parti: {fmt_duration(time.time() - b_start)} | "
            f"Gecen: {fmt_duration(elapsed)} | "
            f"Hiz: {avg_per_pdf:.1f} sn/tez | "
            f"Kalan: {fmt_duration(rem_sec)} | "
            f"TAHMINI BITIS (ETA): {eta_dt.strftime('%Y-%m-%d %H:%M:%S')} <<<\n",
            flush=True,
        )

    print(f"[EXTRACTION TAMAMLANDI] Toplam {total} tez islendi | Toplam Sure: {fmt_duration(time.time() - t0)}", flush=True)

    if args.novelty_out:
        in_xlsx = out_dir / "YOKTEZ_ANA_VERITABANI.xlsx"
        nov_script = Path.home() / "TrChemAtlas/src/08_check_novelty_pubchem_chembl.py"
        if in_xlsx.exists() and nov_script.exists():
            print(f"[NOVELTY BASLIYOR] PubChem ve ChEMBL kontrolu calistiriliyor...", flush=True)
            subprocess.run([py_bin, "-u", str(nov_script), "--input", str(in_xlsx), "--output", args.novelty_out], check=False)

if __name__ == "__main__":
    main()
