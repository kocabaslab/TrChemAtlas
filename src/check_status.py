import datetime, subprocess
from pathlib import Path
import pandas as pd

tez_root = Path.home() / "TrChemAtlas/tezler"
supp = Path.home() / "TrChemAtlas/supplementary"

ps = subprocess.getoutput("ps -ef | grep -E \"_runner_[0-9]+\" | grep -v grep")
active_yr = ps.split("_runner_")[1].split(".py")[0] if "_runner_" in ps else "Tamamlandi"

done_files = sorted(supp.glob("Novelty_*_Molecules.xlsx"), key=lambda f: f.stat().st_mtime)
done_set = {int(f.name.split("_")[1]) for f in done_files}

recent = [f for f in done_files if int(f.name.split("_")[1]) >= 1998]
rem_years = [y for y in range(1998, 2022) if y not in done_set and (tez_root / str(y)).exists()]
rem_pdfs = sum(len(list((tez_root / str(y)).glob("*.pdf"))) for y in rem_years)

if len(recent) >= 2:
    r_yrs = [int(f.name.split("_")[1]) for f in recent]
    r_pdfs = sum(len(list((tez_root / str(y)).glob("*.pdf"))) for y in r_yrs if (tez_root / str(y)).exists())
    elapsed_m = (recent[-1].stat().st_mtime - recent[0].stat().st_mtime) / 60.0
    avg = elapsed_m / max(r_pdfs, 1)
    eta_h = (rem_pdfs * avg) / 60.0
    eta_dt = datetime.datetime.now() + datetime.timedelta(hours=eta_h)
    speed_txt = f"{avg:.2f} dk/tez | Kalan: {rem_pdfs} PDF (~{eta_h:.1f} saat / {eta_h/24:.1f} gun) | Tahmini Bitis: {eta_dt:%d %b %Y %H:%M}"
else:
    speed_txt = f"Hiz olculuyor (en az 2 yeni yil tamamlaninca netlesir) | Kalan: {rem_pdfs} PDF"

dfs = [pd.read_excel(f) for f in supp.glob("*Molecules*.xlsx")]
m = pd.concat(dfs, ignore_index=True)
u = m.drop_duplicates(subset=["InChIKey"])
nov = (u["Novelty_Status"] == "Novel (Dark Chemical Space)").sum()

print(f"Aktif Yil: {active_yr} | Tamamlanan Yil: {len(done_set)}")
print(speed_txt)
print(f"Toplam Benzersiz Molekul: {len(u):,} (Dark Chemical Space: {nov:,})")
