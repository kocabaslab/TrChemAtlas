import re
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rdkit import Chem, RDLogger
from rdkit.Chem import QED, FilterCatalog
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

BASE = Path.home() / "TrChemAtlas"
SUPP = BASE / "supplementary"
FIG_DIR = BASE / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

params = FilterCatalog.FilterCatalogParams()
params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
PAINS_CATALOG = FilterCatalog.FilterCatalog(params)

def analyze_row(row_dict: dict) -> dict:
    smi = str(row_dict.get("Canonical_SMILES", row_dict.get("SMILES", ""))).strip()
    mol = Chem.MolFromSmiles(smi) if smi and smi != "nan" else None
    if mol is None:
        return {**row_dict, "Murcko_Scaffold": "", "QED": np.nan, "PAINS_Alert": "Invalid"}
    try:
        scaf_mol = MurckoScaffold.GetScaffoldForMol(mol)
        scaf_smi = Chem.MolToSmiles(scaf_mol, canonical=True) if scaf_mol and scaf_mol.GetNumAtoms() > 0 else "Acyclic"
    except Exception:
        scaf_smi = ""
    try:
        qed_val = round(float(QED.qed(mol)), 4)
    except Exception:
        qed_val = np.nan
    try:
        entry = PAINS_CATALOG.GetFirstMatch(mol)
        pains_lbl = entry.GetDescription() if entry is not None else "Clean (No PAINS)"
    except Exception:
        pains_lbl = "Unknown"
    return {**row_dict, "Murcko_Scaffold": scaf_smi, "QED": qed_val, "PAINS_Alert": pains_lbl}

if __name__ == "__main__":
    dfs = []
    for f in sorted(SUPP.glob("*Molecules*.xlsx")):
        d = pd.read_excel(f)
        if "Year" not in d.columns:
            m_yr = re.search(r"(19\d{2}|20\d{2})", f.name)
            d["Year"] = int(m_yr.group(1)) if m_yr else 0
        dfs.append(d)
    m = pd.concat(dfs, ignore_index=True)
    if "InChIKey" in m.columns:
        m = m.drop_duplicates(subset=["InChIKey"]).reset_index(drop=True)
    if "Molecule_ID" not in m.columns:
        m["Molecule_ID"] = [f"TR-MOL-{i+1:05d}" for i in range(len(m))]

    print(f"[*] {len(m):,} benzersiz molekul uzerinde Murcko Scaffold + QED + PAINS analizi basliyor (6 cekirdek)...")
    with ProcessPoolExecutor(max_workers=1) as ex:
        enriched = list(ex.map(analyze_row, m.to_dict("records"), chunksize=250))

    df = pd.DataFrame(enriched)
    valid = df[df["QED"].notna()].copy()

    n_scaffolds = valid[valid["Murcko_Scaffold"].isin(["", "Acyclic"]) == False]["Murcko_Scaffold"].nunique()
    acyclic_cnt = (valid["Murcko_Scaffold"] == "Acyclic").sum()
    pains_clean = (valid["PAINS_Alert"] == "Clean (No PAINS)").sum()
    mean_qed = valid["QED"].mean()
    high_qed = (valid["QED"] >= 0.5).sum()

    scaf_counts = valid[valid["Murcko_Scaffold"].isin(["", "Acyclic"]) == False]["Murcko_Scaffold"].value_counts()
    df_scaf_summary = pd.DataFrame({
        "Rank": range(1, len(scaf_counts) + 1),
        "Murcko_Scaffold_SMILES": scaf_counts.index,
        "Molecule_Count": scaf_counts.values,
        "Share_Pct": np.round(scaf_counts.values / len(valid) * 100, 3)
    })

    out_xlsx = SUPP / "Supplementary_Table_S3_Scaffold_QED_PAINS.xlsx"
    keep_cols = [c for c in ["Molecule_ID", "Year", "InChIKey", "Canonical_SMILES", "Novelty_Status", "MW", "cLogP", "TPSA", "QED", "PAINS_Alert", "Murcko_Scaffold"] if c in valid.columns]
    with pd.ExcelWriter(out_xlsx, engine="openpyxl") as writer:
        df_scaf_summary.head(250).to_excel(writer, sheet_name="Top_250_Murcko_Scaffolds", index=False)
        valid[keep_cols].to_excel(writer, sheet_name="All_Molecules_QED_PAINS", index=False)

    print(f"[+] Analiz tamamlandi -> {out_xlsx}")
    print(f"    - Benzersiz Murcko Iskelet Sayisi : {n_scaffolds:,} (Asiklik: {acyclic_cnt:,})")
    print(f"    - Ortalama QED Puani              : {mean_qed:.3f} (QED >= 0.50: {high_qed:,} / %{high_qed/len(valid)*100:.1f})")
    print(f"    - PAINS Temiz Orani               : {pains_clean:,} / {len(valid):,} (%{pains_clean/len(valid)*100:.1f})")

    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    yr_grp = valid[pd.to_numeric(valid["Year"], errors="coerce").fillna(0) >= 1983].copy()
    yr_grp["Year"] = yr_grp["Year"].astype(int)
    yr_grp["Nov_Group"] = np.where(yr_grp["Novelty_Status"].astype(str).str.contains("Novel", na=False), "Novel (Dark Chemical Space)",
                          np.where(yr_grp["Novelty_Status"].astype(str).str.contains("PubChem", na=False), "PubChem Only", "ChEMBL Annotated"))
    piv = yr_grp.pivot_table(index="Year", columns="Nov_Group", values="InChIKey", aggfunc="count", fill_value=0)
    for col in ["Novel (Dark Chemical Space)", "PubChem Only", "ChEMBL Annotated"]:
        if col not in piv.columns:
            piv[col] = 0
    piv = piv.reindex(range(1983, 2027), fill_value=0)[["Novel (Dark Chemical Space)", "PubChem Only", "ChEMBL Annotated"]]

    fig, ax = plt.subplots(figsize=(10, 4.8), dpi=300)
    piv.plot(kind="bar", stacked=True, ax=ax, color=["#0f766e", "#0284c7", "#f59e0b"], width=0.78)
    ax.set_title(f"Temporal Distribution & Chemical Novelty of Extracted Molecules (n = {len(valid):,})", fontweight="bold", pad=12)
    ax.set_xlabel("Dissertation Year (1983–2026)")
    ax.set_ylabel("Unique Molecules (InChIKey)")
    ax.legend(frameon=False, loc="upper left")
    plt.xticks(rotation=45, ha="right")
    plt.tight_layout()
    plt.savefig(FIG_DIR / "Fig1_Temporal_Novelty_Growth.png", dpi=300)
    plt.close()

    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2), dpi=300)
    nov_mask = valid["Novelty_Status"].astype(str).str.contains("Novel", na=False)
    for ax, col, title, rng in [
        (axes[0], "QED", "Drug-Likeness (QED Score)", (0, 1)),
        (axes[1], "MW", "Molecular Weight (Da)", (50, 900)),
        (axes[2], "cLogP", "Lipophilicity (cLogP)", (-3, 9))
    ]:
        if col not in valid.columns:
            continue
        s_nov = pd.to_numeric(valid.loc[nov_mask, col], errors="coerce").dropna()
        s_kno = pd.to_numeric(valid.loc[~nov_mask, col], errors="coerce").dropna()
        s_nov = s_nov[(s_nov >= rng[0]) & (s_nov <= rng[1])]
        s_kno = s_kno[(s_kno >= rng[0]) & (s_kno <= rng[1])]
        ax.hist(s_nov, bins=32, alpha=0.72, density=True, color="#0f766e", label=f"Dark Space (n={len(s_nov):,})")
        ax.hist(s_kno, bins=32, alpha=0.55, density=True, color="#d97706", label=f"Known DBs (n={len(s_kno):,})")
        ax.set_title(title, fontweight="bold")
        ax.set_ylabel("Density" if ax == axes[0] else "")
        ax.legend(frameon=False, fontsize=8.5)
    plt.tight_layout()
    plt.savefig(FIG_DIR / "Fig2_Physicochemical_QED_PAINS.png", dpi=300)
    plt.close()

    top15 = df_scaf_summary.head(15).iloc[::-1]
    fig, ax = plt.subplots(figsize=(10, 5.2), dpi=300)
    labels = [s if len(s) <= 38 else s[:35] + "..." for s in top15["Murcko_Scaffold_SMILES"]]
    bars = ax.barh(labels, top15["Molecule_Count"], color="#1e40af", height=0.72)
    ax.set_title("Top 15 Bemis–Murcko Ring Scaffolds Across Turkish Chemistry Dissertations", fontweight="bold", pad=10)
    ax.set_xlabel("Number of Unique Molecules")
    for bar, cnt, pct in zip(bars, top15["Molecule_Count"], top15["Share_Pct"]):
        ax.text(bar.get_width() + max(top15["Molecule_Count"])*0.012, bar.get_y() + bar.get_height()/2,
                f"{cnt:,} ({pct:.1f}%)", va="center", fontsize=8.5)
    ax.set_xlim(0, max(top15["Molecule_Count"]) * 1.18)
    plt.tight_layout()
    plt.savefig(FIG_DIR / "Fig3_Top_Murcko_Scaffolds.png", dpi=300)
    plt.close()
    print(f"[+] 3 yuksek cozunurluklu figur (300 DPI) kaydedildi -> {FIG_DIR}")
