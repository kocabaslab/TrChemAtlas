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

SCAFFOLD_NAMES = {
    "c1ccccc1": "Benzene",
    "O=c1ccc2ccccc2o1": "Coumarin",
    "O=C(C=Cc1ccccc1)c1ccccc1": "Chalcone",
    "c1ccc2[nH]ccc2c1": "Indole",
    "c1ccc2[nH]cnc2c1": "Benzimidazole",
    "c1ccc2ncsc2c1": "Benzothiazole",
    "c1ccc2ncccc2c1": "Quinoline",
    "c1ccc(-c2nnco2)cc1": "Phenyl-1,3,4-oxadiazole",
    "c1ccc(-c2nnc[nH]2)cc1": "Phenyl-1,2,4-triazole",
    "c1ccc(-c2nc3ccccc3[nH]2)cc1": "2-Phenylbenzimidazole",
    "c1ccc(CNc2ccccc2)cc1": "N-Benzylaniline",
    "O=C(Nc1ccccc1)c1ccccc1": "Benzanilide",
    "c1ccc(-c2ccccc2)cc1": "Biphenyl",
    "c1ccncc1": "Pyridine",
    "c1cncnc1": "Pyrimidine",
    "O=C1NC(=O)c2ccccc21": "Phthalimide",
    "O=C1Nc2ccccc2C1=O": "Isatin",
    "c1ccc2ccccc2c1": "Naphthalene",
    "c1ccc(-c2ccno2)cc1": "Phenylisoxazole",
    "c1ccc(-c2nncs2)cc1": "Phenyl-1,3,4-thiadiazole",
}

def label_scaffold(smi: str) -> str:
    name = SCAFFOLD_NAMES.get(smi)
    short_smi = smi if len(smi) <= 28 else smi[:25] + "..."
    return f"{name} ({short_smi})" if name else short_smi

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

    with ProcessPoolExecutor(max_workers=8) as ex:
        enriched = list(ex.map(analyze_row, m.to_dict("records"), chunksize=400))

    df = pd.DataFrame(enriched)
    valid = df[df["QED"].notna()].copy()

    n_scaffolds = valid[~valid["Murcko_Scaffold"].isin(["", "Acyclic"])]["Murcko_Scaffold"].nunique()
    pains_clean = (valid["PAINS_Alert"] == "Clean (No PAINS)").sum()
    mean_qed = valid["QED"].mean()

    scaf_counts = valid[~valid["Murcko_Scaffold"].isin(["", "Acyclic"])]["Murcko_Scaffold"].value_counts()
    df_scaf_summary = pd.DataFrame({
        "Rank": range(1, len(scaf_counts) + 1),
        "Murcko_Scaffold_SMILES": scaf_counts.index,
        "Scaffold_Label": [label_scaffold(s) for s in scaf_counts.index],
        "Molecule_Count": scaf_counts.values,
        "Share_Pct": np.round(scaf_counts.values / len(valid) * 100, 3)
    })

    out_xlsx = SUPP / "Supplementary_Table_S3_Scaffold_QED_PAINS.xlsx"
    keep_cols = [c for c in ["Molecule_ID", "Year", "InChIKey", "Canonical_SMILES", "Novelty_Status", "MW", "cLogP", "TPSA", "QED", "PAINS_Alert", "Murcko_Scaffold"] if c in valid.columns]
    with pd.ExcelWriter(out_xlsx, engine="openpyxl") as writer:
        df_scaf_summary.head(250).to_excel(writer, sheet_name="Top_250_Murcko_Scaffolds", index=False)
        valid[keep_cols].to_excel(writer, sheet_name="All_Molecules_QED_PAINS", index=False)

    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans", "Arial"], "font.size": 10, "axes.spines.top": False, "axes.spines.right": False})

    yr_grp = valid[pd.to_numeric(valid["Year"], errors="coerce").fillna(0) >= 1983].copy()
    yr_grp["Year"] = yr_grp["Year"].astype(int)
    yr_grp["Nov_Group"] = np.where(yr_grp["Novelty_Status"].astype(str).str.contains("Novel", na=False), "Novel (Dark Chemical Space)",
                          np.where(yr_grp["Novelty_Status"].astype(str).str.contains("PubChem", na=False), "PubChem Only", "ChEMBL & PubChem Annotated"))
    piv = yr_grp.pivot_table(index="Year", columns="Nov_Group", values="InChIKey", aggfunc="count", fill_value=0)
    cols = ["Novel (Dark Chemical Space)", "PubChem Only", "ChEMBL & PubChem Annotated"]
    for col in cols:
        if col not in piv.columns:
            piv[col] = 0
    piv = piv.reindex(range(1983, 2027), fill_value=0)[cols]

    nov_n, pub_n, chm_n = int(piv[cols[0]].sum()), int(piv[cols[1]].sum()), int(piv[cols[2]].sum())
    fig, ax = plt.subplots(figsize=(11.5, 5.0), dpi=300)
    piv.plot(kind="bar", stacked=True, ax=ax, color=["#0F766E", "#0284C7", "#D97706"], width=0.8)
    ax.set_title(f"Temporal Growth & Chemical Novelty of Extracted Structures (1983–2026, n = {len(valid):,})", fontweight="bold", pad=12, fontsize=12)
    ax.set_xlabel("Dissertation Year (1983–2026)", fontsize=10.5)
    ax.set_ylabel("Unique Standardized Structures (InChIKey)", fontsize=10.5)
    ax.legend([f"Dark Chemical Space (n = {nov_n:,} | {nov_n/len(valid)*100:.1f}%)", f"PubChem Only (n = {pub_n:,} | {pub_n/len(valid)*100:.1f}%)", f"ChEMBL & PubChem (n = {chm_n:,} | {chm_n/len(valid)*100:.1f}%)"], frameon=False, loc="upper left", fontsize=9.5)
    plt.xticks(rotation=45, ha="right", fontsize=8.5)
    plt.tight_layout()
    plt.savefig(FIG_DIR / "Figure_4_Temporal_Novelty_Growth.png", dpi=300)
    plt.close()

    fig, axes = plt.subplots(1, 4, figsize=(16.5, 4.3), dpi=300)
    nov_mask = valid["Novelty_Status"].astype(str).str.contains("Novel", na=False)
    for ax, tag, col, title, rng in [(axes[0], "A", "QED", f"Drug-Likeness (Mean QED = {mean_qed:.3f})", (0, 1)), (axes[1], "B", "MW", "Molecular Weight (Da)", (50, 900)), (axes[2], "C", "cLogP", "Lipophilicity (cLogP)", (-3, 9))]:
        s_nov = pd.to_numeric(valid.loc[nov_mask, col], errors="coerce").dropna()
        s_kno = pd.to_numeric(valid.loc[~nov_mask, col], errors="coerce").dropna()
        s_nov = s_nov[(s_nov >= rng[0]) & (s_nov <= rng[1])]
        s_kno = s_kno[(s_kno >= rng[0]) & (s_kno <= rng[1])]
        ax.hist(s_nov, bins=32, alpha=0.72, density=True, color="#0F766E", label=f"Dark Space (n={len(s_nov):,})")
        ax.hist(s_kno, bins=32, alpha=0.55, density=True, color="#D97706", label=f"Known DBs (n={len(s_kno):,})")
        if col == "QED":
            ax.axvline(0.5, color="#1E293B", linestyle="--", lw=1.2)
        ax.set_title(f"{tag}. {title}", fontweight="bold", fontsize=10)
        ax.set_ylabel("Probability Density" if tag == "A" else "")
        ax.legend(frameon=False, fontsize=8)

    ax_d = axes[3]
    clean_cnt = int(pains_clean)
    alert_cnt = len(valid) - clean_cnt
    bars_d = ax_d.bar(["PAINS-Clean", "PAINS-Flagged"], [clean_cnt, alert_cnt], color=["#0F766E", "#DC2626"], width=0.55)
    ax_d.set_title("D. PAINS Filter Compliance", fontweight="bold", fontsize=10)
    ax_d.set_ylabel("Unique Structures")
    ax_d.set_ylim(0, max(clean_cnt, alert_cnt) * 1.18)
    for b in bars_d:
        h = b.get_height()
        ax_d.text(b.get_x() + b.get_width()/2, h + max(clean_cnt, alert_cnt)*0.025, f"{h:,}\n({h/len(valid)*100:.1f}%)", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    plt.tight_layout()
    plt.savefig(FIG_DIR / "Figure_5_Physicochemical_QED_PAINS.png", dpi=300)
    plt.close()

    top15 = df_scaf_summary.head(15).iloc[::-1]
    fig, ax = plt.subplots(figsize=(11.2, 5.6), dpi=300)
    bars = ax.barh(top15["Scaffold_Label"], top15["Molecule_Count"], color="#1E40AF", height=0.72)
    ax.set_title(f"Top 15 Bemis–Murcko Ring Scaffolds (out of {n_scaffolds:,} Unique Scaffolds)", fontweight="bold", pad=12, fontsize=11.5)
    ax.set_xlabel("Number of Unique Standardized Molecules", fontsize=10.5)
    for bar, cnt, pct in zip(bars, top15["Molecule_Count"], top15["Share_Pct"]):
        ax.text(bar.get_width() + max(top15["Molecule_Count"])*0.012, bar.get_y() + bar.get_height()/2, f"{cnt:,} ({pct:.1f}%)", va="center", fontsize=8.8)
    ax.set_xlim(0, max(top15["Molecule_Count"]) * 1.18)
    plt.tight_layout()
    plt.savefig(FIG_DIR / "Figure_6_Top_Murcko_Scaffolds.png", dpi=300)
    plt.close()
    print("[+] Figures 4-6 OK")
