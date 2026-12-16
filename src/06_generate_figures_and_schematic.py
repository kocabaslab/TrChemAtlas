from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import seaborn as sns

BASE = Path.home() / "TrChemAtlas"
DATA = BASE / "data"
FIG = BASE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial"],
    "axes.spines.top": False,
    "axes.spines.right": False,
})

fig, ax = plt.subplots(figsize=(14.5, 8.0), dpi=300)
ax.set_xlim(0, 14.5); ax.set_ylim(0, 8.0); ax.axis("off")

def box(x, y, w, h, title, body, fc="#EBF5FB", ec="#1B4F72"):
    ax.add_patch(patches.FancyBboxPatch(
        (x, y), w, h, boxstyle="round,pad=0.12,rounding_size=0.18",
        facecolor=fc, edgecolor=ec, linewidth=1.8
    ))
    ax.text(x + w/2, y + h - 0.28, title, ha="center", va="top", fontsize=9.6, fontweight="bold", color=ec)
    ax.text(x + w/2, y + h/2 - 0.16, body, ha="center", va="center", fontsize=8.2, color="#1C2833", linespacing=1.32)

ax.text(7.25, 7.68, "TrChemAtlas: Multimodal Cheminformatics Extraction & 2D/3D Portal Architecture (1983–2026)",
        ha="center", va="center", fontsize=13.2, fontweight="bold", color="#0F2942")

box(0.35, 5.45, 3.4, 1.65, "1. National Archive Harvest",
    "YÖKTEZ National Thesis Center\n44-Year Span (1983–2026)\n32,072 Candidate Records", "#EBF5FB", "#1F618D")
box(4.45, 5.45, 4.1, 1.65, "2. Two-Stage Domain Curation",
    "CHEM_RE + BAN_RE Lexical Filtering\n7,945 Curated Synthetic Theses\n(Cat I: Bioactive | Cat II: Novel Synthesis)", "#E8F8F5", "#0E6251")
box(9.25, 5.45, 4.9, 1.65, "3. Scaffold × Target Matrix",
    "14 Privileged Scaffolds × 11 Targets\n84.03% Unscreened Synthetic Reservoir\nMedicinal Chemistry White-Space Map", "#FEF9E7", "#9A7D0A")

box(0.35, 2.85, 3.1, 1.9, "4A. LLM + IUPAC (chem_core)",
    "PyMuPDF + ChemDataExtractor\nOllama (qwen2.5:3b, T=0.0)\nTR/EN IUPAC → py2opsin SMILES", "#F4ECF7", "#6C3483")
box(3.85, 2.85, 3.2, 1.9, "4B. Visual OCSR (decimer)",
    "DECIMER Segmentation\nDECIMER 2.7 (GTX 1050 Ti GPU)\nRaster Structure → SMILES", "#FDEDEC", "#922B21")
box(7.45, 2.85, 3.3, 1.9, "4C. R-Group Tables (ocsr_gpu)",
    "pdfplumber 300 DPI Cell Crops\nMolScribe + RDKit molzip\nCached PubChem Fallback", "#FEF5E7", "#AF601A")
box(11.15, 2.85, 3.0, 1.9, "5. RDKit & Novelty Engine",
    "InChIKey Deduplication\nPubChem & ChEMBL Validation\nETKDGv3 3D + QED/PAINS", "#EAFAF1", "#1E8449")

box(1.85, 0.45, 10.8, 1.65, "6. Open-Access Portal & Repository: kocabaslab.github.io/TrChemAtlas | https://github.com",
    "Interactive 2D SVG & 3Dmol.js Structure Explorer • Dark Chemical Space Filter • Chunked 3D SDF & Master XLSX Downloads",
    "#D6EAF8", "#154360")

akw = dict(arrowstyle="->,head_width=0.32,head_length=0.32", lw=1.9, color="#2C3E50")
ax.annotate("", xy=(4.32, 6.28), xytext=(3.88, 6.28), arrowprops=akw)
ax.annotate("", xy=(9.12, 6.28), xytext=(8.68, 6.28), arrowprops=akw)
ax.annotate("", xy=(1.90, 4.88), xytext=(5.50, 5.32), arrowprops=akw)
ax.annotate("", xy=(5.45, 4.88), xytext=(6.50, 5.32), arrowprops=akw)
ax.annotate("", xy=(9.10, 4.88), xytext=(7.50, 5.32), arrowprops=akw)
ax.annotate("", xy=(12.65, 4.88), xytext=(11.70, 5.32), arrowprops=akw)
ax.annotate("", xy=(11.02, 3.80), xytext=(10.88, 3.80), arrowprops=akw)
ax.annotate("", xy=(7.25, 2.22), xytext=(12.65, 2.72), arrowprops=akw)

plt.tight_layout()
plt.savefig(FIG / "Figure_1_TrChemAtlas_Architecture_Schematic.png", dpi=300)
plt.close()

xlsx_candidates = sorted(DATA.glob("TrChemAtlas_Curated_*_Theses.xlsx"))
df = pd.read_excel(xlsx_candidates[-1])
df["Year"] = pd.to_numeric(df["Year"], errors="coerce")
yr_cat = df[df["Year"].between(1983, 2026)].groupby(["Year", "Research_Category"]).size().unstack(fill_value=0)
yr_cat = yr_cat.reindex(range(1983, 2027), fill_value=0)
cat_cols = list(yr_cat.columns)
c1_n = int(yr_cat[cat_cols[0]].sum()) if len(cat_cols) > 0 else 0
c2_n = int(yr_cat[cat_cols[1]].sum()) if len(cat_cols) > 1 else 0

fig, ax = plt.subplots(figsize=(11.5, 5.0), dpi=300)
yr_cat.plot(kind="bar", stacked=True, ax=ax, color=["#1B4F72", "#5DADE2"], width=0.8)
ax.set_title(f"Temporal Growth of Curated Synthetic Chemistry Dissertations in Türkiye (1983–2026, n = {len(df):,})",
             fontsize=12, fontweight="bold", pad=12)
ax.set_xlabel("Dissertation Year (1983–2026)", fontsize=10.5)
ax.set_ylabel("Number of Curated Theses", fontsize=10.5)
ax.legend([
    f"Cat I: Drug Candidate / Bioactivity (n = {c1_n:,})",
    f"Cat II: Novel Organic / Heterocyclic Synthesis (n = {c2_n:,})"
], frameon=False, loc="upper left", fontsize=9.5)
plt.xticks(rotation=45, ha="right", fontsize=8.5)
plt.tight_layout()
plt.savefig(FIG / "Figure_2_Temporal_Distribution_1983_2026.png", dpi=300)
plt.close()

mat = pd.read_excel(DATA / "TrChemAtlas_Scaffold_Target_Matrix.xlsx", sheet_name="Scaffold_x_Target_Matrix")
mat_plot = mat.set_index("Chemical_Scaffold").drop(columns=["Total"])
fig, ax = plt.subplots(figsize=(13.2, 7.6), dpi=300)
sns.heatmap(mat_plot, annot=True, fmt="d", cmap="YlGnBu", linewidths=0.6, linecolor="#E5E8E8",
            cbar_kws={"label": "Dissertation Co-Occurrence Count (n)"}, ax=ax)
ax.set_title("TrChemAtlas Scaffold × Biological Target Cross-Matrix (14 Scaffolds × 11 Targets)",
             fontsize=12.2, fontweight="bold", pad=12)
ax.set_xlabel("Biological Target / Pharmacological Activity Endpoint", fontsize=10.5)
ax.set_ylabel("Chemical Scaffold / Structural Class", fontsize=10.5)
plt.xticks(rotation=30, ha="right", fontsize=9); plt.yticks(fontsize=9)
plt.tight_layout()
plt.savefig(FIG / "Figure_3_Scaffold_Target_Heatmap.png", dpi=300)
plt.close()
print("[+] Figures 1-3 OK")
