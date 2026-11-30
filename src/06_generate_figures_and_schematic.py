from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import seaborn as sns

BASE = Path.home() / "TrChemAtlas"
DATA = BASE / "data"
FIG = BASE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

# FIGURE 1: TrChemAtlas ARCHITECTURE SCHEMATIC
fig, ax = plt.subplots(figsize=(14, 7.5), dpi=300)
ax.set_xlim(0, 14); ax.set_ylim(0, 7.5); ax.axis("off")

def box(x, y, w, h, title, body, fc="#E8F1FA", ec="#1B4F72"):
    ax.add_patch(patches.FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.12,rounding_size=0.18",
                                        facecolor=fc, edgecolor=ec, linewidth=1.8))
    ax.text(x + w/2, y + h - 0.32, title, ha="center", va="top", fontsize=9.8, fontweight="bold", color=ec)
    ax.text(x + w/2, y + h/2 - 0.16, body, ha="center", va="center", fontsize=8.4, color="#1C2833")

ax.text(7, 7.18, "TrChemAtlas: End-to-End Multimodal Cheminformatics & 2D/3D Portal Architecture",
        ha="center", va="center", fontsize=13, fontweight="bold", color="#154360")

box(0.4, 5.1, 3.2, 1.5, "1. National Archive Harvest",
    "YÖK National Thesis Center (1985–2026)\n32,072 Raw Candidate Records", "#EBF5FB", "#1F618D")
box(4.4, 5.1, 3.5, 1.5, "2. Two-Stage Domain Curation",
    "CHEM_RE + BAN_RE Lexical Filter\n7,944 Curated Synthetic Theses\n(Cat I: 1,269 | Cat II: 6,675)", "#E8F8F5", "#117864")
box(8.7, 5.1, 4.9, 1.5, "3. Scaffold × Target Knowledge Matrix",
    "14 Privileged Scaffolds × 11 Biological Targets\n84.03% Unscreened Synthetic Reservoir\nDrug Discovery White-Space Mapping", "#FEF9E7", "#9A7D0A")

box(0.4, 2.7, 3.8, 1.7, "4A. Text & IUPAC Track (chem_core)",
    "PyMuPDF + ChemDataExtractor2\nOllama (Qwen2.5-3B) TR→EN IUPAC\nPyOPSIN Deterministic SMILES", "#F4ECF7", "#6C3483")
box(4.8, 2.7, 4.0, 1.7, "4B. GPU OCSR Track (ocsr_gpu)",
    "2D Reaction Scheme Cropping\nMolScribe (GTX 1050 Ti GPU)\nDECIMER Cross-Validation", "#FDEDEC", "#922B21")
box(9.4, 2.7, 4.2, 1.7, "5. RDKit 2D/3D & ADME Engine",
    "Canonical SMILES & InChIKey\nETKDGv3 + MMFF94 3D Conformers\nMW, cLogP, TPSA, Ro5 & IC50/Ki", "#EAFAF1", "#1E8449")

box(2.2, 0.4, 9.6, 1.5, "6. Open-Access Portal & Repository: drugai.atlas.edu.tr | ://github.com",
    "Interactive 2D SVG & 3D SDF Molecule Explorer • Substructure & White-Space Search • Ready-to-Dock Virtual Screening Library",
    "#D6EAF8", "#154360")

akw = dict(arrowstyle="->,head_width=0.35,head_length=0.35", lw=2, color="#2C3E50")
ax.annotate("", xy=(4.3, 5.85), xytext=(3.7, 5.85), arrowprops=akw)
ax.annotate("", xy=(8.6, 5.85), xytext=(8.0, 5.85), arrowprops=akw)
ax.annotate("", xy=(2.3, 4.5), xytext=(5.5, 5.0), arrowprops=akw)
ax.annotate("", xy=(6.8, 4.5), xytext=(6.2, 5.0), arrowprops=akw)
ax.annotate("", xy=(9.3, 3.55), xytext=(8.9, 3.55), arrowprops=akw)
ax.annotate("", xy=(9.3, 3.25), xytext=(4.3, 3.25), arrowprops=akw)
ax.annotate("", xy=(7.0, 2.0), xytext=(11.2, 2.6), arrowprops=akw)

plt.tight_layout()
plt.savefig(FIG / "Figure_1_TrChemAtlas_Architecture_Schematic.png", dpi=300)
plt.close()

# FIGURE 2: TEMPORAL GROWTH (1985-2026)
df = pd.read_excel(DATA / "TrChemAtlas_Curated_7944_Theses.xlsx")
yr_cat = df[df["Year"].between(1985, 2026)].groupby(["Year", "Research_Category"]).size().unstack(fill_value=0)
fig, ax = plt.subplots(figsize=(11, 5), dpi=300)
yr_cat.plot(kind="bar", stacked=True, ax=ax, color=["#1F618D", "#5DADE2"], width=0.8)
ax.set_title("Temporal Distribution of Curated Synthetic Chemistry Theses in Türkiye (1985–2026, n = 7,944)", fontsize=12, fontweight="bold")
ax.set_xlabel("Graduation Year", fontsize=10); ax.set_ylabel("Number of Curated Theses", fontsize=10)
ax.legend(["Cat I: Drug Candidate / Bioactivity (n=1,269)", "Cat II: Novel Organic / Heterocyclic Synthesis (n=6,675)"], frameon=True)
plt.xticks(rotation=45, ha="right", fontsize=8)
plt.tight_layout()
plt.savefig(FIG / "Figure_2_Temporal_Distribution_1985_2026.png", dpi=300)
plt.close()

# FIGURE 3: 14x11 SCAFFOLD x TARGET HEATMAP
mat = pd.read_excel(DATA / "TrChemAtlas_Scaffold_Target_Matrix.xlsx", sheet_name="Scaffold_x_Target_Matrix")
mat_plot = mat.set_index("Chemical_Scaffold").drop(columns=["Total"])
fig, ax = plt.subplots(figsize=(13, 7.5), dpi=300)
sns.heatmap(mat_plot, annot=True, fmt="d", cmap="YlGnBu", linewidths=0.6, linecolor="#E5E8E8",
            cbar_kws={"label": "Thesis Co-Occurrence Count (n)"}, ax=ax)
ax.set_title("TrChemAtlas Scaffold × Biological Target Cross-Matrix (14 Scaffolds × 11 Targets)", fontsize=12, fontweight="bold", pad=12)
ax.set_xlabel("Biological Target / Pharmacological Activity Endpoint", fontsize=10)
ax.set_ylabel("Chemical Scaffold / Structural Class", fontsize=10)
plt.xticks(rotation=30, ha="right", fontsize=9); plt.yticks(fontsize=9)
plt.tight_layout()
plt.savefig(FIG / "Figure_3_Scaffold_Target_Heatmap.png", dpi=300)
plt.close()
print("[+] All 3 publication figures generated in:", FIG)
