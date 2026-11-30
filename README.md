# TrChemAtlas: Unlocking Four Decades of Synthetic Organic and Medicinal Chemistry from Turkish Dissertations

[![Interactive 2D/3D Portal](https://shields.io)](https://github.io)
[![Lab Homepage](https://shields.io)](https://github.io)
[![License: MIT & CC-BY 4.0](https://shields.io)](LICENSE)

**TrChemAtlas** is an open-science cheminformatics curation and multimodal structure-extraction framework developed by the **Organoid and Drug Discovery Laboratory (ODD Lab | Kocabas Laboratory)** at the Department of Molecular Biology and Genetics, Bogazici University. It recovers unindexed chemical structures (*dark chemical space*), reaction yields, and biological activity endpoints from **7,944 Turkish synthetic organic and medicinal chemistry dissertations (1985-2026)** archived in YÖKTEZ.

---

## Key Highlights
- **42-Year Curated Metadata Atlas:** 7,944 synthetic dissertations (1985-2026) mapped across 119 Turkish universities, chemical scaffolds, and therapeutic target classes (`supplementary/Supplementary_Table_S1_Curated_7944_Theses.xlsx`).
- **Dark Chemical Space Discovery:** Across the 2024-2026 validation cohorts (*n* = 186 theses), **6,104 unique Lipinski-compliant drug-like molecules** were extracted, of which **3,723 (61.0%)** are completely absent from both **PubChem** and **ChEMBL**, and **5,023 (82.3%)** lack ChEMBL bioactivity records.
- **Interactive 2D/3D Web Portal:** Browse 2D structures, filter by novelty class or thesis cohort, inspect interactive 3D conformers (`3Dmol.js`), and download bulk `.xlsx` / `.sdf` files directly at **[https://github.io](https://github.io)**.

---

## Repository Structure
```text
TrChemAtlas/
├── docs/                           # GitHub Pages 2D/3D interactive web portal
│   ├── index.html                  # Standalone frontend (TailwindCSS + 3Dmol.js)
│   └── data/                       # Portal datasets (JSON, 3D SDF, Excel)
├── src/                            # Reproducible 9-stage Python pipeline
│   ├── 01_curate_thesis_catalog.py
│   ├── 02_build_scaffold_target_matrix.py
│   ├── 03_download_thesis_pdfs.py
│   ├── 04_extract_bioactivity_yields.py
│   ├── 05_extract_2d_3d_smiles.py
│   ├── 06_generate_figures_and_schematic.py
│   ├── 07_translate_supplementary_to_english.py
│   ├── 08_check_novelty_pubchem_chembl.py
│   └── 09_build_github_portal.py
├── supplementary/                  # Publication supplementary tables & protocols
├── environment.yml                 # Conda environment specification
├── requirements.txt                # Pip dependency list
└── LICENSE                         # MIT (Code) & CC-BY 4.0 (Datasets)
```

---

## Installation & Setup

### 1. Clone the Repository
```bash
git clone https://github.com
cd TrChemAtlas
```

### 2. Create the Conda Environments (Two-Environment Architecture)
TrChemAtlas uses two isolated Conda environments to prevent TensorFlow/CUDA dependency conflicts with RDKit/OPSIN:

1. **Core Cheminformatics & IUPAC/OPSIN Environment (`chem_core`):**
   ```bash
   conda env create -f environment.yml
   conda activate chem_core
   ```
2. **Optical Chemical Structure Recognition (OCSR) Environment (`decimer_biochem` — DECIMER 2.7 + Segmentation):**
   ```bash
   conda env create -f environment_decimer.yml
   conda activate decimer_biochem
   ```
   *(Optional GPU acceleration: create an `ocsr_gpu` environment with CUDA/cuDNN drivers compatible with TensorFlow 2.15+ before running `05_extract_2d_3d_smiles.py` on high-resolution dissertation figures.)*

### 3. Verify Installation
```bash
python -c "import rdkit, pandas, fitz, pubchempy; print('TrChemAtlas environment ready! RDKit:', rdkit.__version__)"
```

---

## Usage & Reproducing the Pipeline

### A. Run the Interactive 2D/3D Web Portal Locally
No backend server or database setup is required. Launch a static HTTP server from the repository root:
```bash
python3 -m http.server 8080 --directory docs
```
Open **`http://localhost:8080`** in your browser to search molecules, filter dark chemical space compounds, and render 3D structures.

### B. Execute the Extraction & Novelty Pipeline
Place dissertation PDF files inside `tezler/<YEAR>/` (named `<THESIS_ID>.pdf`) and run the modular pipeline:
```bash
# 1. Curate YÖKTEZ metadata & scaffold-target matrices
python src/01_curate_thesis_catalog.py
python src/02_build_scaffold_target_matrix.py

# 2. Extract IUPAC/SMILES chemical structures & bioactivity/yield endpoints
python src/05_extract_2d_3d_smiles.py --year 2025
python src/04_extract_bioactivity_yields.py

# 3. Validate chemical novelty against PubChem PUG-REST & ChEMBL APIs
python src/08_check_novelty_pubchem_chembl.py

# 4. Rebuild the 2D SVG / 3D SDF web portal bundle
python src/09_build_github_portal.py
```

---

## Citation & Contact
**Organoid and Drug Discovery Laboratory (ODD Lab | Kocabas Laboratory)**  
Department of Molecular Biology and Genetics, Bogazici University, Istanbul, Turkiye  
Website: [https://github.io](https://github.io)

If you use TrChemAtlas code, supplementary tables, or extracted chemical structures in your research, please cite our manuscript and repository.
