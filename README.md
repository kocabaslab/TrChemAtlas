# TrChemAtlas: Unlocking Four Decades of Synthetic Organic and Medicinal Chemistry from Turkish Dissertations

[![Interactive 2D/3D Portal](https://img.shields.io/static/v1?label=Portal&message=2D%2F3D&color=blue)](https://kocabaslab.github.io/TrChemAtlas/)
[![Lab Homepage](https://img.shields.io/static/v1?label=Lab&message=ODD+Lab&color=green)](https://kocabaslab.github.io)
[![License: MIT & CC-BY 4.0](https://img.shields.io/static/v1?label=License&message=MIT+%26+CC-BY+4.0&color=lightgrey)](LICENSE)

**TrChemAtlas** is an open-science cheminformatics curation and multimodal structure-extraction framework developed by the **Organoid and Drug Discovery Laboratory (ODD Lab | Kocabas Laboratory)** at the Department of Molecular Biology and Genetics, Boğaziçi University. It recovers unindexed chemical structures (*dark chemical space*), reaction yields, and biological activity endpoints from **7,945 Turkish synthetic organic and medicinal chemistry dissertations (1983–2026)** archived in YÖKTEZ.

---


## Direct Data & 3D Conformer Downloads (`ETKDGv3`, 10k/file)

* **Master Database (`.xlsx`):** [TrChemAtlas_Extracted_Database.xlsx](docs/data/TrChemAtlas_Extracted_Database.xlsx)
* **3D SDF Part 1 (`1–10,000`):** [TrChemAtlas_3D_Conformers_part1.sdf](docs/data/TrChemAtlas_3D_Conformers_part1.sdf)
* **3D SDF Part 2 (`10,001–20,000`):** [TrChemAtlas_3D_Conformers_part2.sdf](docs/data/TrChemAtlas_3D_Conformers_part2.sdf)
* **3D SDF Part 3 (`20,001–30,000`):** [TrChemAtlas_3D_Conformers_part3.sdf](docs/data/TrChemAtlas_3D_Conformers_part3.sdf)
* **3D SDF Part 4 (`30,001–40,000`):** [TrChemAtlas_3D_Conformers_part4.sdf](docs/data/TrChemAtlas_3D_Conformers_part4.sdf)
* **3D SDF Part 5 (`40,001–46,335`):** [TrChemAtlas_3D_Conformers_part5.sdf](docs/data/TrChemAtlas_3D_Conformers_part5.sdf)

## Current Release Highlights (1983–2010 Curated Cohort)
* **47,358 Unique Standardized Chemical Structures** deduplicated by `InChIKey` across three multimodal channels: Visual OCSR (`DECIMER 2.7`: **46,023**), Systematic IUPAC (`Ollama + OPSIN`: **1,169**), and Combinatorial Markush R-Group Enumeration (`RDKit molzip` + `MolScribe`: **166** unique scaffolds/analogs). *(Note: The 1983 archival baseline year contained 0 qualifying synthetic organic/medicinal chemistry dissertations).*
* **30,922 Dark Chemical Space Compounds (65.3%):** Absent from both **PubChem** and **ChEMBL**, alongside **12,218** PubChem-only and **4,218** ChEMBL-indexed molecules.
* **21,614 Unique Bemis–Murcko Scaffolds** (`Supplementary_Table_S3_Scaffold_QED_PAINS.xlsx`) with a mean **QED score of 0.526** (`59.1%` with `QED >= 0.50`) and **90.8% PAINS-clean** drug-likeness profile.
* **46,335 True 3D Conformers (`ETKDGv3` + `MMFF94`/`UFF`):** Exported in chunked 10,000-molecule files (`docs/data/TrChemAtlas_3D_Conformers_part*.sdf`) with verified 3D atomic coordinates (`RDKit 3D`) for direct molecular docking and 3Dmol.js visualization.

---

## Supplementary Publication Tables (`supplementary/`)

- **Table S1 (`Supplementary_Table_S1_Curated_7945_Theses.xlsx`):** Master metadata for 7,945 curated Turkish chemistry dissertations (1983–2026).
- **Table S2 (`Supplementary_Table_S2_Statistical_Summary.xlsx`):** Longitudinal, institutional, and novelty breakdown across extraction channels.
- **Table S3 (`Supplementary_Table_S3_Scaffold_QED_PAINS.xlsx`):** 21,614 unique Bemis–Murcko scaffolds, QED drug-likeness scores, Ro5 properties, and PAINS alerts.
- **Table S4 (`Supplementary_Table_S4_Scaffold_Target_Matrix.xlsx`):** Three-sheet matrix covering 14 scaffolds × 11 pharmacological targets with SMARTS-verified unique molecule counts, decade trends, and top 250 RDKit Murcko cores.
- **Table S5 (`Supplementary_Table_S5_Chemical_Characterization.xlsx`):** 16,226 experimental spectroscopic blocks and 781 SMILES-linked structures (`1H NMR`, `13C NMR`, `FTIR`, `HRMS/MS`, yields, melting points).
- **Table S6 (`Supplementary_Table_S6_Compound_Bioactivity_Links.xlsx`):** 346 quantitative bioactivity endpoints (`IC50`, `Ki`, `MIC`, `EC50`, `LC50`) separating thesis-synthesized compounds (236) from reference controls.

## Multimodal Extraction Architecture
TrChemAtlas combines five complementary extraction channels across text, chemical nomenclature, and raster dissertation figures:
1. **Local LLM Nomenclature Mining (`Ollama` + `qwen2.5:3b`):** Deterministic (`temperature: 0.0`) extraction of Turkish and English systematic IUPAC compound names from experimental synthesis sections (`src/iupac_ai_worker.py`).
2. **Rule-Based Chemical NLP & Name-to-Structure (`ChemDataExtractor` + `py2opsin` / `OPSIN`):** Parses chemical paragraphs and converts systematic IUPAC names into canonical SMILES (`src/05_extract_2d_3d_smiles.py`).
3. **Deep-Learning Optical Chemical Structure Recognition (`DECIMER 2.7` + `decimer-segmentation`):** Segments chemical structure diagrams from thesis figures and predicts SMILES strings directly from raster images (`decimer_biochem` environment).
4. **Hybrid R-Group Table Extraction (`Track_2_RGroup_RDKit_molzip`, 1983–2026 Cohort):** Detects substituent tables (`pdfplumber`), crops cells at 300 DPI, runs `MolScribe` in `ocsr_gpu` (`src/step3_molscribe_worker.py`), assembles products with RDKit `molzip` (`src/step3_runner.py`), and resolves cached name fallbacks via PubChem PUG-REST (`src/step3_pubchem.py`).
5. **Cheminformatics Standardization & Novelty Validation (`RDKit` + `PubChem PUG-REST` + `ChEMBL`):** Deduplicates via InChIKey, computes physicochemical descriptors (MW, cLogP, TPSA, HBD/HBA, Lipinski Ro5), generates 2D SVGs / 3D conformers, and classifies novelty (`src/08_check_novelty_pubchem_chembl.py`).

---

## Computational Infrastructure & Resource Allocation
The full 44-year corpus (1983-2026) pipeline was benchmarked and executed on a local workstation configured for hybrid CPU/GPU throughput:

| Subsystem | Hardware / Runtime Specification | Pipeline Role & Resource Allocation |
| :--- | :--- | :--- |
| **CPU** | **Intel Core i7-14700F** (20 Cores / **28 Threads**) | Parallel PDF parsing (`PyMuPDF`), `py2opsin` JVM workers, and `RDKit` standardization via `ProcessPoolExecutor` |
| **System RAM** | **62 GiB DDR5** | In-memory caching of high-DPI page renders, multi-year novelty deduplication, and JSON/SDF portal compilation |
| **GPU** | **NVIDIA GeForce GTX 1050 Ti (4 GB VRAM)** | CUDA-accelerated `DECIMER 2.7` OCSR inference and `Ollama` (`qwen2.5:3b`, 1.9 GB weights) token generation |
| **Local LLM Server** | **Ollama (`qwen2.5:3b`)** | Serves local REST inference (`localhost:11434`) with zero external cloud data transfer |

---

## Repository Structure
```text
TrChemAtlas/
├── docs/                           # GitHub Pages 2D/3D interactive web portal
│   ├── index.html                  # Standalone frontend (TailwindCSS + 3Dmol.js)
│   └── data/                       # Portal datasets (JSON, 3D SDF, Excel)
├── src/                            # Reproducible 11-stage Python & worker pipeline
│   ├── 01_curate_thesis_catalog.py
│   ├── 02_build_scaffold_target_matrix.py
│   ├── 03_download_thesis_pdfs.py
│   ├── 04_extract_chemical_characterization.py
│   ├── 05_extract_2d_3d_smiles.py
│   ├── 06_generate_figures_and_schematic.py
│   ├── 07_translate_supplementary_to_english.py
│   ├── 08_check_novelty_pubchem_chembl.py
│   ├── 09_build_github_portal.py
│   ├── 10_extract_bioactivity_endpoints.py
│   ├── 11_scaffold_qed_pains_figures.py
│   ├── step3_runner.py
│   ├── step3_molscribe_worker.py
│   ├── step3_pubchem.py
│   ├── iupac_ai_worker.py          # Ollama (qwen2.5:3b) + OPSIN parallel worker
│   ├── parse_sayfa1_rgroup.py      # Archived cohort R-Group parser
│   ├── run_step3_archive_1984_2009.py # 1983–2009 archived R-Group recovery runner
│   ├── fetch_1983_1984_catalog.py  # Early archival baseline catalog retriever
│   ├── run_yearly_queue.py         # Automated multi-year batch orchestrator
│   ├── run_batch_with_eta.py       # Progress & ETA monitor
│   ├── check_status.py             # Corpus-wide extraction & novelty auditor
│   └── auto_github_sync.py         # Incremental portal & 3D SDF sync daemon
├── supplementary/                  # Publication supplementary tables & protocols
├── environment.yml                 # Core Conda environment (chem_core)
├── environment_decimer.yml         # Isolated DECIMER OCSR environment (decimer_biochem)
├── requirements.txt                # Consolidated pip dependency list
└── LICENSE                         # MIT (Code) & CC-BY 4.0 (Datasets)
```

---

## Installation & Setup

### 1. Clone the Repository
```bash
git clone https://github.com/kocabaslab/TrChemAtlas.git
cd TrChemAtlas
```

### 2. Install Local LLM Server (`Ollama` + `qwen2.5:3b`)
```bash
curl -fsSL https://ollama.com/install.sh | sh
ollama pull qwen2.5:3b
```

### 3. Create the Isolated Conda Environments
TrChemAtlas uses isolated Conda environments to prevent TensorFlow/CUDA dependency conflicts with RDKit, Java/OPSIN, and Playwright:

1. **Core Cheminformatics, Scraper & IUPAC/OPSIN Environment (`chem_core`):**
   ```bash
   conda env create -f environment.yml
   conda activate chem_core
   playwright install chromium
   ```
2. **Optical Chemical Structure Recognition Environment (`decimer_biochem` — DECIMER 2.7 + Segmentation):**
   ```bash
   conda env create -f environment_decimer.yml
   conda activate decimer_biochem
   ```
3. **Substituent Table OCSR Environment (`ocsr_gpu` — MolScribe):**
   ```bash
   conda create -n ocsr_gpu python=3.10 -y
   conda activate ocsr_gpu
   pip install molscribe torch torchvision
   ```

### 4. Verify Installation
```bash
conda activate chem_core
python -c "import rdkit, pandas, fitz, py2opsin, chemdataextractor; print('chem_core ready! RDKit:', rdkit.__version__)"
ollama list | grep qwen2.5
```

---

## Usage & Reproducing the Pipeline

### A. Launch the Interactive 2D/3D Web Portal Locally
```bash
python3 -m http.server 8080 --directory docs
```
Open **`http://localhost:8080`** in your browser to search molecules, filter dark chemical space compounds, and render 3D structures.

### B. Execute the Extraction & Novelty Pipeline
Place dissertation PDF files inside `tezler/<YEAR>/` (named `<THESIS_ID>.pdf`) and run:
```bash
# 1. Curate YÖKTEZ metadata & scaffold-target matrices
python src/01_curate_thesis_catalog.py
python src/02_build_scaffold_target_matrix.py

# 2. Extract IUPAC (Ollama + OPSIN) & visual (DECIMER) SMILES + bioactivity/yields
python src/05_extract_2d_3d_smiles.py --year 2025
python src/04_extract_chemical_characterization.py
python src/10_extract_bioactivity_endpoints.py

# 3. Validate chemical novelty against PubChem PUG-REST & ChEMBL APIs
python src/08_check_novelty_pubchem_chembl.py

# 4. Compute Bemis-Murcko scaffolds, QED, PAINS & rebuild the 2D/3D web portal bundle
python src/11_scaffold_qed_pains_figures.py
python src/09_build_github_portal.py
```

---

## Hybrid R-Group Table Extraction (`Track_2_RGroup_RDKit_molzip`, 1983–2026 Corpus)

Across the 1983–2026 corpus, `step3_rgroup_molzip` in `src/05_extract_2d_3d_smiles.py` adds a hybrid R-group extraction channel exported under `Track_2_RGroup_RDKit_molzip`:

* **Table detection and cropping (`src/step3_runner.py`, `chem_core`):** Scans PDFs with `pdfplumber`, normalizes substituent headers (`R1`–`R9`, including `RJ`/`RI`/`R!` and `RZ`), skips non-structural functional tables, and saves cell crops at 300 DPI.
* **Substituent OCSR (`src/step3_molscribe_worker.py`, `ocsr_gpu`):** Runs `MolScribe` on cropped cells inside the isolated `ocsr_gpu` Conda environment.
* **Combinatorial assembly (`src/step3_runner.py`, `chem_core`):** Normalizes single-fragment dummy-atom map numbers, joins core and R-group fragments with RDKit `molzip`, sanitizes products, and deduplicates canonical SMILES.
* **Cached name fallback (`src/step3_pubchem.py`, `chem_core`):** Generates Turkish/English spelling variants for `name_fallback` entries, queries PubChem PUG-REST `/property/SMILES/TXT` with a 1.0 s delay, canonicalizes valid structures with RDKit, and caches lookups in `data/pubchem_name_cache.json`.

### Cohort Coverage

* **1983–2009 (`ciktilar_1983`–`ciktilar_2009`):** Processed with IUPAC (`1_IUPAC_OPSIN`), archival R-Group recovery (`src/run_step3_archive_1984_2009.py`, `src/parse_sayfa1_rgroup.py`), and DECIMER visual OCSR (`1983` contained 0 qualifying dissertations).
* **2010–2026:** Processed with IUPAC (`1_IUPAC_OPSIN`), full table-cropping Step 3 (`Track_2_RGroup_RDKit_molzip`), and DECIMER visual OCSR.

---

## Citation & Contact
**Organoid and Drug Discovery Laboratory (ODD Lab | Kocabas Laboratory)**  
Department of Molecular Biology and Genetics, Boğaziçi University, İstanbul, Türkiye  
Website: https://kocabaslab.github.io

```bibtex
@misc{trchematlas2026,
  title        = {TrChemAtlas: Unlocking Four Decades of Synthetic Organic and Medicinal Chemistry from Turkish Dissertations},
  author       = {Kocaba{\c{s}}, Fatih and {Organoid and Drug Discovery Laboratory (ODD Lab)}},
  year         = {2026},
  institution  = {Department of Molecular Biology and Genetics, Bo{\u{g}}azi{\c{c}}i University},
  howpublished = {\url{https://github.com/kocabaslab/TrChemAtlas}}
}
```

<!-- FIGURES_GALLERY_START -->
## 📊 Publication Figures & Visual Overview (1983–2026)

| Figure | Description |
| :--- | :--- |
| **Figure 1. Multimodal Extraction & Portal Architecture** | End-to-end 3-track extraction workflow (`Ollama + py2opsin`, `DECIMER 2.7`, `MolScribe + RDKit molzip`) across 7,945 curated synthetic chemistry theses (1983–2026). |
| **Figure 2. Temporal Growth of Curated Dissertations** | 44-year longitudinal distribution of Turkish synthetic chemistry theses (1983–2026) stratified by Bioactive Drug Candidates (Cat I) and Novel Synthesis (Cat II). |
| **Figure 3. Scaffold × Biological Target Cross-Matrix** | Co-occurrence heatmap across 14 privileged chemical scaffolds and 11 pharmacological targets highlighting the 84.03% unscreened white-space reservoir. |
| **Figure 4. Chemical Novelty & Dark Chemical Space Growth** | Annual growth of unique standardized structures (`InChIKey`) categorized into Dark Chemical Space, PubChem-Only, and ChEMBL-Annotated subsets. |
| **Figure 5. Physicochemical, QED & PAINS Drug-Likeness Profile** | Multi-panel distributions of Quantitative Estimate of Drug-likeness (QED), Molecular Weight (MW), lipophilicity (cLogP), and PAINS structural filter compliance. |
| **Figure 6. Top 15 Bemis–Murcko Ring Scaffolds** | Most prevalent heterocyclic and aromatic core frameworks across the TrChemAtlas chemical space. |

<p align="center">
  <img src="figures/Figure_1_TrChemAtlas_Architecture_Schematic.png" alt="Figure 1: TrChemAtlas Architecture" width="92%"><br>
  <em><b>Figure 1.</b> TrChemAtlas multimodal cheminformatics extraction and 2D/3D portal architecture (1983–2026).</em>
</p>

<p align="center">
  <img src="figures/Figure_2_Temporal_Distribution_1983_2026.png" alt="Figure 2: Temporal Growth 1983-2026" width="92%"><br>
  <em><b>Figure 2.</b> Temporal distribution of curated synthetic chemistry dissertations in Türkiye (1983–2026).</em>
</p>

<p align="center">
  <img src="figures/Figure_3_Scaffold_Target_Heatmap.png" alt="Figure 3: Scaffold Target Heatmap" width="92%"><br>
  <em><b>Figure 3.</b> Scaffold × biological target cross-matrix across 14 privileged scaffolds and 11 targets.</em>
</p>

<p align="center">
  <img src="figures/Figure_4_Temporal_Novelty_Growth.png" alt="Figure 4: Temporal Novelty Growth" width="92%"><br>
  <em><b>Figure 4.</b> Temporal growth and chemical novelty breakdown of unique extracted structures.</em>
</p>

<p align="center">
  <img src="figures/Figure_5_Physicochemical_QED_PAINS.png" alt="Figure 5: QED and PAINS Profile" width="96%"><br>
  <em><b>Figure 5.</b> Physicochemical distributions (QED, MW, cLogP) and PAINS filter compliance (Panels A–D).</em>
</p>

<p align="center">
  <img src="figures/Figure_6_Top_Murcko_Scaffolds.png" alt="Figure 6: Top 15 Murcko Scaffolds" width="92%"><br>
  <em><b>Figure 6.</b> Top 15 Bemis–Murcko ring scaffolds across Turkish chemistry dissertations.</em>
</p>
<!-- FIGURES_GALLERY_END -->
