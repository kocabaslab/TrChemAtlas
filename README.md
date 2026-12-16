# TrChemAtlas: Turkish Dissertation Chemistry Atlas

An open cheminformatics resource from the **Organoid and Drug Discovery Laboratory (ODD Lab | Kocabaş Laboratory)**, Boğaziçi University, curating structures, reaction yields, and bioactivity data from **7,945 Turkish dissertations (1983–2026)** in YÖKTEZ.

## Direct Data & 3D Conformer Downloads (`ETKDGv3`, 10k/file)
* **Master Database (`.xlsx`):** [TrChemAtlas_Extracted_Database.xlsx](docs/data/TrChemAtlas_Extracted_Database.xlsx)
* **3D SDF Part 1 (`1–10,000`):** [TrChemAtlas_3D_Conformers_part1.sdf](docs/data/TrChemAtlas_3D_Conformers_part1.sdf)
* **3D SDF Part 2 (`10,001–20,000`):** [TrChemAtlas_3D_Conformers_part2.sdf](docs/data/TrChemAtlas_3D_Conformers_part2.sdf)
* **3D SDF Part 3 (`20,001–30,000`):** [TrChemAtlas_3D_Conformers_part3.sdf](docs/data/TrChemAtlas_3D_Conformers_part3.sdf)
* **3D SDF Part 4 (`30,001–40,000`):** [TrChemAtlas_3D_Conformers_part4.sdf](docs/data/TrChemAtlas_3D_Conformers_part4.sdf)
* **3D SDF Part 5 (`40,001–46,335`):** [TrChemAtlas_3D_Conformers_part5.sdf](docs/data/TrChemAtlas_3D_Conformers_part5.sdf)

## Current Release Highlights (1983–2010 Curated Cohort)
* **47,358 Unique Standardized Structures** deduplicated by `InChIKey` across Visual OCSR (`DECIMER 2.7`: **46,023**), Systematic IUPAC (`Ollama + OPSIN`: **1,169**), and Combinatorial Markush R-Group Enumeration (`RDKit molzip` + `MolScribe`: **166**). *(1983 baseline year contained 0 qualifying dissertations).*
* **30,922 Dark Chemical Space Compounds (65.3%):** Absent from both **PubChem** and **ChEMBL**, alongside **12,218** PubChem-only and **4,218** ChEMBL-indexed molecules.
* **21,614 Unique Bemis–Murcko Scaffolds** (`Supplementary_Table_S3_Scaffold_QED_PAINS.xlsx`) with mean **QED 0.526** (`59.1%` with `QED >= 0.50`) and **90.8% PAINS-clean** profile.
* **46,335 True 3D Conformers (`ETKDGv3` + `MMFF94`/`UFF`):** Exported in 10,000-molecule chunks (`docs/data/TrChemAtlas_3D_Conformers_part*.sdf`) for molecular docking and 3Dmol.js visualization.

## Extraction Architecture & Dataset Schema
1. **IUPAC Mining (`Ollama` `qwen2.5:3b` + `py2opsin`/`OPSIN`):** Extracts systematic compound names and converts them to canonical SMILES (`src/iupac_ai_worker.py`, `src/05_extract_2d_3d_smiles.py`).
2. **Visual OCSR (`DECIMER 2.7` + `decimer-segmentation`):** Segments structure diagrams and predicts SMILES in `decimer_biochem`.
3. **Hybrid R-Group Enumeration (`Track_2_RGroup_RDKit_molzip`, 1983–2026 Cohort):** Crops substituent tables, runs `MolScribe` in `ocsr_gpu` (`src/step3_molscribe_worker.py`), and assembles combinatorial analogs with RDKit `molzip` (`src/step3_runner.py`, `src/parse_sayfa1_rgroup.py`, `src/run_step3_archive_1984_2009.py`).
4. **Standardization & Novelty (`RDKit` + `PubChem` + `ChEMBL`):** Deduplicates via `InChIKey`, computes `MW`, `cLogP`, `TPSA`, `HBD`, `HBA`, `QED`, `PAINS`, embeds 3D coordinates, and classifies novelty (`src/08_check_novelty_pubchem_chembl.py`, `src/11_scaffold_qed_pains_figures.py`).

## Environments & Quickstart
* `chem_core`: Core cheminformatics, `RDKit`, `py2opsin`, `PyMuPDF`, and Playwright (`environment.yml`).
* `decimer_biochem`: Isolated `DECIMER 2.7` visual OCSR environment (`environment_decimer.yml`).
* `ocsr_gpu`: Isolated `MolScribe` substituent table OCSR environment (`pip install molscribe torch torchvision`).
* **Local Portal:** Run `python3 -m http.server 8080 --directory docs` and open `localhost:8080`.
* **Pipeline:** Run `src/01_curate_thesis_catalog.py` through `src/11_scaffold_qed_pains_figures.py`, or launch `src/run_yearly_queue.py` and `src/auto_github_sync.py` for automated multi-year processing.

## Citation & Contact
**Organoid and Drug Discovery Laboratory (ODD Lab | Kocabaş Laboratory)**  
Department of Molecular Biology and Genetics, Boğaziçi University, İstanbul, Türkiye  
Repository: `kocabaslab/TrChemAtlas` | Lab Portal: `kocabaslab.github.io`
