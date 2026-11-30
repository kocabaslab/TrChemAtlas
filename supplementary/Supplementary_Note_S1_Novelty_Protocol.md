# Supplementary Note S1: External Database Novelty Validation Protocol (PubChem & ChEMBL)

## 1. Overview & Positive Control Verification
To quantify the fraction of thesis-derived structures absent from public chemical and bioactivity repositories (*dark chemical space*), all deduplicated canonical structures extracted from the 2026 pilot thesis cohort ($n = 7$ dissertations; $252$ unique drug-like molecules) were queried using their 27-character standard **InChIKeys** against:
1. **PubChem PUG-REST API** (`https://nih.gov`)
2. **ChEMBL REST API** (`https://ebi.ac.uk...`)

Before batch querying, API connectivity and exact matching were verified using **Aspirin** (`InChIKey: BSYNRYMUTXBXSQ-UHFFFAOYSA-N`) as a positive control, returning `PubChem CID: 2244` and `ChEMBL ID: CHEMBL25` (`Max Phase: 4.0`).

## 2. Reproducible Command-Line Execution
```bash
~/miniforge3/envs/chem_core/bin/python ~/TrChemAtlas/src/08_check_novelty_pubchem_chembl.py \
  --input ~/TrChemAtlas/ciktilar_2026/YOKTEZ_ANA_VERITABANI.xlsx \
  --output ~/TrChemAtlas/supplementary/Supplementary_Table_S4_2026_Pilot_Molecules_Novelty.xlsx
```

## 3. Summary Results (2026 Pilot Cohort, $n = 252$ Unique Molecules)

| Novelty Classification | Molecule Count | Share (%) | Interpretation |
| :--- | :---: | :---: | :--- |
| **Novel (Dark Chemical Space)** | **115** | **45.6%** | Absent from both PubChem and ChEMBL (newly uncovered structures) |
| **Known in PubChem Only** | **74** | **29.4%** | Chemical graph indexed in PubChem, but zero ChEMBL bioactivity records |
| **Known in ChEMBL & PubChem** | **63** | **25.0%** | Indexed with existing bioactivity/reference records |
| **Total Unique Drug-Like Molecules** | **252** | **100.0%** | **75.0% ($189/252$) lack ChEMBL bioactivity annotations** |

## 4. Source Code (`Supplementary_Script_S1_PubChem_ChEMBL_Validation.py`)
The full standalone Python script is provided in `supplementary/Supplementary_Script_S1_PubChem_ChEMBL_Validation.py` and `src/08_check_novelty_pubchem_chembl.py`.
