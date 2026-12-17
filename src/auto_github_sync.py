from concurrent.futures import ProcessPoolExecutor
import hashlib, json, math, re, subprocess, sys, time
from pathlib import Path
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

BASE = Path.home() / "TrChemAtlas"
SUPP = BASE / "supplementary"
OUT = BASE / "docs/data"
STATE_FILE = BASE / "logs/last_github_sync_hash.txt"
OUT.mkdir(parents=True, exist_ok=True)
STATE_FILE.parent.mkdir(parents=True, exist_ok=True)

def _embed_3d_one(rec):
    try:
        smi = str(rec.get("Canonical_SMILES", rec.get("SMILES", ""))).strip()
        mol = Chem.MolFromSmiles(smi)
        if mol is None or mol.GetNumHeavyAtoms() > 140:
            return None
        mol3d = Chem.AddHs(mol)
        p1 = AllChem.ETKDGv3()
        p1.randomSeed = 42
        p1.maxIterations = 40
        rc = AllChem.EmbedMolecule(mol3d, p1)
        if rc != 0:
            p2 = AllChem.ETKDGv3()
            p2.randomSeed = 42
            p2.useRandomCoords = True
            p2.maxIterations = 40
            rc = AllChem.EmbedMolecule(mol3d, p2)
        if rc != 0:
            return None
        try:
            if AllChem.MMFFHasAllMoleculeParams(mol3d):
                AllChem.MMFFOptimizeMolecule(mol3d, maxIters=100)
            else:
                AllChem.UFFOptimizeMolecule(mol3d, maxIters=100)
        except Exception:
            pass
        m3 = Chem.RemoveHs(mol3d)
        mid = str(rec.get("Molecule_ID", "")).strip()
        m3.SetProp("_Name", mid)
        for k in ["Thesis_ID", "Cohort_Year", "Year", "Extraction_Channel", "InChIKey", "Novelty_Status", "MW", "cLogP", "TPSA"]:
            if k in rec and pd.notna(rec[k]) and str(rec[k]).strip() != "":
                m3.SetProp(k, str(rec[k]).strip())
        try:
            blk = Chem.MolToMolBlock(m3)
        except Exception:
            blk = Chem.MolToMolBlock(m3, kekulize=False)
        return (mid, blk) if "RDKit          3D" in blk else None
    except Exception:
        return None

def update_3d_sdf_parts(df: pd.DataFrame, per_file: int = 10000) -> tuple[int, int]:
    existing = {}
    old_files = sorted(OUT.glob("TrChemAtlas_3D_Conformers*.sdf"))
    for fp in old_files:
        txt = fp.read_text(encoding="utf-8", errors="ignore")
        for block in txt.split("$$$$"):
            b = block.strip()
            if not b or "RDKit          3D" not in b:
                continue
            mid = b.splitlines()[0].strip()
            if mid:
                existing[mid] = b

    rows = df.to_dict(orient="records")
    missing_rows = [r for r in rows if str(r.get("Molecule_ID", "")).strip() not in existing]
    if missing_rows:
        with ProcessPoolExecutor(max_workers=12) as pool:
            for res in pool.map(_embed_3d_one, missing_rows, chunksize=50):
                if res:
                    existing[res[0]] = res[1]

    ordered_blocks = []
    for r in rows:
        mid = str(r.get("Molecule_ID", "")).strip()
        if mid in existing:
            ordered_blocks.append(existing[mid])

    for fp in old_files:
        fp.unlink()

    n_sdf_parts = max(1, math.ceil(len(ordered_blocks) / per_file))
    for i in range(n_sdf_parts):
        chunk = ordered_blocks[i * per_file : (i + 1) * per_file]
        out_p = OUT / f"TrChemAtlas_3D_Conformers_part{i+1}.sdf"
        with out_p.open("w", encoding="utf-8") as fh:
            for b in chunk:
                fh.write(b + "\n$$$$\n")
    return n_sdf_parts, len(ordered_blocks)

def get_state_hash() -> str:
    h = hashlib.sha256()
    for f in sorted(SUPP.glob("*Molecules*.xlsx")):
        st = f.stat()
        h.update(f"{f.name}:{st.st_size}:{int(st.st_mtime)}".encode())
    return h.hexdigest()

def update_readme_stats(max_yr: int, total: int, nov_cnt: int, pub_cnt: int, chm_cnt: int, total_3d: int, n_sdf_parts: int):
    rd_p = BASE / "README.md"
    if not rd_p.exists():
        return
    txt = rd_p.read_text(encoding="utf-8")
    txt = re.sub(r"Current Release Highlights \(1983–\d{4} Curated Cohort\)", f"Current Release Highlights (1983–{max_yr} Curated Cohort)", txt)
    txt = re.sub(r"\*\*[\d,]+\s+Unique Standardized Chemical Structures\*\*", f"**{total:,} Unique Standardized Chemical Structures**", txt)
    nov_pct = (nov_cnt / total * 100) if total else 0
    txt = re.sub(
        r"\*\*[\d,]+\s+Dark Chemical Space Compounds \([\d.]+%\):\*\* Absent from both \*\*PubChem\*\* and \*\*ChEMBL\*\*, alongside \*\*[\d,]+\*\* PubChem-only and \*\*[\d,]+\*\* ChEMBL-indexed molecules\.",
        f"**{nov_cnt:,} Dark Chemical Space Compounds ({nov_pct:.1f}%):** Absent from both **PubChem** and **ChEMBL**, alongside **{pub_cnt:,}** PubChem-only and **{chm_cnt:,}** ChEMBL-indexed molecules.",
        txt
    )
    txt = re.sub(r"\*\*[\d,]+\s+True 3D Conformers \(ETKDGv3 \+ MMFF94 / UFF\):\*\*", f"**{total_3d:,} True 3D Conformers (ETKDGv3 + MMFF94 / UFF):**", txt)
    sdf_bullets = []
    for i in range(n_sdf_parts):
        s_idx = i * 10000 + 1
        e_idx = min((i + 1) * 10000, total_3d)
        sdf_bullets.append(f"- **3D SDF Part {i+1} ({s_idx:,}–{e_idx:,}):** [TrChemAtlas_3D_Conformers_part{i+1}.sdf](docs/data/TrChemAtlas_3D_Conformers_part{i+1}.sdf)")
    txt = re.sub(r"(?:- \*\*3D SDF Part \d+.*?\n)+", "\n".join(sdf_bullets) + "\n", txt)
    try:
        s3_p = SUPP / "Supplementary_Table_S3_Scaffold_QED_PAINS.xlsx"
        if s3_p.exists():
            s3_n = len(pd.read_excel(s3_p))
            txt = re.sub(r"\*\*[\d,]+\s+Unique Bemis–Murcko Scaffolds\*\*", f"**{s3_n:,} Unique Bemis–Murcko Scaffolds**", txt)
            txt = re.sub(r"\*\*[\d,]+\*\* unique Bemis–Murcko scaffolds", f"**{s3_n:,}** unique Bemis–Murcko scaffolds", txt)
        s5_p = SUPP / "Supplementary_Table_S5_Chemical_Characterization.xlsx"
        if s5_p.exists():
            s5_cov = pd.read_excel(s5_p, sheet_name="Coverage_Summary").set_index("Metric")["Count"].to_dict()
            blk_n = int(s5_cov.get("Clean Experimental Spectroscopic Blocks", 0))
            lnk_n = int(s5_cov.get("Unique Canonical_SMILES Linked Records", 0))
            if blk_n and lnk_n:
                txt = re.sub(
                    r"\*\*[\d,]+\*\* experimental spectroscopic blocks & \*\*[\d,]+\*\* SMILES-linked structures",
                    f"**{blk_n:,}** experimental spectroscopic blocks & **{lnk_n:,}** SMILES-linked structures",
                    txt
                )
        s6_p = SUPP / "Supplementary_Table_S6_Compound_Bioactivity_Links.xlsx"
        if s6_p.exists():
            s6_cov = pd.read_excel(s6_p, sheet_name="Coverage_Summary").set_index("Metric")["Count"].to_dict()
            tot_bio = int(s6_cov.get("Total Extracted Compound-Target-Endpoint Records", 0))
            syn_bio = int(s6_cov.get("Thesis-Synthesized Compound Records (vs Literature/Control)", 0))
            if tot_bio:
                txt = re.sub(
                    r"\*\*[\d,]+\*\* quantitative bioactivity endpoints \(`IC50`, `Ki`, `MIC`, `EC50`, `LC50`\) stratified by thesis-synthesized compounds \(`\d+`\)",
                    f"**{tot_bio:,}** quantitative bioactivity endpoints (`IC50`, `Ki`, `MIC`, `EC50`, `LC50`) stratified by thesis-synthesized compounds (`{syn_bio:,}`)",
                    txt
                )
    except Exception:
        pass
    rd_p.write_text(txt, encoding="utf-8")

def rebuild_portal_and_push():
    dfs = []
    years = []
    for f in sorted(SUPP.glob("*Molecules*.xlsx")):
        d = pd.read_excel(f)
        m_yr = re.search(r"(19\d{2}|20\d{2})", f.name)
        yr_val = int(m_yr.group(1)) if m_yr else 0
        if "Year" not in d.columns:
            d["Year"] = yr_val
        if yr_val >= 1983:
            years.append(yr_val)
        dfs.append(d)
    if not dfs:
        return
    m = pd.concat(dfs, ignore_index=True)
    if "InChIKey" in m.columns:
        m = m.drop_duplicates(subset=["InChIKey"]).reset_index(drop=True)
    if "Molecule_ID" not in m.columns:
        m["Molecule_ID"] = [f"TR-MOL-{i+1:05d}" for i in range(len(m))]

    records = []
    for idx, r in m.iterrows():
        smi = str(r.get("Canonical_SMILES", r.get("SMILES", ""))).strip()
        if not smi or smi == "nan":
            continue
        records.append({
            "id": str(r.get("Molecule_ID", f"TR-MOL-{idx+1:05d}")),
            "thesis_id": str(r.get("Thesis_ID", r.get("Tez_No", ""))),
            "year": int(r["Year"]) if pd.notna(r.get("Year")) else 0,
            "smiles": smi,
            "inchikey": str(r.get("InChIKey", "")),
            "iupac": str(r.get("IUPAC_Name", ""))[:220],
            "novelty": str(r.get("Novelty_Status", "Novel (Dark Chemical Space)")),
            "mw": round(float(r["MW"]), 1) if pd.notna(r.get("MW")) else 0,
            "clogp": round(float(r["cLogP"]), 2) if pd.notna(r.get("cLogP")) else 0,
            "tpsa": round(float(r["TPSA"]), 1) if pd.notna(r.get("TPSA")) else 0,
            "hbd": int(r["HBD"]) if pd.notna(r.get("HBD")) else 0,
            "hba": int(r["HBA"]) if pd.notna(r.get("HBA")) else 0
        })

    nov_cnt = sum(1 for x in records if "Novel" in x["novelty"])
    pub_cnt = sum(1 for x in records if "PubChem Only" in x["novelty"])
    chm_cnt = sum(1 for x in records if "ChEMBL" in x["novelty"])
    summary = {"total": len(records), "novel": nov_cnt, "pubchem_only": pub_cnt, "chembl": chm_cnt}

    for old_f in OUT.glob("molecules*.json"):
        old_f.unlink()

    chunk_size = 2500
    n_parts = max(1, math.ceil(len(records) / chunk_size))
    part_names = []
    for i in range(n_parts):
        chunk = records[i*chunk_size : (i+1)*chunk_size]
        payload = {"summary": summary, "molecules": chunk} if i == 0 else {"molecules": chunk}
        fname = f"molecules_part{i+1}.json"
        part_names.append(fname)
        (OUT / fname).write_text(json.dumps(payload, ensure_ascii=False, separators=(",", ":")))

    m.to_excel(OUT / "TrChemAtlas_Extracted_Database.xlsx", index=False)
    n_sdf_parts, total_3d = update_3d_sdf_parts(m, per_file=10000)

    idx_p = BASE / "docs/index.html"
    h = idx_p.read_text(encoding="utf-8")
    h = re.sub(r"const PART_FILES=\[.*?\];", f"const PART_FILES={json.dumps(part_names)};", h)
    sdf_links = "".join([
        f'<a href="data/TrChemAtlas_3D_Conformers_part{i+1}.sdf" download class="px-3 py-2 rounded bg-indigo-600 font-semibold">3D .SDF ({i+1}/{n_sdf_parts})</a>'
        for i in range(n_sdf_parts)
    ])
    h = re.sub(r'(<a href="data/TrChemAtlas_3D_Conformers[^"]*"[^>]*>.*?</a>)+', sdf_links, h)
    h = re.sub(r"\b\d{1,3}(?:,\d{3})+\s+unique\s+molecules", f"{len(records):,} unique molecules", h)
    idx_p.write_text(h, encoding="utf-8")

    # 6. S3, S4, S5, S6 tablolarini ve Figurleri (Figure 1-6) otomatik guncelle
    for script_name in [
        "02_build_scaffold_target_matrix.py",
        "04_extract_chemical_characterization.py",
        "10_extract_bioactivity_endpoints.py",
        "06_generate_figures_and_schematic.py",
        "11_scaffold_qed_pains_figures.py",
    ]:
        sp = BASE / "src" / script_name
        if sp.exists():
            subprocess.run([sys.executable, str(sp)], cwd=BASE, check=False)

    max_yr = max(years) if years else 2026
    update_readme_stats(max_yr, len(records), nov_cnt, pub_cnt, chm_cnt, total_3d, n_sdf_parts)

    subprocess.run(["git", "add", "-A", "supplementary/", "docs/", "figures/", "README.md", "src/auto_github_sync.py"], cwd=BASE, check=False)
    diff = subprocess.run(["git", "diff", "--cached", "--quiet"], cwd=BASE)
    if diff.returncode != 0:
        msg = f"Auto-Sync (1983-{max_yr}): Portal, {n_sdf_parts} 3D SDF parts, 6 figures & README ({len(records):,} unique molecules)"
        subprocess.run(["git", "commit", "-m", msg], cwd=BASE, check=True)
        subprocess.run(["git", "push", "origin", "main"], cwd=BASE, check=True)
        print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] PUSH OK -> {msg}", flush=True)

if __name__ == "__main__":
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] Auto GitHub Sync (Portal + Figures + README) baslatildi...", flush=True)
    while True:
        try:
            cur_hash = get_state_hash()
            old_hash = STATE_FILE.read_text().strip() if STATE_FILE.exists() else ""
            if cur_hash != old_hash:
                rebuild_portal_and_push()
                STATE_FILE.write_text(cur_hash)
        except Exception as e:
            print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] Sync uyarisi: {e}", flush=True)
        time.sleep(900)
