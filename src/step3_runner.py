import json
import re
import sys
from pathlib import Path
import pdfplumber
from rdkit import Chem
from rdkit.Chem import rdqueries
from step3_pubchem import resolve_names


def norm_hdr(txt):
    t = re.sub(r"\s+", "", (txt or "")).upper()
    if t in {"RJ", "RI", "R!", "R1"}:
        return "R1"
    if t in {"R2", "RZ"}:
        return "R2"
    return t


def scan_pdf(pdf_path, tez_dir):
    rgroup_raw = tez_dir / ".step3_rgroup_raw.json"
    if rgroup_raw.exists() and rgroup_raw.read_text("utf-8").strip() not in ("", "[]"):
        return
    extracted = []
    crop_dir = tez_dir / ".step3_cells"
    with pdfplumber.open(pdf_path) as pdf:
        for page_idx, page in enumerate(pdf.pages):
            txt = page.extract_text() or ""
            if "Fonksiyonel" in txt and "O.d." in txt:
                continue
            for t_idx, tbl in enumerate(page.find_tables() or []):
                rows = tbl.extract() or []
                if len(rows) < 2 or not rows[0]:
                    continue
                headers = [norm_hdr(c) for c in rows[0]]
                r_cols = [(i, h) for i, h in enumerate(headers) if re.fullmatch(r"R[1-9]", h)]
                if not r_cols:
                    continue
                crop_dir.mkdir(parents=True, exist_ok=True)
                crops = {}
                for r_i, row_obj in enumerate(tbl.rows[1:], start=1):
                    for c_i, bbox in enumerate(row_obj.cells):
                        if bbox is None or c_i >= len(headers):
                            continue
                        png = crop_dir / f"p{page_idx}_t{t_idx}_r{r_i}_c{c_i}_{headers[c_i]}.png"
                        page.crop(bbox).to_image(resolution=300).save(png)
                        crops[f"{r_i}:{c_i}"] = str(png)
                extracted.append({
                    "page": page_idx,
                    "headers": headers,
                    "r_cols": r_cols,
                    "rows": rows[1:],
                    "cell_crops": crops,
                    "core_smiles": "",
                    "r_groups": [],
                })
    rgroup_raw.write_text(json.dumps(extracted, ensure_ascii=False, indent=2), "utf-8")


def norm_dummies(smi, fallback_map=None):
    mol = Chem.MolFromSmiles(smi)
    if mol is None or not any(a.GetAtomicNum() > 0 for a in mol.GetAtoms()):
        return None
    if len(Chem.GetMolFrags(mol)) > 1:
        return None
    q = rdqueries.AtomNumEqualsQueryAtom(0)
    if len(list(mol.GetAtomsMatchingQuery(q))) > 1 and fallback_map is not None:
        return None
    rw = Chem.RWMol(mol)
    for a in rw.GetAtomsMatchingQuery(q):
        iso = a.GetIsotope()
        if iso > 0 and a.GetAtomMapNum() == 0:
            a.SetAtomMapNum(iso)
            a.SetIsotope(0)
        elif a.GetAtomMapNum() == 0 and fallback_map is not None:
            a.SetAtomMapNum(fallback_map)
    return rw.GetMol()


def build_molzip(per_tez_dir):
    cache_file = Path.home() / "TrChemAtlas/data/pubchem_name_cache.json"
    for tez_dir in sorted(Path(per_tez_dir).iterdir()):
        raw_p = tez_dir / ".step3_rgroup_raw.json"
        if not tez_dir.is_dir() or not raw_p.exists():
            continue
        zipped, seen = [], set()
        for entry in json.loads(raw_p.read_text("utf-8")):
            core_smi, r_groups = entry.get("core_smiles", ""), entry.get("r_groups", [])
            if core_smi and r_groups:
                try:
                    core_mol = norm_dummies(core_smi)
                    if core_mol is not None:
                        rw = Chem.RWMol(core_mol)
                        for idx, rg in enumerate(r_groups, start=1):
                            frag = norm_dummies(rg, fallback_map=idx)
                            if frag is not None:
                                rw.InsertMol(frag)
                        comb = Chem.molzip(rw.GetMol())
                        Chem.SanitizeMol(comb)
                        smi = Chem.MolToSmiles(comb, canonical=True)
                        if smi not in seen:
                            zipped.append({"smiles": smi})
                            seen.add(smi)
                except Exception as exc:
                    print(f"[ADIM 3 UYARI] {tez_dir.name}: {exc}")
            names = entry.get("name_fallback") or []
            if names:
                for row in resolve_names(names, cache_file):
                    if row["smiles"] not in seen:
                        zipped.append(row)
                        seen.add(row["smiles"])
        (tez_dir / ".step3_molzip.json").write_text(
            json.dumps(zipped, ensure_ascii=False, indent=2), "utf-8"
        )


if __name__ == "__main__":
    mode = sys.argv[1]
    per_tez = Path(sys.argv[2])
    if mode == "scan":
        for item in json.loads(sys.argv[3]):
            tdir = per_tez / f"TR-{item['tez_no']}"
            tdir.mkdir(parents=True, exist_ok=True)
            scan_pdf(item["path"], tdir)
    elif mode == "zip":
        build_molzip(per_tez)
