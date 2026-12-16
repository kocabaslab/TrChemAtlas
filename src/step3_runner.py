import csv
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
                if any(k in h for h in headers for k in ("RMSEC", "RMSECV", "RMSEP", "PRESS", "ANOVA")):
                    continue
                r_cols = [(i, h) for i, h in enumerate(headers) if re.fullmatch(r"R[1-9]?", h)]
                if not r_cols:
                    continue
                crop_dir.mkdir(parents=True, exist_ok=True)
                crops = {}
                for r_i, row_obj in enumerate(tbl.rows[1:], start=1):
                    for c_i, bbox in enumerate(row_obj.cells):
                        if bbox is None or c_i >= len(headers):
                            continue
                        png = crop_dir / f"p{page_idx}_t{t_idx}_r{r_i}_c{c_i}_{headers[c_i]}.png"
                        png = Path(png)
                        png = png.with_name(re.sub(r"[^A-Za-z0-9._-]", "_", png.name)[:120])
                        png.parent.mkdir(parents=True, exist_ok=True)
                        page.crop(bbox).to_image(resolution=300).save(png)
                        crops[f"{r_i}:{c_i}"] = str(png)
                extracted.append({
                    "pdf_path": str(pdf_path),
                    "page": page_idx,
                    "headers": headers,
                    "r_cols": r_cols,
                    "rows": rows[1:],
                    "cell_crops": crops,
                    "core_smiles": "",
                    "r_groups": [],
                })
    rgroup_raw.write_text(json.dumps(extracted, ensure_ascii=False, indent=2), "utf-8")


def _prep_core(smi):
    mol = Chem.MolFromSmiles(smi)
    if mol is None or len(Chem.GetMolFrags(mol)) != 1:
        return None, []
    dummies = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
    if not dummies or any(a.GetDegree() != 1 for a in dummies):
        return None, []
    maps = []
    for idx, atom in enumerate(dummies, start=1):
        atom.SetAtomMapNum(idx)
        maps.append(idx)
    return mol, maps


def _prep_substituent(smi, map_num):
    s = (smi or "").strip()
    if not s:
        return None
    if s in ("[H]", "H"):
        mol = Chem.MolFromSmiles(f"[H][*:{map_num}]", sanitize=False)
        if mol is not None:
            Chem.SanitizeMol(mol)
        return mol
    mol = Chem.MolFromSmiles(s)
    if mol is None or len(Chem.GetMolFrags(mol)) != 1:
        return None
    dummies = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
    if len(dummies) == 1:
        dummies[0].SetAtomMapNum(map_num)
        return mol
    if len(dummies) > 1:
        return None
    rw = Chem.RWMol(mol)
    target = next(
        (a.GetIdx() for a in rw.GetAtoms() if a.GetAtomicNum() > 1 and a.GetTotalNumHs() > 0),
        None,
    )
    if target is None:
        return None
    d_idx = rw.AddAtom(Chem.Atom(0))
    rw.GetAtomWithIdx(d_idx).SetAtomMapNum(map_num)
    rw.AddBond(target, d_idx, Chem.BondType.SINGLE)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return out


def _pick_cell_smiles(cell_smiles, key):
    info = cell_smiles.get(key)
    if not isinstance(info, dict):
        return ""
    if info.get("frags"):
        return info["frags"][0]
    items = info.get("items") or []
    if items and isinstance(items[0], dict):
        return items[0].get("smiles", "")
    return ""


def build_molzip(per_tez_dir):
    per_tez_path = Path(per_tez_dir)
    cache_file = Path.home() / "TrChemAtlas/data/pubchem_name_cache.json"
    summary_rows = []
    for tez_dir in sorted(per_tez_path.iterdir()):
        raw_p = tez_dir / ".step3_rgroup_raw.json"
        if not tez_dir.is_dir() or not raw_p.exists():
            continue
        zipped, seen = [], set()
        for entry in json.loads(raw_p.read_text("utf-8")):
            page_idx = entry.get("page", "")
            core_smi = entry.get("core_smiles", "")
            core_conf = entry.get("core_confidence", "")
            r_pairs = [(int(idx), str(hdr)) for idx, hdr in entry.get("r_cols", [])]
            r_cols = [idx for idx, _ in r_pairs]
            cell_smiles = entry.get("cell_smiles") or {}
            rows = entry.get("rows") or []
            if core_smi and r_cols and cell_smiles:
                core_mol, maps = _prep_core(core_smi)
                if core_mol is not None and len(maps) <= len(r_cols):
                    for r_i in range(1, len(rows) + 1):
                        try:
                            rw = Chem.RWMol(core_mol)
                            ok = True
                            used_parts = []
                            for map_num, (c_i, hdr) in zip(maps, r_pairs):
                                frag_smi = _pick_cell_smiles(cell_smiles, f"{r_i}:{c_i}")
                                frag = _prep_substituent(frag_smi, map_num)
                                if frag is None:
                                    ok = False
                                    break
                                rw.InsertMol(frag)
                                used_parts.append(f"{hdr}={frag_smi}")
                            if not ok:
                                continue
                            merged = rw.GetMol()
                            by_map = {}
                            for a in merged.GetAtoms():
                                if a.GetAtomicNum() == 0 and a.GetAtomMapNum() > 0:
                                    by_map.setdefault(a.GetAtomMapNum(), []).append(a)
                            valid_zip = all(
                                len(pair) == 2
                                and all(x.GetDegree() == 1 for x in pair)
                                and pair[0].GetBonds()[0].GetBondType() == pair[1].GetBonds()[0].GetBondType()
                                for pair in by_map.values()
                            )
                            if not valid_zip:
                                continue
                            comb = Chem.molzip(merged)
                            Chem.SanitizeMol(comb)
                            comb = Chem.RemoveHs(comb)
                            smi = Chem.MolToSmiles(comb, canonical=True)
                            if "." not in smi and "*" not in smi and smi not in seen:
                                zipped.append({"smiles": smi})
                                seen.add(smi)
                                summary_rows.append({
                                    "Tez_No": tez_dir.name,
                                    "Sayfa": page_idx,
                                    "Satir_No": r_i,
                                    "Kaynak": "RDKit_molzip",
                                    "Core_SMILES": core_smi,
                                    "Core_Guven": core_conf,
                                    "R_Sutunlari_ve_Degerleri": "; ".join(used_parts),
                                    "Urun_SMILES": smi,
                                })
                        except Exception as exc:
                            print(f"[ADIM 3 UYARI] {tez_dir.name} r{r_i}: {exc}")
            names = entry.get("name_fallback") or []
            if names:
                for row in resolve_names(names, cache_file):
                    if row["smiles"] not in seen:
                        zipped.append(row)
                        seen.add(row["smiles"])
                        summary_rows.append({
                            "Tez_No": tez_dir.name,
                            "Sayfa": page_idx,
                            "Satir_No": "",
                            "Kaynak": "PubChem_name_fallback",
                            "Core_SMILES": core_smi,
                            "Core_Guven": core_conf,
                            "R_Sutunlari_ve_Degerleri": row.get("name", ""),
                            "Urun_SMILES": row["smiles"],
                        })
        (tez_dir / ".step3_molzip.json").write_text(
            json.dumps(zipped, ensure_ascii=False, indent=2), "utf-8"
        )
    out_csv = per_tez_path.parent / "YOKTEZ_TOPLU_RGROUP_TABLOSU.csv"
    fieldnames = [
        "Tez_No",
        "Sayfa",
        "Satir_No",
        "Kaynak",
        "Core_SMILES",
        "Core_Guven",
        "R_Sutunlari_ve_Degerleri",
        "Urun_SMILES",
    ]
    with out_csv.open("w", encoding="utf-8-sig", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(summary_rows)
    print(f"R-GROUP CSV YAZILDI: {out_csv} ({len(summary_rows)} satir)")


if __name__ == "__main__":
    mode = sys.argv[1]
    per_tez = Path(sys.argv[2])
    if mode == "scan":
        for item in json.loads(sys.argv[3]):
            tdir = per_tez / f"TR-{item['tez_no']}"
            tdir.mkdir(parents=True, exist_ok=True)
            try:
                scan_pdf(item["path"], tdir)
            except Exception as exc:
                print(f"[ADIM 3 UYARI] {item.get('tez_no', item['path'])} atlandi: {exc}", flush=True)
                tdir.mkdir(parents=True, exist_ok=True)
                raw_f = tdir / ".step3_rgroup_raw.json"
                if not raw_f.exists():
                    raw_f.write_text("[]", encoding="utf-8")
    elif mode == "zip":
        build_molzip(per_tez)
