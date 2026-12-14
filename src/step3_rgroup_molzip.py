import json
import os
import subprocess
import sys
from typing import Any

from rdkit import Chem
from rdkit.Chem import rdqueries


def _has_real_atoms(mol: Chem.Mol) -> bool:
    return any(atom.GetAtomicNum() > 0 for atom in mol.GetAtoms())


def _dummy_atoms(mol: Chem.Mol) -> list[Chem.Atom]:
    q = rdqueries.AtomNumEqualsQueryAtom(0)
    return list(mol.GetAtomsMatchingQuery(q))


def _normalize_attachment_maps(smiles: str) -> Chem.Mol | None:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or not _has_real_atoms(mol):
        return None
    rw = Chem.RWMol(mol)
    for atom in _dummy_atoms(rw):
        iso = atom.GetIsotope()
        if iso > 0 and atom.GetAtomMapNum() == 0:
            atom.SetAtomMapNum(iso)
            atom.SetIsotope(0)
    return rw.GetMol()


def zip_core_and_fragments(core_smiles: str, frag_smiles_list: list[str]) -> str | None:
    core = _normalize_attachment_maps(core_smiles)
    if core is None:
        return None
    combined = Chem.RWMol(core)
    for fsmi in frag_smiles_list:
        frag = _normalize_attachment_maps(fsmi)
        if frag is None:
            continue
        if len(_dummy_atoms(frag)) > 1:
            continue
        combined.InsertMol(frag)
    try:
        zipped = Chem.molzip(combined.GetMol())
        Chem.SanitizeMol(zipped)
        return Chem.MolToSmiles(zipped, canonical=True)
    except Exception:
        return None


def parse_rgroup_json(out_json: str) -> list[dict[str, Any]]:
    with open(out_json, encoding="utf-8") as fh:
        raw = json.load(fh)
    cleaned: list[dict[str, Any]] = []
    for entry in raw:
        page_idx = entry.get("page")
        for rxn in entry.get("reactions", []):
            for role in ("reactants", "products"):
                for item in rxn.get(role, []):
                    smi = item.get("smiles") or ""
                    mol = _normalize_attachment_maps(smi)
                    if mol is None:
                        continue
                    cleaned.append(
                        {
                            "page": page_idx,
                            "role": role,
                            "bbox": item.get("bbox"),
                            "smiles": Chem.MolToSmiles(mol, canonical=True),
                            "dummy_maps": sorted(
                                a.GetAtomMapNum()
                                for a in _dummy_atoms(mol)
                                if a.GetAtomMapNum() > 0
                            ),
                        }
                    )
    return cleaned


def extract_rgroup_records(
    pdf_path: str,
    ckpt_path: str = "/home/fatih/.cache/layoutparser/publaynet-tf_efficientdet_d1.pth.tar",
    out_json: str = "/tmp/openchemie_rgroup_sample.json",
    ocsr_python: str = "/home/fatih/miniforge3/envs/ocsr_gpu/bin/python",
) -> list[dict[str, Any]]:
    runner = (
        "import json; from openchemie import OpenChemIE; "
        "m=OpenChemIE(); "
        f"m.init_pdfparser(ckpt_path={ckpt_path!r}); "
        f"res=m.extract_reactions_from_figures_and_tables_in_pdf({pdf_path!r}, "
        "num_pages=None, batch_size=1, molscribe=True, ocr=True); "
        f"open({out_json!r},'w',encoding='utf-8').write("
        "json.dumps(res, ensure_ascii=False, indent=2, default=str))"
    )
    gpu_env = {**os.environ, "PYTORCH_CUDA_ALLOC_CONF": "expandable_segments:True"}
    proc = subprocess.run(
        [ocsr_python, "-u", "-c", runner],
        env=gpu_env,
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        cpu_env = {**os.environ, "CUDA_VISIBLE_DEVICES": ""}
        subprocess.run([ocsr_python, "-u", "-c", runner], env=cpu_env, check=True)
    return parse_rgroup_json(out_json)


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--from-json":
        rows = parse_rgroup_json(sys.argv[2])
    elif len(sys.argv) > 1:
        rows = extract_rgroup_records(sys.argv[1])
    else:
        rows = parse_rgroup_json("/tmp/openchemie_rgroup_sample.json")
    print(f"GECERLI_KAYIT: {len(rows)}")
    print(json.dumps(rows[:5], ensure_ascii=False, indent=2))
