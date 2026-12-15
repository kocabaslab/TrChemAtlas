import json
import os
import subprocess
import sys
from pathlib import Path

BATCH_SCRIPT = r"""
import json
import re
import sys
from pathlib import Path
import numpy as np
import pdfplumber
from PIL import Image
import torch
from molscribe import MolScribe
from huggingface_hub import hf_hub_download

ABBREV = {
    "H": "[H]",
    "CH3": "C",
    "ME": "C",
    "CH2CH3": "CC",
    "ET": "CC",
    "OCH3": "OC",
    "OME": "OC",
    "OCH2CH3": "OCC",
    "OET": "OCC",
    "OH": "O",
    "NH2": "N",
    "NO2": "[N+](=O)[O-]",
    "CL": "Cl",
    "BR": "Br",
    "F": "F",
    "I": "I",
    "CF3": "C(F)(F)F",
    "CN": "C#N",
}

def split_horizontal_bands(img_path: str, out_dir: Path, prefix: str) -> list[str]:
    gray = np.array(Image.open(img_path).convert("L"))
    ink_per_row = (gray < 210).sum(axis=1)
    active = ink_per_row > max(3, int(gray.shape[1] * 0.005))
    bands = []
    start = None
    for y, flag in enumerate(active):
        if flag and start is None:
            start = y
        elif not flag and start is not None:
            if y - start >= 18:
                bands.append((max(0, start - 6), min(gray.shape[0], y + 6)))
            start = None
    if start is not None and gray.shape[0] - start >= 18:
        bands.append((max(0, start - 6), gray.shape[0]))
    if len(bands) <= 1:
        return [img_path]
    out_paths = []
    src = Image.open(img_path)
    for idx, (y0, y1) in enumerate(bands):
        sub_path = out_dir / f"{prefix}_band{idx}.png"
        src.crop((0, y0, src.width, y1)).save(sub_path)
        out_paths.append(str(sub_path))
    return out_paths

def text_tokens_to_frags(raw_text: str) -> list[str]:
    compact = re.sub(r"[^A-Za-z0-9]", "", (raw_text or "").upper())
    if not compact:
        return []
    pattern = re.compile("|".join(sorted(ABBREV.keys(), key=len, reverse=True)))
    matches = pattern.findall(compact)
    if "".join(matches) == compact and matches:
        return [ABBREV[m] for m in matches]
    return []

def crop_core_above_table(pdf_path: Path, page_idx: int, out_png: Path) -> bool:
    if not pdf_path.exists():
        return False
    with pdfplumber.open(pdf_path) as pdf:
        if page_idx >= len(pdf.pages):
            return False
        page = pdf.pages[page_idx]
        tables = page.find_tables() or []
        if not tables:
            return False
        x0, y0, x1, _ = tables[0].bbox
        top = max(0, y0 - 170)
        if y0 - top < 25:
            return False
        page.crop((x0, top, x1, y0)).to_image(resolution=300).save(out_png)
        return True

json_path = Path(sys.argv[1])
data = json.loads(json_path.read_text(encoding="utf-8"))
if not data:
    sys.exit(0)

ckpt = hf_hub_download("yujieq/MolScribe", "swin_base_char_aux_1m.pth")
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
model = MolScribe(ckpt, device=device)

tez_slug = json_path.parent.name.removeprefix("TR-")
candidate_pdfs = [
    Path(f"/tmp/{tez_slug}.pdf"),
    Path.home() / "TrChemAtlas/data/raw_pdfs" / f"{tez_slug}.pdf",
    *sorted((Path.home() / "TrChemAtlas/tezler").glob(f"**/{tez_slug}.pdf")),
]
pdf_path = next((p for p in candidate_pdfs if p.exists()), Path("/tmp/rgroup_only_pages.pdf"))

band_dir = json_path.parent / ".step3_bands"
band_dir.mkdir(parents=True, exist_ok=True)

for t_idx, entry in enumerate(data):
    page_idx = int(entry.get("page", 0))
    ep = Path(entry["pdf_path"]) if entry.get("pdf_path") else pdf_path
    if ep.exists():
        pdf_path = ep
    core_png = band_dir / f"p{page_idx}_t{t_idx}_core.png"
    if crop_core_above_table(pdf_path, page_idx, core_png):
        core_out = model.predict_image_file(str(core_png), return_atoms_bonds=False, return_confidence=True)
        core_smi = (core_out.get("smiles") or "").strip()
        core_conf = float(core_out.get("confidence", 0.0))
        entry["core_crop"] = str(core_png)
        entry["core_confidence"] = core_conf
        if core_smi and "." not in core_smi and core_conf >= 0.35:
            entry["core_smiles"] = core_smi

    cell_crops = entry.get("cell_crops", {})
    rows = entry.get("rows", [])
    r_col_indices = {int(idx) for idx, _ in entry.get("r_cols", [])}
    cell_smiles = {}
    r_groups = []
    name_fallback = []

    for r_row in rows:
        if r_row and r_row[0]:
            for tok in r_row[0].splitlines():
                clean_tok = tok.strip()
                if len(clean_tok) >= 4:
                    name_fallback.append(clean_tok)

    for key, img_path in sorted(cell_crops.items()):
        row_str, col_str = key.split(":")
        row_idx, col_idx = int(row_str) - 1, int(col_str)
        if col_idx not in r_col_indices or not Path(img_path).exists():
            continue
        raw_cell = rows[row_idx][col_idx] if row_idx < len(rows) and col_idx < len(rows[row_idx]) else ""
        dict_frags = text_tokens_to_frags(raw_cell)
        if dict_frags:
            cell_smiles[key] = {"source": "abbrev_dict", "frags": dict_frags, "confidence": 1.0}
            r_groups.extend(dict_frags)
            continue

        sub_imgs = split_horizontal_bands(img_path, band_dir, f"p{page_idx}_r{row_str}_c{col_str}")
        preds = []
        for s_img in sub_imgs:
            out = model.predict_image_file(s_img, return_atoms_bonds=False, return_confidence=True)
            smi = (out.get("smiles") or "").strip()
            conf = float(out.get("confidence", 0.0))
            if smi:
                preds.append({"smiles": smi, "confidence": conf})
                if "." not in smi and conf >= 0.35:
                    r_groups.append(smi)
        cell_smiles[key] = {"source": "molscribe_bands", "items": preds}

    entry["cell_smiles"] = cell_smiles
    entry["r_groups"] = r_groups
    entry["name_fallback"] = list(dict.fromkeys(name_fallback))

json_path.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
print(f"MOLSCRIBE_V3_OK: {json_path.parent.name} ({device})")
"""

def run_worker(raw_json: Path) -> None:
    gpu_env = {**os.environ, "PYTORCH_CUDA_ALLOC_CONF": "expandable_segments:True"}
    proc = subprocess.run(
        [sys.executable, "-u", "-c", BATCH_SCRIPT, str(raw_json)],
        env=gpu_env,
        capture_output=True,
        text=True,
    )
    if proc.returncode == 0:
        if proc.stdout.strip():
            print(proc.stdout.strip())
        return
    cpu_env = {**os.environ, "CUDA_VISIBLE_DEVICES": ""}
    subprocess.run(
        [sys.executable, "-u", "-c", BATCH_SCRIPT, str(raw_json)],
        env=cpu_env,
        check=True,
    )

if __name__ == "__main__":
    per_tez_root = Path(sys.argv[1])
    for tez_dir in sorted(per_tez_root.iterdir()):
        raw_json = tez_dir / ".step3_rgroup_raw.json"
        if tez_dir.is_dir() and raw_json.exists():
            run_worker(raw_json)
