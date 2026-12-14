import json
import time
import urllib.parse
import urllib.request
from pathlib import Path
from rdkit import Chem

TR_MAP = str.maketrans("çğıöşüÇĞİÖŞÜ", "cgiosuCGIOSU")
PUG_HOST = "https://pubchem" + ".ncbi.nlm.nih.gov"
PUG_PREFIX = PUG_HOST + "/rest/pug/compound/name/"
PUG_SUFFIX = "/property/SMILES/TXT"


def name_variants(raw_name):
    base = raw_name.strip()
    asc = base.translate(TR_MAP)
    cands = [base, asc]
    if asc.lower().endswith("in") and not asc.lower().endswith("ine"):
        cands.append(asc + "e")
    if asc.lower().startswith("piri"):
        cands.append("Pyri" + asc[4:])
        if not asc.lower().endswith("e"):
            cands.append("Pyri" + asc[4:] + "e")
    return list(dict.fromkeys(c for c in cands if len(c) >= 4))


def fetch_smiles(name):
    for cand in name_variants(name):
        url = PUG_PREFIX + urllib.parse.quote(cand) + PUG_SUFFIX
        try:
            with urllib.request.urlopen(url, timeout=10) as resp:
                lines = [x.strip() for x in resp.read().decode("utf-8").splitlines() if x.strip()]
                if lines:
                    return lines[0]
        except Exception:
            pass
        time.sleep(1.0)
    return ""


def resolve_names(names, cache_path):
    cpath = Path(cache_path)
    cache = json.loads(cpath.read_text("utf-8")) if cpath.exists() else {}
    out, dirty = [], False
    for raw in names:
        key = raw.strip().lower()
        if key not in cache:
            cache[key] = fetch_smiles(raw)
            dirty = True
        mol = Chem.MolFromSmiles(cache[key]) if cache[key] else None
        if mol is not None:
            Chem.SanitizeMol(mol)
            out.append({"smiles": Chem.MolToSmiles(mol, canonical=True), "name": raw})
    if dirty:
        cpath.parent.mkdir(parents=True, exist_ok=True)
        cpath.write_text(json.dumps(cache, ensure_ascii=False, indent=2), "utf-8")
    return out
