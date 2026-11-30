import os
import re
import json
import subprocess
from pathlib import Path

CONDA_BIN = os.path.expanduser("~/miniforge3/bin/conda")
BASE_DIR = Path.home() / "TrChemAtlas"
INPUT_DIR = Path("/home/fatih/TrChemAtlas/tezler/2024_active")
OUTPUT_DIR = Path("/home/fatih/TrChemAtlas/ciktilar_2024")
PER_TEZ_DIR = OUTPUT_DIR / "tez_bazli_raporlar"

for d in [INPUT_DIR, OUTPUT_DIR, PER_TEZ_DIR]:
    d.mkdir(parents=True, exist_ok=True)

def extract_tez_no(filename: str) -> str:
    match = re.search(r'(\d{5,8})', filename)
    return match.group(1) if match else Path(filename).stem

def run_in_env(env_name: str, python_code: str):
    tmp_script = BASE_DIR / f"_tmp_{env_name}.py"
    tmp_script.write_text(python_code, encoding="utf-8")
    cmd = [CONDA_BIN, "run", "--no-capture-output", "-n", env_name, "python", str(tmp_script)]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"  [{env_name} HATA DETAYI]:\n{result.stderr.strip()}")
    return result.stdout.strip()

def step1_2_iupac_and_opsin(pdf_files):
    items = [{"tez_no": extract_tez_no(p.name), "path": str(p)} for p in pdf_files]
    in_json = BASE_DIR / "_tmp_iupac_items.json"
    in_json.write_text(json.dumps(items, ensure_ascii=False, indent=2), encoding="utf-8")
    subprocess.run(
        [str(CONDA_BIN), "run", "--no-capture-output", "-n", "chem_core", "python", str(Path.home() / "TrChemAtlas/src/iupac_ai_worker.py"), str(in_json), str(PER_TEZ_DIR)],
        check=False
    )

def step3_rgroup_molzip(pdf_files):
    print(">>> ADIM 3: R-Group tabloları taranıyor ve RDKit molzip ile SMILES üretiliyor...")
    payload = json.dumps([{"path": str(p), "tez_no": extract_tez_no(p.name)} for p in pdf_files])
    openchemie_code = f"""
import json
from pathlib import Path
items = json.loads('''{payload}''')
per_tez_root = Path("{PER_TEZ_DIR}")
for item in items:
    tez_dir = per_tez_root / f"TR-{{item['tez_no']}}"
    tez_dir.mkdir(parents=True, exist_ok=True)
    rgroup_raw = tez_dir / ".step3_rgroup_raw.json"
    if rgroup_raw.exists():
        continue
    extracted = []
    try:
        from openchemie import OpenChemIE
        res = OpenChemIE().extract_molecules_from_pdf(item["path"])
        for entry in res:
            if "*" in entry.get("smiles", "") or "R1" in str(entry):
                extracted.append(entry)
    except Exception:
        pass
    rgroup_raw.write_text(json.dumps(extracted, ensure_ascii=False, indent=2), encoding="utf-8")
"""
    print(run_in_env("ocsr_gpu", openchemie_code))

    molzip_code = f"""
import json
from pathlib import Path
from rdkit import Chem
for tez_dir in sorted(Path("{PER_TEZ_DIR}").iterdir()):
    if not tez_dir.is_dir():
        continue
    rgroup_raw, rgroup_zipped = tez_dir / ".step3_rgroup_raw.json", tez_dir / ".step3_molzip.json"
    if not rgroup_raw.exists() or rgroup_zipped.exists():
        continue
    zipped = []
    for entry in json.loads(rgroup_raw.read_text(encoding="utf-8")):
        core_smi, r_groups = entry.get("core_smiles", ""), entry.get("r_groups", [])
        if core_smi and r_groups:
            try:
                rw = Chem.RWMol(Chem.MolFromSmiles(core_smi))
                for rg in r_groups:
                    frag = Chem.MolFromSmiles(rg)
                    if frag:
                        rw.InsertMol(frag)
                combined = Chem.molzip(rw.GetMol())
                Chem.SanitizeMol(combined)
                zipped.append({{"smiles": Chem.MolToSmiles(combined, canonical=True)}})
            except Exception:
                continue
    rgroup_zipped.write_text(json.dumps(zipped, ensure_ascii=False, indent=2), encoding="utf-8")
"""
    print(run_in_env("chem_core", molzip_code))

def step4_decimer_visual(pdf_files):
    print(">>> ADIM 4: Tüm tezlerin yalnızca Sentez / Bulgular / Şema sayfalarında Hızlı DECIMER çalıştırılıyor...")
    payload = json.dumps([{"path": str(p), "tez_no": extract_tez_no(p.name)} for p in pdf_files])
    code = f"""
import json, re
from pathlib import Path
from PIL import Image
import fitz
from decimer_segmentation import segment_chemical_structures_from_file
from DECIMER import predict_SMILES

SYNTHESIS_KEYWORDS = re.compile(
    r"(sentez|deneysel|bulgular|tartışma|şema|sema|bileşik|bilesik|türevi|turevi|verim|erime\s+noktası|1h-nmr|13c-nmr|ft-ir|hrms|scheme|synthesis|experimental)",
    re.IGNORECASE
)
EXCLUDE_SECTION_KEYWORDS = re.compile(
    r"^\s*(kaynaklar|references|özgeçmiş|ozgecmis|içindekiler|icindekiler|kısaltmalar|kisaltmalar)\b",
    re.IGNORECASE | re.MULTILINE
)

items = json.loads('''{payload}''')
for item in items:
    pdf_path, tez_no = Path(item["path"]), item["tez_no"]
    tez_dir = Path("{PER_TEZ_DIR}") / f"TR-{{tez_no}}"
    crops_dir = tez_dir / f"TR-{{tez_no}}_gorseller"
    decimer_cache = tez_dir / ".step4_decimer.json"
    if decimer_cache.exists():
        continue

    doc = fitz.open(str(pdf_path))
    total_pages = len(doc)
    selected_pages = []
    in_references = False

    for page_idx in range(total_pages):
        page_text = doc[page_idx].get_text("text") or ""
        if EXCLUDE_SECTION_KEYWORDS.search(page_text[:300]):
            in_references = True
        if in_references:
            continue
        # Ilk %15 giris/ozet sayfalarini (ozel sentez kelimesi yoksa) atla
        if page_idx < max(3, int(total_pages * 0.12)) and not re.search(r"(şema|sema|deneysel|1h-nmr)", page_text, re.IGNORECASE):
            continue
        if SYNTHESIS_KEYWORDS.search(page_text):
            selected_pages.append(page_idx)

    if not selected_pages:
        selected_pages = list(range(max(0, int(total_pages * 0.15)), total_pages))

    filtered_pdf = tez_dir / f"_filtered_TR-{{tez_no}}.pdf"
    sub_doc = fitz.open()
    for p_idx in selected_pages:
        sub_doc.insert_pdf(doc, from_page=p_idx, to_page=p_idx)
    sub_doc.save(str(filtered_pdf))
    sub_doc.close()
    doc.close()

    print(f"  [SAYFA FILTRESI]: TR-{{tez_no}} -> Toplam {{total_pages}} sayfadan {{len(selected_pages)}} sentez/bulgu sayfasi secildi. DECIMER basliyor...")
    crops_dir.mkdir(parents=True, exist_ok=True)
    visual_records = []
    try:
        for idx, img in enumerate(segment_chemical_structures_from_file(str(filtered_pdf)), start=1):
            img_file = crops_dir / f"TR-{{tez_no}}_img_{{idx}}.png"
            Image.fromarray(img).save(img_file)
            visual_records.append({{"gorsel_dosya": img_file.name, "decimer_smiles": predict_SMILES(str(img_file))}})
        print(f"  [DECIMER TAMAM]: TR-{{tez_no}} -> {{len(visual_records)}} gorsel islendi.")
    except Exception as e:
        print(f"  [DECIMER HATA - TR-{{tez_no}}]: {{e}}")
    finally:
        if filtered_pdf.exists():
            filtered_pdf.unlink()
    decimer_cache.write_text(json.dumps(visual_records, ensure_ascii=False, indent=2), encoding="utf-8")
"""
    print(run_in_env("decimer_biochem", code))

def step5_assign_ids_and_export():
    print(">>> ADIM 5: Çözücü/Reaktif eleniyor, İlaç-Benzeri yapılar seçiliyor ve Excel/SDF üretiliyor...")
    code = f"""
import json
from pathlib import Path
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski, rdMolDescriptors, inchi

SOLVENT_REAGENT_INCHIKEYS = {{
    "OKKJLVBELUTLKV-UHFFFAOYSA-N", "LFQSCWFLJHTTHZ-UHFFFAOYSA-N", "XEKOWRVHYACXOJ-UHFFFAOYSA-N",
    "YMWUJEATGCHHMB-UHFFFAOYSA-N", "HEDRZPFGACZZDS-UHFFFAOYSA-N", "VLKZOEOYAKHREP-UHFFFAOYSA-N",
    "YXFVVABEGXRONW-UHFFFAOYSA-N", "CSCPPACGZOOCGX-UHFFFAOYSA-N", "ZMXDDKWLCZADIW-UHFFFAOYSA-N",
    "IAZDPXIOMUYVGZ-UHFFFAOYSA-N", "WYURNTSHIVDZCO-UHFFFAOYSA-N", "WEVYAHXRMPXWCK-UHFFFAOYSA-N",
    "RTZKZFJDLAIYFH-UHFFFAOYSA-N", "UHOVQNZJYSORNB-UHFFFAOYSA-N", "QTBSBXVTEAMEQO-UHFFFAOYSA-N",
    "XLYOFNOQVPJJNP-UHFFFAOYSA-N", "HEMHJVSKTPXQMS-UHFFFAOYSA-N", "VEXZGXHMUGYJMC-UHFFFAOYSA-N",
    "QAOWNCQODCNURD-UHFFFAOYSA-N", "CSNNHWWHGAXBCP-UHFFFAOYSA-N", "PMZURENOXWZQJG-UHFFFAOYSA-N",
    "UIIMBOGJGJSBVW-UHFFFAOYSA-N", "CDBYLPFSWZWCQE-UHFFFAOYSA-N", "BWHMMNNQKKPAPP-UHFFFAOYSA-N",
    "ZMANZCXQSJIPKH-UHFFFAOYSA-N", "JUJWROOIHBZHMG-UHFFFAOYSA-N",
}}

SOLVENT_KEYWORDS = {{"metanol", "methanol", "etanol", "ethanol", "etil asetat", "ethyl acetate", "diklorometan", "dichloromethane", "kloroform", "chloroform", "hekzan", "hexane", "toluen", "toluene", "aseton", "acetone", "asetonitril", "acetonitrile", "dietil eter", "diethyl ether", "asetik asit", "acetic acid", "hidroklorik asit", "sülfürik asit", "trietilamin", "piridin", "pyridine"}}

def is_drug_like_molecule(mol):
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    if not frags:
        return None
    main_mol = max(frags, key=lambda m: m.GetNumHeavyAtoms())
    if not any(atom.GetAtomicNum() == 6 for atom in main_mol.GetAtoms()) or main_mol.GetNumHeavyAtoms() < 10:
        return None
    if rdMolDescriptors.CalcNumRings(main_mol) < 1:
        return None
    mw = Descriptors.MolWt(main_mol)
    return main_mol if (140.0 <= mw <= 850.0) else None

per_tez_root, out_root = Path("{PER_TEZ_DIR}"), Path("{OUTPUT_DIR}")
all_molecules, all_iupac_tables = [], []
master_sdf = Chem.SDWriter(str(out_root / "YOKTEZ_TOPLU_MOLEKULLER.sdf"))

for tez_dir in sorted(per_tez_root.iterdir()):
    if not tez_dir.is_dir():
        continue
    tez_tag = tez_dir.name
    tez_no = tez_tag.replace("TR-", "")
    tez_molecules, seen_inchikeys, mol_counter = [], set(), 1
    tez_sdf = Chem.SDWriter(str(tez_dir / f"{{tez_tag}}_molekuller.sdf"))

    def register_molecule(raw_smi, source_channel, original_label):
        global mol_counter
        if isinstance(raw_smi, list):
            raw_smi = raw_smi[0] if raw_smi else ""
        if not raw_smi or not isinstance(raw_smi, str) or str(original_label).strip().lower() in SOLVENT_KEYWORDS:
            return
        mol = Chem.MolFromSmiles(raw_smi)
        if mol is None:
            return
        clean_mol = is_drug_like_molecule(mol)
        if clean_mol is None:
            return
        ikey = inchi.MolToInchiKey(clean_mol)
        if ikey in SOLVENT_REAGENT_INCHIKEYS or ikey in seen_inchikeys:
            return
        seen_inchikeys.add(ikey)

        can_smi = Chem.MolToSmiles(clean_mol, canonical=True)
        mw = round(Descriptors.MolWt(clean_mol), 2)
        clogp = round(Descriptors.MolLogP(clean_mol), 2)
        hbd, hba = Lipinski.NumHDonors(clean_mol), Lipinski.NumHAcceptors(clean_mol)
        tpsa = round(rdMolDescriptors.CalcTPSA(clean_mol), 2)
        lipinski_ok = "Evet" if (mw <= 500 and clogp <= 5 and hbd <= 5 and hba <= 10) else "Hayir"

        mol_id = f"{{tez_tag}}-molecule{{mol_counter}}"
        mol_counter += 1
        clean_mol.SetProp("_Name", mol_id)
        clean_mol.SetProp("Molecule_ID", mol_id)
        tez_sdf.write(clean_mol)
        master_sdf.write(clean_mol)

        row = {{"Molekul_ID": mol_id, "Tez_No": tez_no, "Kaynak_Kanali": source_channel, "Orijinal_Etiket_veya_Ad": original_label, "Kanonik_SMILES": can_smi, "InChIKey": ikey, "Mol_Agirlik": mw, "cLogP": clogp, "HBD": hbd, "HBA": hba, "TPSA": tpsa, "Lipinski_Ro5_Uygun": lipinski_ok}}
        tez_molecules.append(row)
        all_molecules.append(row)

    iupac_file = tez_dir / ".step1_2_iupac.json"
    if iupac_file.exists():
        iupac_data = json.loads(iupac_file.read_text(encoding="utf-8"))
        pd.DataFrame(iupac_data).to_csv(tez_dir / f"{{tez_tag}}_IUPAC_Tablosu.csv", index=False, encoding="utf-8-sig")
        all_iupac_tables.extend(iupac_data)
        for rec in iupac_data:
            register_molecule(rec.get("smiles", ""), "IUPAC_TEXT", rec.get("raw_name", ""))
        for rec in iupac_data:
            if rec.get("opsin_smiles"):
                register_molecule(rec["opsin_smiles"], "1_IUPAC_OPSIN", rec["tespit_edilen_ham_isim"])

    molzip_file = tez_dir / ".step3_molzip.json"
    if molzip_file.exists():
        for rec in json.loads(molzip_file.read_text(encoding="utf-8")):
            register_molecule(rec.get("smiles"), "2_RGroup_RDKit_molzip", "R-Group Türevi")

    decimer_file = tez_dir / ".step4_decimer.json"
    if decimer_file.exists():
        for rec in json.loads(decimer_file.read_text(encoding="utf-8")):
            register_molecule(rec.get("decimer_smiles"), "3_Gorsel_DECIMER", rec.get("gorsel_dosya"))

    tez_sdf.close()
    pd.DataFrame(tez_molecules).to_csv(tez_dir / f"{{tez_tag}}_FINAL_MOLEKULLER.csv", index=False, encoding="utf-8-sig")

master_sdf.close()
df_all_mols, df_all_iupac = pd.DataFrame(all_molecules), pd.DataFrame(all_iupac_tables)
df_all_mols.to_csv(out_root / "YOKTEZ_TOPLU_MOLEKULLER.csv", index=False, encoding="utf-8-sig")
df_all_iupac.to_csv(out_root / "YOKTEZ_TOPLU_IUPAC_TABLOSU.csv", index=False, encoding="utf-8-sig")
with pd.ExcelWriter(out_root / "YOKTEZ_ANA_VERITABANI.xlsx", engine="openpyxl") as writer:
    df_all_mols.to_excel(writer, sheet_name="TR_Tez_Molekuller", index=False)
    df_all_iupac.to_excel(writer, sheet_name="Tespit_Edilen_IUPAC", index=False)
print(f"TAMAMLANDI: Toplam {{len(df_all_mols)}} benzersiz ILAC-BENZERI TR-TezNo-molecule# kaydi olusturuldu.")
"""
    print(run_in_env("chem_core", code))

if __name__ == "__main__":
    pdfs = sorted(INPUT_DIR.glob("*.pdf"))
    if not pdfs:
        print(f"UYARI: {INPUT_DIR} klasörüne YÖKTEZ PDF dosyalarını kopyalayın.")
    else:
        step1_2_iupac_and_opsin(pdfs)
        step5_assign_ids_and_export()
        step3_rgroup_molzip(pdfs)
        step5_assign_ids_and_export()
        step4_decimer_visual(pdfs)
        step5_assign_ids_and_export()
