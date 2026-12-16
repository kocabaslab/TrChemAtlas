from concurrent.futures import ThreadPoolExecutor
import json, re, sys, unicodedata, urllib.request
from pathlib import Path
import fitz
from chemdataextractor.doc import Paragraph
from py2opsin import py2opsin

in_path, out_path = sys.argv.pop(1), sys.argv.pop(1)
items = json.loads(Path(in_path).read_text(encoding="utf-8"))
per_tez_root = Path(out_path)
TR_MAP = str.maketrans({"ı":"i","İ":"I","ğ":"g","Ğ":"G","ü":"u","Ü":"U","ş":"s","Ş":"S","ö":"o","Ö":"O","ç":"c","Ç":"C"})

KNOWN_EXCLUDE = re.compile(
    r"\b(?:genistein|guanosine|adenosine|triphosphate|diphosphate|monophosphate|ascorbate|ascorbic|"
    r"diethylstilbestrol|cholesterol|kolesterol|galactosamine|glucosamine|fenilalanin|phenylalanine|"
    r"alanin|glisin|lösin|izolösin|valin|prolin|serin|treonin|sistein|metiyonin|tirozin|triptofan|"
    r"histidin|lizin|arjinin|aspartik|glutamik|cumyl\s+hydroperoxide|hydroperoxide|maleic\s+anhydride|"
    r"maleik\s+anhidrit|ftalik\s+anhidrit|asetik\s+anhidrit|phenothiazine|fenotiyazin|"
    r"androstenedione|testosterone|progesterone|estradiol|estrogen|bilirubin|equilin|digoxigenin|"
    r"inositol|troglitazone|fluphenazine|loperamide|lanatoside|gossypol|monastrol|fulvestrant)\b", re.I)

BARE_SCAFFOLD = re.compile(r"^(?:chalcone|kalkon|coumarin|kumarin|indole|indol|quinoline|kinolin|quinazolinone|kinazolinon|2,3-dihydroquinazolinone|benzimidazole|benzimidazol|thiadiazole|tiyadiazol|oxadiazole|oksadiazol|triazole|triazol|thiazole|tiyazol|pyridine|piridin|piperazine|piperazin|piperidine|piperidin|morpholine|morfolin|ferrocene|ferrosen|dibenzo\[b,f\]azepine|azepine|benzodiazepine)$", re.I)
SYNTH_SEC = re.compile(r"(?:deneysel|materyal\s+ve\s+metot|sentez|bulgular|spektral|karakterizasyon|1h-?nmr|13c-?nmr|ft-?ir|hrms|verim\s*:)", re.I)
REF_SEC = re.compile(r"^\s*(?:kaynaklar|kaynakça|references|bibliography)\b", re.I | re.M)
REAGENT_CTX = re.compile(r"(?:ilave\s+edildi|eklendi|damlatıldı|çözüldü|varlığında|katalizörlüğünde|satın\s+alındı|temin\s+edildi)", re.I)
PRODUCT_CTX = re.compile(r"(?:sentezi|elde\s+edildi|verim|e\.n\.|erime\s+noktası|1h-?nmr|13c-?nmr|ft-?ir|hrms|\(\d+[a-z]?\)|\([a-z]-?\d+\))", re.I)
COMPLEX_TR_IUPAC = re.compile(r"(?:\([RSrs0-9,+-]+\)-)?\d+(?:,\d+)*-[A-Za-zÇĞİÖŞÜçğıöşü0-9(),\-\[\]\x27]{10,}(?:ol|on|one|al|an|ane|en|ene|at|ate|asit|acid|amit|amide|amin|amine|etil|ethyl|metil|methyl|fenil|phenyl|triazol|triazole|tiyadiazol|thiadiazole|oksadiazol|oxadiazole|benzimidazol|benzimidazole|kinazolin|quinazolin|kumarin|coumarin|kalkon|chalcone|hidrazon|hydrazone|hidrazid|hydrazide|ester|eter|ether)(?:[ıiuü]n|[ıiuü]|e|a|den|dan)?\b", re.I)

RULES = [
    (r"\basid(?:i|in|e)?\b", "acid"), (r"\baldehid(?:i|in|e)?\b", "aldehyde"),
    (r"\baldehit(?:i|in|e)?\b", "aldehyde"), (r"\banilit(?:i|in|e)?\b", "anilide"),
    (r"\bamit(?:i|in|e)?\b", "amide"), (r"\bamin(?:i|in|e)?\b", "amine"),
    (r"\bkloro", "chloro"), (r"\bbromo", "bromo"), (r"\bfloro", "fluoro"),
    (r"\biyodo", "iodo"), (r"\bmetil", "methyl"), (r"\betil", "ethyl"),
    (r"\bpropil", "propyl"), (r"\bbütil", "butyl"), (r"\bfenol\b", "phenol"),
    (r"\bfenil", "phenyl"), (r"\bbenzil", "benzyl"), (r"\bmetoksi", "methoxy"),
    (r"\betoksi", "ethoxy"), (r"\bhidroksi", "hydroxy"), (r"\bsiyano", "cyano"),
    (r"\basetil", "acetyl"), (r"\bbenzoil", "benzoyl"), (r"\bferrosen", "ferrocene"),
    (r"\btiyadiazol", "thiadiazole"), (r"\boksadiazol", "oxadiazole"),
    (r"\bbenzimidazol", "benzimidazole"), (r"\bimidazol", "imidazole"),
    (r"\btriazol", "triazole"), (r"\btiyazol", "thiazole"), (r"\boksazol", "oxazole"),
    (r"\bpiridin", "pyridine"), (r"\bpirimidin", "pyrimidine"), (r"\bpiperazin", "piperazine"),
    (r"\bpiperidin", "piperidine"), (r"\bmorfolin", "morpholine"), (r"\bkinolin", "quinoline"),
    (r"\bindol", "indole"), (r"\bkumarin", "coumarin"), (r"\bkalkon", "chalcone"),
    (r"\bhidrazon", "hydrazone"), (r"\bhidrazid", "hydrazide"), (r"\bsülfon", "sulfone"),
    (r"\btiyo", "thio"), (r"\bsiklo", "cyclo"), (r"\bester\b", "ester"), (r"\beter\b", "ether"),
]

def quick_norm(name: str) -> str:
    s = unicodedata.normalize("NFC", name.strip())
    s = re.sub(r"[\u2010\u2011\u2012\u2013\u2014\u2212]", "-", s)
    s = re.sub(r"[\u02c8\u02b9\u2032\u2018\u2019]", "\x27", s)
    s = s.replace("α-", "alpha-").replace("β-", "beta-").replace("γ-", "gamma-").replace("δ-", "delta-")
    s = re.sub(r"\s+", " ", s).strip()
    s = re.sub(r"-\s+", "-", s)
    s = re.sub(r"\s+-(?=[0-9A-Za-z(])", "-", s)
    for pat, repl in RULES:
        s = re.sub(pat, repl, s, flags=re.I)
    s = re.sub(r"(?<=-)(\d+-)?il(?=[)\s,-]|$)", r"\1yl", s, flags=re.I)
    s = re.sub(r"(?<=\))il(?=[)\s,-]|$)", "yl", s, flags=re.I)
    return s.translate(TR_MAP).replace("\u0307", "").strip()

def ask_ai(raw_name: str, context: str) -> str:
    p = (
        "You are a medicinal chemistry curator. Decide if this chemical name in the Turkish thesis context is a NEWLY SYNTHESIZED target/intermediate compound (not a commercial starting reagent, solvent, or natural biomolecule). "
        "If it IS a newly synthesized compound, output ONLY its clean English IUPAC name. If it is a commercial reagent or natural product, output ONLY: SKIP\n"
        f"Context: {context[:260]}\nChemical: {raw_name}\nAnswer:"
    )
    data = json.dumps({"model": "qwen2.5:3b", "prompt": p, "stream": False, "options": {"temperature": 0.0}}).encode("utf-8")
    req = urllib.request.Request("http://127.0.0.1:11434/api/generate", data=data, headers={"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=20) as r:
            out = (json.loads(r.read().decode("utf-8")).get("response", "").splitlines() or [""]).pop(0).strip(" `\".")
            if "SKIP" in out.upper():
                return "SKIP"
            if out.lower().endswith(("thiazol", "oxazol", "imidazol", "triazol", "pyrrol", "indol", "quinolin", "pyridin")):
                out += "e"
            return out
    except Exception:
        return ""

def p_ops(res):
    if isinstance(res, list):
        v = (res or [""]).pop(0)
        return v if isinstance(v, str) else ""
    return res if isinstance(res, str) else ""

def process_one_thesis(item):
        pdf_path, tez_no = Path(item["path"]), item["tez_no"]
        tez_dir = per_tez_root / f"TR-{tez_no}"
        tez_dir.mkdir(parents=True, exist_ok=True)
        cf = tez_dir / ".step1_2_iupac.json"
        if cf.exists():
            return
        recs, seen, ai_n = [], set(), 0
        doc = fitz.open(str(pdf_path))
        total_pg = len(doc)
        start_pg = max(1, int(total_pg * 0.20))
        for pno in range(start_pg, total_pg):
            txt = unicodedata.normalize("NFC", doc[pno].get_text("text") or "")
            txt = re.sub(r"([A-Za-z0-9\)\]\-,])-\s*\n\s*([A-Za-z0-9\(\[])", r"\1-\2", txt)
            if REF_SEC.search(txt):
                break
            if not SYNTH_SEC.search(txt):
                continue
            for para in re.split(r"\n{2,}|(?<=[.!?])\s+(?=[A-ZÇĞİÖŞÜ0-9])", txt):
                para = re.sub(r"\s+", " ", para).strip()
                if len(para) < 15 or len(para) > 500:
                    continue
                cands = [m.group(0) for m in COMPLEX_TR_IUPAC.finditer(para)]
                try:
                    cands.extend([c.text for c in Paragraph(para).cems])
                except Exception:
                    pass
                for raw_c in cands:
                    rn = re.sub(r"\s+", " ", raw_c.strip()).strip(".,;:")
                    if len(rn) < 12 or not re.search(r"\d", rn) or KNOWN_EXCLUDE.search(rn) or BARE_SCAFFOLD.search(rn):
                        continue
                    if rn.count("(") != rn.count(")") or rn.lower() in seen:
                        continue
                    if REAGENT_CTX.search(para) and not PRODUCT_CTX.search(para):
                        continue
                    seen.add(rn.lower())
                    nn = quick_norm(rn)
                    smi = p_ops(py2opsin(chemical_name=nn, output_format="SMILES"))
                    if not smi and ai_n < 80:
                        an = ask_ai(rn, para)
                        ai_n += 1
                        if an == "SKIP":
                            continue
                        if an and len(an) >= 8:
                            smi = p_ops(py2opsin(chemical_name=an, output_format="SMILES"))
                            if smi:
                                nn = an
                    if smi:
                        recs.append({"tez_no": tez_no, "source": "IUPAC_TEXT", "raw_name": rn, "norm_name": nn, "smiles": smi})
        cf.write_text(json.dumps(recs, ensure_ascii=False, indent=2), encoding="utf-8")
        print(f"  [HIBRIT YENI SENTEZ IUPAC] TR-{tez_no} -> {len(recs)} ozgun sentez SMILES bulundu (AI: {ai_n}).", flush=True)

with ThreadPoolExecutor(max_workers=6) as pool:
    list(pool.map(process_one_thesis, items))
