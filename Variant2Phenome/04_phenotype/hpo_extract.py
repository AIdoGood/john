#!/usr/bin/env python3
"""
Turn OCR'd clinical records into Human Phenotype Ontology (HPO) terms, citing the page each
term came from and flagging uncertain mentions.

Input:  a folder of per-page text files named p-001.txt, p-002.txt ... (see ocr_records.sh)
Output: mentions.tsv (one row per mention: term, page, snippet, flags)
        hpo_terms.tsv (one row per term: pages cited, evidence types, flags)

Flags per mention:
  negated     - "no", "negative for", "denies", "ruled out"... before the term in the same sentence
  family      - the sentence is about a relative (excluded from the patient's terms)
  historical  - "formerly", "as a baby", "history of", "used to"...
  uncertain   - "possible", "borderline", "suggests", "mild", "unclear", "?"...
  source      - patient-written / clinician / lab / genetic-report-indication (from --page-types)

HPO IDs: every lexicon entry carries a verification status. Run validate_hpo.py against the
current hp.obo before using the IDs clinically; entries with id "" have no confident match.
This is pattern matching, not understanding: a person must review hpo_terms.tsv.
"""
import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

# (HPO id, official HPO name, id_status, regex). Generic clinical vocabulary; IDs and names were checked
# against hp.obo with validate_hpo.py. Extend the list for your own case and re-run validate_hpo.py.
LEXICON = [
    ("HP:0001508", "Failure to thrive", "hp.obo-validated", r"failure to thrive|\bFTT\b|failure to gain weight|inability to gain weight|unable to gain weight|poor weight gain"),
    ("HP:0001824", "Weight loss", "hp.obo-validated", r"weight loss|lost weight"),
    ("HP:0004325", "Decreased body weight", "hp.obo-validated", r"low (body )?weight|underweight|undernourished"),
    ("HP:0002039", "Anorexia", "hp.obo-validated", r"anorexia|low appetite|poor appetite|decreased appetite"),
    ("HP:0011968", "Feeding difficulties", "hp.obo-validated", r"feeding difficult|picky eater|eating problems|refus\w* to eat"),
    ("HP:0002013", "Vomiting", "hp.obo-validated", r"vomit"),
    ("HP:0002018", "Nausea", "hp.obo-validated", r"nausea|nauseous|nauseated|queas"),
    ("HP:0002027", "Abdominal pain", "hp.obo-validated", r"abdominal pain|stomach ?aches?|abdominal discomfort"),
    ("HP:0002578", "Gastroparesis", "hp.obo-validated", r"gastroparesis|delayed gastric emptying|retained (solid )?food"),
    ("HP:0002579", "Gastrointestinal dysmotility", "hp.obo-validated", r"dysmotility|motility disturbance|abnormal (small bowel |intestinal )?motility"),
    ("HP:0002020", "Gastroesophageal reflux", "hp.obo-validated", r"\bGERD\b|gastroesophageal reflux|\breflux\b"),
    ("HP:0002015", "Dysphagia", "hp.obo-validated", r"dysphagia"),
    ("HP:0002588", "Duodenal ulcer", "hp.obo-validated", r"duodenal ulcer"),
    ("HP:0005263", "Gastritis", "hp.obo-validated", r"gastritis"),
    ("HP:0002014", "Diarrhea", "hp.obo-validated", r"diarrh|loose stools"),
    ("HP:0002019", "Constipation", "hp.obo-validated", r"constipation"),
    ("HP:0012378", "Fatigue", "hp.obo-validated", r"fatigue|tired"),
    ("HP:0001254", "Lethargy", "hp.obo-validated", r"letharg"),
    ("HP:0001262", "Excessive daytime somnolence", "hp.obo-validated", r"excessive (daytime )?sleepiness|somnolence"),
    ("HP:0100785", "Insomnia", "hp.obo-validated", r"insomnia"),
    ("HP:0001324", "Muscle weakness", "hp.obo-validated", r"muscle weakness|positive for weakness|generali[sz]ed weakness"),
    ("HP:0003199", "Decreased muscle mass", "hp.obo-validated", r"decreased muscle mass|muscle wasting|loss of muscle mass"),
    ("HP:0003326", "Myalgia", "hp.obo-validated", r"myalgia|muscle aches?|muscle pain"),
    ("HP:0002829", "Arthralgia", "hp.obo-validated", r"arthralgia|joint pain"),
    ("HP:0001382", "Joint hypermobility", "hp.obo-validated", r"hypermobil"),
    ("HP:0003394", "Muscle spasm", "hp.obo-validated", r"muscle spasm"),
    ("HP:0003419", "Low back pain", "hp.obo-validated", r"low back pain|lower back pain|\bback pain"),
    ("HP:0008419", "Intervertebral disk degeneration", "hp.obo-validated", r"dis[ck] (degeneration|desiccation)|degenerative dis[ck]"),
    ("HP:0000739", "Anxiety", "hp.obo-validated", r"anxi"),
    ("HP:0000716", "Depression", "hp.obo-validated", r"depress"),
    ("HP:0007018", "Attention deficit hyperactivity disorder", "hp.obo-validated", r"\bADHD\b|attention deficit"),
    ("HP:0000722", "Compulsive behaviors", "hp.obo-validated", r"\bOCD\b|obsessive|compulsive"),
    ("HP:0000752", "Hyperactivity", "hp.obo-validated", r"hyperactiv"),
    ("HP:0000975", "Hyperhidrosis", "hp.obo-validated", r"hyperhidrosis|diaphoresis|excessive sweating"),
    ("HP:0001649", "Tachycardia", "hp.obo-validated", r"tachycardia"),
    ("HP:0001337", "Tremor", "hp.obo-validated", r"tremor|tremulous"),
    ("HP:0005968", "Temperature instability", "hp.obo-validated", r"temperature instability"),
    ("HP:0100515", "Pollakisuria", "hp.obo-validated", r"pollakisuria|frequent urination|urinary frequency"),
    ("HP:0000012", "Urinary urgency", "hp.obo-validated", r"urinary urgency"),
    ("HP:0000016", "Urinary retention", "hp.obo-validated", r"urinary retention"),
    ("", "Urinary hesitancy (no HPO ID assigned)", "none", r"urinary hesitancy|difficulty (initiating|starting) urination"),
    ("HP:0000802", "Impotence", "hp.obo-validated", r"erectile dysfunction|impotence"),
    ("HP:0002719", "Recurrent infections", "hp.obo-validated", r"recurrent infections|frequent infections"),
    ("HP:0200043", "Verrucae", "hp.obo-validated", r"\bwarts?\b|verruca"),
    ("HP:0002841", "Recurrent fungal infections", "hp.obo-validated", r"recurrent fungal|fungal infections"),
    ("HP:0000403", "Recurrent otitis media", "hp.obo-validated", r"recurrent otitis|ear infections"),
    ("HP:0001882", "Decreased total leukocyte count", "hp.obo-validated", r"leukopenia|low (WBC|white (blood )?cell count)"),
    ("HP:0001875", "Decreased total neutrophil count", "hp.obo-validated", r"neutropenia|low neutrophil"),
    ("HP:0003124", "Hypercholesterolemia", "hp.obo-validated", r"hypercholesterol|elevated cholesterol|high cholesterol"),
    ("HP:0011227", "Elevated circulating C-reactive protein concentration", "hp.obo-validated", r"elevated CRP|high CRP|elevated C-reactive"),
    ("HP:0003648", "Lacticaciduria", "hp.obo-validated", r"lactic aciduria|lacticaciduria|elevated urin\w* lactate"),
    ("HP:0100512", "Decreased circulating vitamin D concentration", "hp.obo-validated", r"vitamin D deficiency|low vitamin D"),
    ("HP:0004322", "Short stature", "hp.obo-validated", r"short stature"),
    ("HP:0001510", "Growth delay", "hp.obo-validated", r"growth delay|growth deceleration|deceleration of growth|constitutional delay"),
    ("HP:0002750", "Delayed skeletal maturation", "hp.obo-validated", r"delayed bone age|bone age .{0,20}delayed"),
    ("HP:0001270", "Motor delay", "hp.obo-validated", r"motor delay|delayed walking"),
    ("", "Developmental dyspraxia (no HPO ID assigned)", "none", r"dyspraxia"),
    ("HP:0002315", "Headache", "hp.obo-validated", r"headache"),
    ("HP:0100749", "Chest pain", "hp.obo-validated", r"chest pain"),
    ("HP:0000107", "Renal cyst", "hp.obo-validated", r"renal cyst|kidney cyst"),
    ("HP:0004482", "Relative macrocephaly", "hp.obo-validated", r"relative macrocephaly"),
    ("", "Visceral hypersensitivity (no HPO ID assigned)", "none", r"visceral hypersensitivity"),
]

NEG = re.compile(r"\b(no|not|negative for|denies|without|ruled out|rule out|r/o|absence of|normal)\b", re.I)
POS = re.compile(r"positive for|including", re.I)
FAMILY = re.compile(r"\[FAMILY\]|\b(brother|mother|father|uncle|aunt|grandmother|grandfather|cousin|mom'?s side|dad'?s side|family history|maternal|paternal)\b", re.I)
HIST = re.compile(r"\b(formerly|used to|as a baby|as an infant|infant|toddler|history of|h/o|in the past|previously|childhood|at age|years? ago|age \d)\b", re.I)
# sentences describing a disease or other patients, not this patient
GENERIC = re.compile(r"patients with|have been found with|can present with|may present with|is associated with|are associated with|characterized by|caused by|subjects suffer|\bsymptoms of\b|in patients|is an autosomal|disorder that", re.I)
UNC = re.compile(r"\b(possible|possibly|suggest\w*|borderline|mild(ly)?|unclear|uncertain|may|might|probabl\w*|putative|presum\w*|consistent with|marginal|reportedly|per patient|patient reports|feels)\b|\?", re.I)


FAMILY_HEAD = re.compile(r"^\s*(FAMILY HISTORY|Family History)\b")
OTHER_HEAD = re.compile(r"^\s*([A-Z][A-Z /&']{3,}:?\s*$|PLACES I HAVE|Social History|Review of Systems|Physical Exam|Past (Medical|Surgical)|Allergies|Current Medications|Assessment|Developmental History)")


def mark_family_sections(text):
    """Prefix lines inside a family-history section with [FAMILY] so they are never
    attributed to the patient, even when a sentence names no relative."""
    out, in_fam = [], False
    for line in text.splitlines():
        if FAMILY_HEAD.search(line):
            in_fam = True
        elif in_fam and OTHER_HEAD.search(line) and not FAMILY_HEAD.search(line):
            in_fam = False
        # keep each family line as one sentence so later fragments ("Very low weight.") keep the tag
        out.append(("[FAMILY] " + line.replace(". ", ", ")) if in_fam and line.strip() else line)
    return "\n".join(out)


def sentences(text):
    text = mark_family_sections(text)
    text = re.sub(r"-\n", "", text)
    text = re.sub(r"\s*\n\s*", " ", text)
    return re.split(r"(?<=[.;!])\s+|\s+-(?=[A-Z])", text)


def page_type(n, spec):
    for rng, label in spec:
        if rng[0] <= n <= rng[1]:
            return label
    return "clinician/lab"


def parse_types(s):
    out = []
    for part in (s or "").split(","):
        if ":" in part:
            r, lab = part.split(":", 1)
            a, _, b = r.partition("-")
            out.append(((int(a), int(b or a)), lab))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("txt_dir", type=Path)
    ap.add_argument("--doc", default="records", help="document name used in citations")
    ap.add_argument("--page-types", default="", help='e.g. "1-2:patient-written,10-20:genetic-report,30-60:lab"')
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    types = parse_types(a.page_types)
    lex = [(i, l, s, re.compile(p, re.I)) for i, l, s, p in LEXICON]

    mentions = []
    for f in sorted(a.txt_dir.glob("p-*.txt")):
        n = int(re.search(r"(\d+)", f.stem).group(1))
        for sent in sentences(f.read_text(encoding="utf-8", errors="replace")):
            for hid, label, status, rx in lex:
                m = rx.search(sent)
                if not m:
                    continue
                before = sent[: m.start()]
                neg_m = list(NEG.finditer(before))
                negated = bool(neg_m) and not POS.search(before[neg_m[-1].end():]) and len(before) - neg_m[-1].end() < 60
                mentions.append(dict(
                    hpo_id=hid, label=label, id_status=status, doc=a.doc, page=n,
                    source=page_type(n, types),
                    negated=negated, family=bool(FAMILY.search(sent)), generic=bool(GENERIC.search(sent)),
                    historical=bool(HIST.search(sent)), uncertain=bool(UNC.search(sent)),
                    snippet=sent.strip()[:220]))

    cols = ["label", "hpo_id", "id_status", "doc", "page", "source", "negated", "family", "generic", "historical", "uncertain", "snippet"]
    with open(a.out / "mentions.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(mentions)

    agg = defaultdict(lambda: dict(pages=set(), sources=set(), n=0, neg=0, unc=0, hist=0))
    for m in mentions:
        if m["family"] or m["generic"]:
            continue
        k = (m["label"], m["hpo_id"], m["id_status"])
        g = agg[k]
        g["n"] += 1
        if m["negated"]:
            g["neg"] += 1
            continue
        g["pages"].add(m["page"])
        g["sources"].add(m["source"])
        g["unc"] += m["uncertain"]
        g["hist"] += m["historical"]
    rows = []
    for (label, hid, status), g in agg.items():
        flags = []
        if not g["pages"]:
            flags.append("only negated mentions")
        if g["sources"] == {"patient-written"}:
            flags.append("patient-reported only")
        if g["pages"] and g["unc"] >= max(1, (g["n"] - g["neg"]) / 2):
            flags.append("mostly uncertain wording")
        if g["hist"] and g["hist"] >= (g["n"] - g["neg"]):
            flags.append("historical")
        if g["neg"]:
            flags.append(f"{g['neg']} negated mention(s)")
        if status != "hp.obo-validated":
            flags.append("HPO ID needs validation" if hid else "no HPO ID")
        rows.append(dict(label=label, hpo_id=hid, id_status=status, n_pages=len(g["pages"]),
                         pages=",".join(map(str, sorted(g["pages"]))), sources="; ".join(sorted(g["sources"])),
                         flags="; ".join(flags)))
    rows.sort(key=lambda r: (-r["n_pages"], r["label"]))
    with open(a.out / "hpo_terms.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0].keys()) if rows else ["label"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{len(mentions)} mentions, {len(rows)} terms -> {a.out}")


if __name__ == "__main__":
    main()
