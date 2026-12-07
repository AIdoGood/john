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

HPO IDs come from the lexicon TSV (see load_lexicon). Run validate_hpo.py against the current hp.obo
before using the IDs clinically; entries with an empty id have no confident match.
This is pattern matching, not understanding: a person must review hpo_terms.tsv.
"""
import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

# The term list is loaded from a TSV (hpo_id, label, regex), so a lexicon tuned on a patient's records
# never has to live in the repository. Put yours in lexicon.tsv (git-ignored) or pass --lexicon.
# Without one, these generic examples are used so the script runs out of the box.
EXAMPLE_LEXICON = [
    ("HP:0001250", "Seizure", r"seizures?|convulsions?"),
    ("HP:0001945", "Fever", r"fever|febrile|pyrexia"),
    ("HP:0012735", "Cough", r"cough"),
    ("HP:0000988", "Skin rash", r"\brash"),
    ("HP:0002315", "Headache", r"headache"),
]


def load_lexicon(path):
    """Read hpo_id <tab> label <tab> regex. Lines starting with # and the header are skipped."""
    rows = []
    for line in open(path, encoding="utf-8"):
        if not line.strip() or line.startswith("#") or line.startswith("hpo_id\t"):
            continue
        hid, label, rx = line.rstrip("\n").split("\t")[:3]
        rows.append((hid.strip(), label.strip(), rx))
    return rows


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
    ap.add_argument("--lexicon", type=Path, default=Path(__file__).with_name("lexicon.tsv"),
                    help="TSV of hpo_id, label, regex (default: lexicon.tsv next to this script, git-ignored)")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    types = parse_types(a.page_types)
    if a.lexicon.exists():
        terms = load_lexicon(a.lexicon)
        print(f"lexicon: {a.lexicon} ({len(terms)} terms)")
    else:
        terms = EXAMPLE_LEXICON
        print(f"lexicon: {len(terms)} built-in example terms (no {a.lexicon.name} found)")
    lex = [(i, l, "check with validate_hpo.py" if i else "none", re.compile(p, re.I)) for i, l, p in terms]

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
        if not hid:
            flags.append("no HPO ID")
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
