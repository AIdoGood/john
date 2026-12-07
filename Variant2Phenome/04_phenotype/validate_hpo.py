#!/usr/bin/env python3
"""
Check every HPO ID and label in hpo_terms.tsv (or the built-in lexicon) against the official
ontology file, so no ID reaches a report unverified.

  Download hp.obo from https://github.com/obophenotype/human-phenotype-ontology/releases
  python validate_hpo.py hp.obo                         # checks the built-in example terms
  python validate_hpo.py hp.obo --lexicon lexicon.tsv   # checks your private lexicon
  python validate_hpo.py hp.obo --terms hpo_terms.tsv   # checks an output table

Reports: OK, LABEL MISMATCH (ID exists, name differs; shows the official name and synonyms),
OBSOLETE (shows replacement), or NOT FOUND.
"""
import argparse
import csv
import sys


def load_obo(path):
    terms, cur = {}, None
    for line in open(path, encoding="utf-8"):
        line = line.rstrip("\n")
        if line == "[Term]":
            cur = {"syn": []}
        elif line.startswith("[") and line.endswith("]"):
            cur = None
        elif cur is not None and line.startswith("id: HP:"):
            cur["id"] = line[4:]
            terms[cur["id"]] = cur
        elif cur is not None and line.startswith("name: "):
            cur["name"] = line[6:]
        elif cur is not None and line.startswith("synonym: "):
            cur["syn"].append(line.split('"')[1])
        elif cur is not None and line.startswith("is_obsolete: true"):
            cur["obsolete"] = True
        elif cur is not None and line.startswith("replaced_by: "):
            cur["replaced_by"] = line[13:]
        elif cur is not None and line.startswith("alt_id: "):
            terms[line[8:]] = cur
    return terms


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("obo")
    ap.add_argument("--terms", help="hpo_terms.tsv from hpo_extract.py")
    ap.add_argument("--lexicon", help="lexicon TSV to check (hpo_id, label, regex)")
    ap.add_argument("--out", help="write results as TSV (hpo_id, our_label, status, official_name)")
    a = ap.parse_args()
    terms = load_obo(a.obo)
    if a.terms:
        pairs = [(r["hpo_id"], r["label"]) for r in csv.DictReader(open(a.terms), delimiter="\t")]
    elif a.lexicon:
        from hpo_extract import load_lexicon
        pairs = [(i, l) for i, l, _ in load_lexicon(a.lexicon)]
    else:
        from hpo_extract import EXAMPLE_LEXICON
        pairs = [(i, l) for i, l, _ in EXAMPLE_LEXICON]
    bad, rows = 0, []
    for hid, label in pairs:
        if not hid:
            continue
        t = terms.get(hid)
        if not t:
            print(f"NOT FOUND       {hid}  {label}"); bad += 1; rows.append((hid, label, "NOT FOUND", ""))
        elif t.get("obsolete"):
            print(f"OBSOLETE        {hid}  {label}  -> replaced by {t.get('replaced_by', '?')}"); bad += 1
            rows.append((hid, label, "OBSOLETE", t.get("name", "")))
        elif label.lower() != t["name"].lower() and label.lower() not in (s.lower() for s in t["syn"]):
            print(f"LABEL MISMATCH  {hid}  ours: {label!r}  official: {t['name']!r}"); bad += 1
            rows.append((hid, label, "LABEL MISMATCH", t["name"]))
        else:
            print(f"OK              {hid}  {t['name']}"); rows.append((hid, label, "OK", t["name"]))
    print(f"\n{bad} problem(s)")
    if a.out:
        with open(a.out, "w") as fh:
            fh.write("hpo_id\tour_label\tstatus\tofficial_name\n")
            fh.writelines("\t".join(r) + "\n" for r in rows)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
