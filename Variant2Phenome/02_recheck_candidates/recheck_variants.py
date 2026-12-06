#!/usr/bin/env python3
"""
Re-check the 2019 Undiagnosed-1 candidate variants against current databases.

For each candidate (rsID, HGVS, or GRCh38 chrom-pos-ref-alt) it pulls:
  - Ensembl VEP (GRCh38, current release): MANE transcript, HGVSc/HGVSp,
    consequence, and where available CADD, REVEL, AlphaMissense, SpliceAI
  - ClinVar (NCBI E-utilities): current germline classification, review
    status, conditions, last evaluated date
  - gnomAD v4 (GraphQL API): exome/genome allele counts, frequency, homozygotes

and flags what changed since 2019 (too common for a rare disease, now
benign/likely benign, now pathogenic, no MANE transcript hit, etc.).

Usage:
  cp candidates.example.tsv candidates.tsv   # edit: add every 2019 candidate
  python recheck_variants.py candidates.tsv
  # optional: export NCBI_API_KEY=... for faster ClinVar queries

Output (git-ignored): ../results/recheck_<date>.tsv and .md
Uses only public databases; no patient data is read.
"""
import argparse
import csv
import datetime as dt
import json
import os
import re
import sys
import time
from pathlib import Path

try:
    import requests
except ImportError:
    sys.exit("pip install requests")

ENSEMBL = "https://rest.ensembl.org"
BUILD = "GRCh38"  # set by --build; GRCh37 uses grch37.rest.ensembl.org and gnomAD v2.1
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
GNOMAD = "https://gnomad.broadinstitute.org/api"
NCBI_KEY = os.environ.get("NCBI_API_KEY")
S = requests.Session()
S.headers.update({"User-Agent": "AIdoGood-john-recheck/1.0"})

RARE_AF_DOMINANT = 1e-4     # flag thresholds; adjust in the report if you disagree
RARE_AF_RECESSIVE = 1e-2


def get(url, params=None, headers=None, tries=4, sleep=0.12):
    for i in range(tries):
        r = S.get(url, params=params, headers=headers or {}, timeout=60)
        if r.status_code == 429:
            time.sleep(float(r.headers.get("Retry-After", 2 ** i)))
            continue
        time.sleep(sleep)
        return r
    return r


# ---------------- Ensembl VEP ----------------
PLUGINS = {"CADD": 1, "REVEL": 1, "AlphaMissense": 1, "SpliceAI": 1}


def vep(identifier):
    """Return the list of VEP results for an rsID, HGVS string, or chr-pos-ref-alt."""
    hdr = {"Content-Type": "application/json"}
    base = {"mane": 1, "canonical": 1, "hgvs": 1, "numbers": 1}
    m = re.match(r"^(?:chr)?([\dXYM]+)[-:_](\d+)[-:_]([ACGTN]+)[-:_>/]([ACGTN]+)$", identifier, re.I)
    if identifier.lower().startswith("rs"):
        url = f"{ENSEMBL}/vep/human/id/{identifier}"
    elif m:
        chrom, pos, ref, alt = m.groups()
        pos = int(pos)
        # VEP region syntax: insertions are end=start-1 with ref "-"
        if len(ref) == 1 and len(alt) == 1:
            url = f"{ENSEMBL}/vep/human/region/{chrom}:{pos}-{pos}/{alt}"
        else:
            # normalise to VCF-style by trimming the shared first base
            if ref[0] == alt[0]:
                ref, alt, pos = ref[1:], alt[1:], pos + 1
            end = pos + len(ref) - 1 if ref else pos - 1
            url = f"{ENSEMBL}/vep/human/region/{chrom}:{pos}-{end}/{alt or '-'}"
    else:
        url = f"{ENSEMBL}/vep/human/hgvs/{requests.utils.quote(identifier, safe='')}"
    r = get(url, params={**base, **PLUGINS}, headers=hdr)
    if r.status_code == 400:  # a plugin may be unavailable; retry plain
        r = get(url, params=base, headers=hdr)
    if not r.ok:
        return None, f"VEP {r.status_code}: {r.text[:150]}"
    return r.json(), None


def pick_tx(res, gene=None, alt=None):
    """Prefer transcripts of the gene named in the input and for this alt allele, then MANE, canonical."""
    tcs = res.get("transcript_consequences", []) or []
    if alt:
        same = [t for t in tcs if t.get("variant_allele") in (alt, alt[1:] or "-")]
        tcs = same or tcs
    if gene:
        mine = [t for t in tcs if (t.get("gene_symbol") or "").upper() == gene.upper()]
        if mine:
            tcs = mine
        elif tcs:
            return tcs[0], "OTHER GENE (input gene not annotated here)"
    for key in ("mane_select", "canonical"):
        hits = [t for t in tcs if t.get(key)]
        if hits:
            return hits[0], key
    return (tcs[0], "first") if tcs else ({}, "none")


def spliceai_max(tx):
    sa = tx.get("spliceai")
    if isinstance(sa, list):
        sa = sa[0] if sa else {}
    scores = [v for k, v in (sa or {}).items() if k.startswith("DS_") and isinstance(v, (int, float))]
    return max(scores) if scores else ""


def vep_alleles(res):
    """Yield (chrom, pos, ref, alt) in VCF style for gnomAD lookup."""
    chrom = res.get("seq_region_name")
    start, end = res.get("start"), res.get("end")
    alleles = (res.get("allele_string") or "").split("/")
    if len(alleles) < 2:
        return
    ref, alts = alleles[0], alleles[1:]
    for alt in alts:
        if ref != "-" and alt != "-" and len(ref) == len(alt) == 1:
            yield chrom, start, ref, alt
        else:
            # indel: gnomAD uses VCF style with an anchor base; fetch it
            anchor_pos = start - 1
            seq = get(f"{ENSEMBL}/sequence/region/human/{chrom}:{anchor_pos}..{anchor_pos}:1",
                      headers={"Content-Type": "text/plain"})
            base = seq.text.strip() if seq.ok else "N"
            r = base + (ref if ref != "-" else "")
            a = base + (alt if alt != "-" else "")
            yield chrom, anchor_pos, r, a


# ---------------- ClinVar ----------------
def clinvar_ids_by_position(chrom, pos, ref, alt):
    """ClinVar variation IDs for an exact allele, via MyVariant.info (hg19 or hg38 HGVS)."""
    if len(ref) == len(alt) == 1:
        h = f"chr{chrom}:g.{pos}{ref}>{alt}"
    elif len(alt) == 1 and ref[0] == alt[0]:
        d = ref[1:]
        h = f"chr{chrom}:g.{pos + 1}del" if len(d) == 1 else f"chr{chrom}:g.{pos + 1}_{pos + len(d)}del"
    else:
        return None, "position lookup supports SNVs and simple deletions only"
    asm = "hg19" if BUILD == "GRCh37" else "hg38"
    r = get(f"https://myvariant.info/v1/variant/{requests.utils.quote(h, safe='')}",
            params={"fields": "clinvar.variant_id", "assembly": asm}, sleep=0.2)
    if r.status_code == 404:
        return [], None
    if not r.ok:
        return None, f"MyVariant {r.status_code}"
    js = r.json()
    js = js[0] if isinstance(js, list) and js else js
    cv = (js or {}).get("clinvar") or {}
    cv = cv[0] if isinstance(cv, list) and cv else cv
    vid = cv.get("variant_id") if isinstance(cv, dict) else None
    return ([str(vid)] if vid else []), None


def clinvar_summaries(ids):
    if not ids:
        return []
    p = {"db": "clinvar", "id": ",".join(ids), "retmode": "json"}
    if NCBI_KEY: p["api_key"] = NCBI_KEY
    r = get(f"{EUTILS}/esummary.fcgi", params=p, sleep=0.12 if NCBI_KEY else 0.4)
    if not r.ok:
        return [{"error": f"esummary {r.status_code}"}]
    res = r.json().get("result", {})
    out = []
    for uid in res.get("uids", []):
        d = res[uid]
        gc = d.get("germline_classification") or d.get("clinical_significance") or {}
        traits = gc.get("trait_set") or d.get("trait_set") or []
        out.append({"vcv": d.get("accession", uid), "title": d.get("title", ""),
                    "classification": gc.get("description", ""), "review_status": gc.get("review_status", ""),
                    "last_evaluated": gc.get("last_evaluated", ""),
                    "conditions": "; ".join(t.get("trait_name", "") for t in traits)[:200]})
    return out


def pick_clinvar(records, hgvsc):
    """Among ClinVar records for an rsID, keep the one for this allele (matched on the c. change)."""
    recs = [c for c in records if "error" not in c]
    if not recs:
        return {}, "none"
    cdot = hgvsc.split(":", 1)[-1] if hgvsc else ""
    if cdot:
        hit = [c for c in recs if cdot in c.get("title", "")]
        if hit:
            return hit[0], "allele-matched"
    if len(recs) == 1:
        return recs[0], "rsID-level (allele not confirmed)" if cdot else "rsID-level"
    return recs[0], f"rsID-level, {len(recs)} records (allele not confirmed)"


def clinvar(rsid=None, hgvs=None, gene=None):
    term = None
    if rsid:
        term = f"{rsid}[Variant ID] OR {rsid}"
    elif hgvs:
        term = f"\"{hgvs}\"" + (f" AND {gene}[gene]" if gene else "")
    if not term:
        return []
    p = {"db": "clinvar", "term": term, "retmode": "json", "retmax": 20}
    if NCBI_KEY: p["api_key"] = NCBI_KEY
    r = get(f"{EUTILS}/esearch.fcgi", params=p, sleep=0.12 if NCBI_KEY else 0.4)
    if not r.ok:
        return [{"error": f"esearch {r.status_code}"}]
    ids = r.json().get("esearchresult", {}).get("idlist", [])
    if not ids:
        return []
    p = {"db": "clinvar", "id": ",".join(ids), "retmode": "json"}
    if NCBI_KEY: p["api_key"] = NCBI_KEY
    r = get(f"{EUTILS}/esummary.fcgi", params=p, sleep=0.12 if NCBI_KEY else 0.4)
    if not r.ok:
        return [{"error": f"esummary {r.status_code}"}]
    res = r.json().get("result", {})
    out = []
    for uid in res.get("uids", []):
        d = res[uid]
        gc = d.get("germline_classification") or d.get("clinical_significance") or {}
        traits = gc.get("trait_set") or d.get("trait_set") or []
        out.append({
            "vcv": d.get("accession", uid),
            "title": d.get("title", ""),
            "classification": gc.get("description", ""),
            "review_status": gc.get("review_status", ""),
            "last_evaluated": gc.get("last_evaluated", ""),
            "conditions": "; ".join(t.get("trait_name", "") for t in traits)[:200],
        })
    return out


# ---------------- gnomAD ----------------
GQL_FULL = """query($id: String!, $ds: DatasetId!) {
  variant(variantId: $id, dataset: $ds) {
    variant_id rsids
    exome  { ac an homozygote_count filters }
    genome { ac an homozygote_count filters }
  }
}"""
GQL_MIN = """query($id: String!, $ds: DatasetId!) {
  variant(variantId: $id, dataset: $ds) { variant_id exome { ac an } genome { ac an } }
}"""


def gnomad(chrom, pos, ref, alt, dataset=None):
    dataset = dataset or ("gnomad_r2_1" if BUILD == "GRCh37" else "gnomad_r4")
    vid = f"{chrom}-{pos}-{ref}-{alt}"
    for q in (GQL_FULL, GQL_MIN):
        r = S.post(GNOMAD, json={"query": q, "variables": {"id": vid, "ds": dataset}}, timeout=60)
        time.sleep(0.5)  # gnomAD rate-limits aggressively
        if not r.ok:
            continue
        js = r.json()
        errs = js.get("errors") or []
        if errs and any("not found" in e.get("message", "").lower() for e in errs):
            return {"variant_id": vid, "found": False}
        v = (js.get("data") or {}).get("variant")
        if v:
            ac = sum((v.get(k) or {}).get("ac", 0) or 0 for k in ("exome", "genome"))
            an = sum((v.get(k) or {}).get("an", 0) or 0 for k in ("exome", "genome"))
            hom = sum((v.get(k) or {}).get("homozygote_count", 0) or 0 for k in ("exome", "genome"))
            filt = ",".join(sorted({f for k in ("exome", "genome") for f in ((v.get(k) or {}).get("filters") or [])}))
            return {"variant_id": vid, "found": True, "ac": ac, "an": an,
                    "af": (ac / an) if an else None, "hom": hom, "filters": filt}
    return {"variant_id": vid, "found": None, "error": f"gnomAD {r.status_code}"}


# ---------------- flags ----------------
def flags(row):
    f = []
    af = row.get("gnomad_af")
    if isinstance(af, float):
        if af > RARE_AF_RECESSIVE:
            f.append(f"COMMON (AF {af:.3g} > {RARE_AF_RECESSIVE}): unlikely causal")
        elif af > RARE_AF_DOMINANT:
            f.append(f"too common for dominant (AF {af:.3g}); still possible recessive")
        if (row.get("gnomad_hom") or 0) > 5:
            f.append(f"{row['gnomad_hom']} homozygotes in gnomAD")
    if row.get("gnomad_found") is False:
        f.append("absent from gnomAD " + ("v2.1" if row.get("build") == "GRCh37" else "v4"))
    if row.get("gnomad_filters"):
        f.append(f"gnomAD filter: {row['gnomad_filters']}")
    cls = (row.get("clinvar_classification") or "").lower()
    if "benign" in cls and "pathogenic" not in cls:
        f.append("ClinVar now benign/likely benign")
    elif "pathogenic" in cls and "conflicting" not in cls:
        f.append("ClinVar pathogenic/likely pathogenic")
    elif "conflicting" in cls:
        f.append("ClinVar conflicting")
    elif not cls and row.get("clinvar_match", "").startswith("not found"):
        f.append("not in ClinVar")
    elif not cls:
        f.append("ClinVar status unknown (" + row.get("clinvar_match", "") + ")")
    tb = row.get("transcript_basis", "")
    if tb.startswith("OTHER GENE"):
        f.append("input gene not annotated at this position: check coordinates")
    elif row.get("build") != "GRCh37" and tb != "mane_select":
        f.append(f"no MANE Select transcript hit ({tb})")
    if "not confirmed" in row.get("clinvar_match", ""):
        f.append("ClinVar record may be for a different allele of this rsID")
    return "; ".join(f)


def process(cand):
    ident = cand["id"].strip()
    rows = []
    res, err = vep(ident)
    if err or not res:
        return [{**cand, "error": err or "no VEP result"}]
    want_gene = cand.get("gene", "").strip() or None
    for r in res:
        rsid = next((c["id"] for c in r.get("colocated_variants", []) or []
                     if str(c.get("id", "")).startswith("rs")), None)
        if ident.lower().startswith("rs"):
            rsid = ident
        rs_records = clinvar(rsid=rsid) if rsid else []
        for chrom, pos, ref, alt in vep_alleles(r) or []:
            vep_alt = alt[1:] if len(ref) != len(alt) and alt[:1] == ref[:1] else alt
            tx, basis = pick_tx(r, want_gene, vep_alt or "-")
            # ClinVar: exact allele by position first; fall back to rsID records matched on the c. change
            ids, perr = clinvar_ids_by_position(chrom, pos, ref, alt)
            if ids:
                cv_best, cv_match = (clinvar_summaries(ids) or [{}])[0], "position+allele"
            elif ids == [] and not rs_records:
                cv_best, cv_match = {}, "not found by position or rsID"
            else:
                cv_best, cv_match = pick_clinvar(rs_records, tx.get("hgvsc", ""))
                if perr:
                    cv_match += f"; {perr}"
            g = gnomad(chrom, pos, ref, alt)
            row = {
                **cand,
                "rsid": rsid or "",
                "grch38": f"{chrom}-{pos}-{ref}-{alt}",  # coordinates in --build (GRCh37 rows are GRCh37)
                "gene": tx.get("gene_symbol", cand.get("gene", "")),
                "transcript": tx.get("transcript_id", ""),
                "transcript_basis": basis,
                "mane": tx.get("mane_select", "") if isinstance(tx.get("mane_select"), str) else "",
                "hgvsc": tx.get("hgvsc", ""),
                "hgvsp": tx.get("hgvsp", ""),
                "consequence": ",".join(tx.get("consequence_terms", [])) or r.get("most_severe_consequence", ""),
                "cadd_phred": tx.get("cadd_phred", ""),
                "revel": tx.get("revel", ""),
                "alphamissense": (tx.get("alphamissense") or {}).get("am_class", "") if isinstance(tx.get("alphamissense"), dict) else "",
                "spliceai_max": spliceai_max(tx),
                "clinvar_vcv": cv_best.get("vcv", ""),
                "clinvar_classification": cv_best.get("classification", ""),
                "clinvar_review": cv_best.get("review_status", ""),
                "clinvar_last_evaluated": cv_best.get("last_evaluated", ""),
                "clinvar_conditions": cv_best.get("conditions", ""),
                "clinvar_match": cv_match,
                "build": BUILD,
                "gnomad_found": g.get("found"),
                "gnomad_ac": g.get("ac", ""), "gnomad_an": g.get("an", ""),
                "gnomad_af": g.get("af", ""), "gnomad_hom": g.get("hom", ""),
                "gnomad_filters": g.get("filters", ""),
                "error": g.get("error", ""),
            }
            row["flags_2026"] = flags(row)
            rows.append(row)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("candidates", type=Path, help="TSV with columns: id, gene, team, claim_2019")
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent.parent / "results")
    ap.add_argument("--build", choices=["GRCh38", "GRCh37"], default="GRCh38",
                    help="build of chrom-pos-ref-alt ids in the input (the 2016-2018 reports use GRCh37)")
    a = ap.parse_args()
    global ENSEMBL, BUILD
    BUILD = a.build
    if BUILD == "GRCh37":
        ENSEMBL = "https://grch37.rest.ensembl.org"

    with a.candidates.open() as fh:
        cands = [r for r in csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t") if r.get("id")]
    print(f"{len(cands)} candidates")
    all_rows = []
    for c in cands:
        print(f"  {c['id']:<40} {c.get('gene','')}", flush=True)
        try:
            all_rows.extend(process(c))
        except requests.RequestException as e:
            all_rows.append({**c, "error": f"network: {e}"})

    a.out.mkdir(parents=True, exist_ok=True)
    stamp = dt.date.today().isoformat()
    tsv = a.out / f"recheck_{a.candidates.stem}_{stamp}.tsv"
    cols = list(dict.fromkeys(k for r in all_rows for k in r))
    with tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader(); w.writerows(all_rows)

    md = a.out / f"recheck_{a.candidates.stem}_{stamp}.md"
    L = [f"# 2019 candidates re-checked on {stamp}\n",
         f"Build {BUILD}. Sources: Ensembl VEP REST, ClinVar (NCBI E-utilities; exact allele via MyVariant.info position lookup, else rsID), gnomAD {'v2.1' if BUILD == 'GRCh37' else 'v4'} GraphQL.\n",
         "| Gene | Variant | 2019 claim | ClinVar now | ClinVar match | gnomAD AF (hom) | Flags |",
         "|---|---|---|---|---|---|---|"]
    for r in all_rows:
        af = r.get("gnomad_af")
        afs = f"{af:.2e} ({r.get('gnomad_hom','')})" if isinstance(af, float) else ("absent" if r.get("gnomad_found") is False else "?")
        L.append(f"| {r.get('gene','')} | {r.get('hgvsc','') or r.get('id','')} {r.get('hgvsp','')} | "
                 f"{r.get('claim_2019','')} ({r.get('team','')}) | {r.get('clinvar_classification','') or '-'} "
                 f"{('[' + r['clinvar_review'] + ']') if r.get('clinvar_review') else ''} | {r.get('clinvar_match','')} | {afs} | "
                 f"{r.get('flags_2026','') or r.get('error','')} |")
    L.append("\nThresholds: AF > 1e-4 flagged for dominant, > 1e-2 for recessive models. "
             "These are screening flags, not classifications; a geneticist should review.")
    md.write_text("\n".join(L) + "\n")
    print(f"\nWrote {tsv}\nWrote {md}")


if __name__ == "__main__":
    main()
