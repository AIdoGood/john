#!/usr/bin/env python3
"""
Look at the RCCX module (C4A/C4B - CYP21A2 - TNXB, with pseudogenes TNXA/CYP21A1P)
in each assembled haplotype.

Why: TNXB (EDS-associated) sits in a segmental
duplication with its pseudogene TNXA, so short reads mis-map there. TNXA/TNXB chimeras
(the "CAH-X" alleles) and RCCX copy-number changes are largely invisible to the 2019
short-read VCF but can be read directly from a contiguous haplotype.

For each primary alignment that touches the RCCX window it reports:
  - how much of the window the haplotype spans and whether it breaks inside it
  - query length vs reference length over the window (+ = extra sequence, e.g. an
    additional RCCX module; - = deletion, e.g. a TNXA-TNXB chimera on a 2-module background)
  - large insertions/deletions (>= --min-indel bp) inside the window
A one-module difference is roughly 30 kb. Treat results as leads for manual review in IGV.

Usage: python rccx_check.py --paf hap1.paf.gz --genes priority_genes.bed --label hap1
"""
import argparse
import gzip
import re

RCCX_GENES = {"C4A", "C4B", "STK19", "CYP21A2", "TNXB"}


def window_from_bed(path, genes):
    chrom, s, e = None, None, None
    gene_bounds = {}
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        p = line.split("\t")
        if p[3] in genes:
            chrom = p[0]
            s = int(p[1]) if s is None else min(s, int(p[1]))
            e = int(p[2]) if e is None else max(e, int(p[2]))
            gene_bounds[p[3]] = (int(p[1]), int(p[2]))
    return chrom, s, e, gene_bounds


def project(cg, tstart, ws, we, min_indel):
    """Walk a CIGAR from tstart. Return ref bases and query bases inside [ws, we) plus big indels."""
    t = tstart
    rb = qb = 0
    big = []
    for n, op in re.findall(r"(\d+)([MIDNX=])", cg):
        n = int(n)
        if op in "M=X":
            ov = max(0, min(t + n, we) - max(t, ws))
            rb += ov; qb += ov; t += n
        elif op in "DN":
            ov = max(0, min(t + n, we) - max(t, ws))
            rb += ov
            if n >= min_indel and ov:
                big.append(("DEL", t, n))
            t += n
        elif op == "I":
            if ws <= t < we:
                qb += n
                if n >= min_indel:
                    big.append(("INS", t, n))
        if t >= we:
            break
    return rb, qb, big


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--paf", required=True)
    ap.add_argument("--genes", required=True, help="priority_genes.bed from fetch_gene_bed.py")
    ap.add_argument("--label", default="hap")
    ap.add_argument("--min-indel", type=int, default=50)
    a = ap.parse_args()

    chrom, ws, we, gb = window_from_bed(a.genes, RCCX_GENES)
    if chrom is None:
        print(f"[{a.label}] RCCX genes not in {a.genes}; run fetch_gene_bed.py with the 'hard' set.")
        return
    print(f"\n[{a.label}] RCCX window {chrom}:{ws}-{we} ({(we - ws) / 1000:.1f} kb ref)")
    op = gzip.open if a.paf.endswith(".gz") else open
    hits = []
    with op(a.paf, "rt") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[5] != chrom or int(p[7]) >= we or int(p[8]) <= ws:
                continue
            tags = {x[:4]: x[5:] for x in p[12:]}  # "tp:A:P" -> {"tp:A": "P"}
            if tags.get("tp:A") not in (None, "P"):
                continue
            cg = tags.get("cg:Z")
            if not cg:
                print("  alignment lacks cg tag: rerun minimap2 with -c"); return
            rb, qb, big = project(cg, int(p[7]), ws, we, a.min_indel)
            hits.append(dict(q=p[0], strand=p[4], ts=int(p[7]), te=int(p[8]), mapq=int(p[11]),
                             rb=rb, qb=qb, big=big))
    if not hits:
        print("  NO alignment covers RCCX: region unassembled or collapsed in this haplotype.")
        return
    covered = sum(h["rb"] for h in hits)
    print(f"  primary alignments touching window: {len(hits)}  |  ref bases covered: {covered:,} "
          f"of {we - ws:,} ({100 * covered / (we - ws):.1f}%)")
    if len(hits) > 1:
        print("  NOTE: haplotype is split across >1 alignment here (assembly break, inversion or rearrangement).")
    for h in hits:
        spans = h["ts"] <= ws and h["te"] >= we
        delta = h["qb"] - h["rb"]
        print(f"  {h['q']} {h['strand']} ref {h['ts']:,}-{h['te']:,} MAPQ {h['mapq']}  "
              f"{'spans whole window' if spans else 'PARTIAL'}  query-ref delta {delta:+,} bp")
        for kind, pos, n in h["big"]:
            inside = [g for g, (s, e) in gb.items() if s <= pos < e]
            print(f"     {kind} {n:,} bp at {chrom}:{pos:,}  {('in ' + ','.join(inside)) if inside else ''}")
        if abs(delta) > 20000:
            print("     -> delta near one RCCX module (~30 kb): possible module gain/loss; check for TNXA/TNXB "
                  "or CYP21A1P/CYP21A2 chimera junctions.")
    print("  Next: extract this haplotype's TNXB sequence (samtools faidx on the contig) and align it to TNXB "
          "and TNXA to check exon 35 and the 3' end for pseudogene-derived sequence.")


if __name__ == "__main__":
    main()
