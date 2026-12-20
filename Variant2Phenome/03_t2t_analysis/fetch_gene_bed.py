#!/usr/bin/env python3
"""
Write a BED of priority genes (with flanks) using current Ensembl coordinates.

Gene sets:
  eds        - EDS / connective-tissue genes (2017 EDS classification + TNXB)
  candidates - genes flagged by 2019 teams (see issue #2 in AIdoGood/john)
  hard       - genes with paralogs/pseudogenes where short reads are known to struggle
Edit the lists below if the clinical team suggests others.

Usage: python fetch_gene_bed.py --build GRCh38 --flank 5000 > ../results/priority_genes.bed
"""
import argparse
import sys
import time

import requests

GENES = {
    "eds": ["TNXB", "COL5A1", "COL5A2", "COL1A1", "COL1A2", "COL3A1", "ADAMTS2", "PLOD1",
            "FKBP14", "B4GALT7", "B3GALT6", "SLC39A13", "CHST14", "DSE", "ZNF469", "PRDM5",
            "C1R", "C1S", "COL12A1", "AEBP1"],
    "candidates": ["ALDOB", "TYMP", "SDHA", "MUC13", "TREH", "A4GNT"],
    "hard": ["CYP21A2", "C4A", "C4B", "STK19", "TNXB", "SMN1", "SMN2", "PMS2", "GBA1", "HBA1", "HBA2",
             "NEB", "TTN", "STRC", "CFH", "CFHR1", "IKBKG", "OPN1LW", "OPN1MW"],
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", choices=["GRCh38", "GRCh37"], default="GRCh38")
    ap.add_argument("--flank", type=int, default=5000)
    ap.add_argument("--sets", default="eds,candidates,hard")
    ap.add_argument("--chr-prefix", action="store_true", help="write chr1 instead of 1 (match your reference)")
    a = ap.parse_args()
    server = "https://rest.ensembl.org" if a.build == "GRCh38" else "https://grch37.rest.ensembl.org"
    seen = set()
    for s in a.sets.split(","):
        for g in GENES[s]:
            if g in seen:
                continue
            seen.add(g)
            r = requests.get(f"{server}/lookup/symbol/homo_sapiens/{g}",
                             headers={"Content-Type": "application/json"}, timeout=30)
            time.sleep(0.1)
            if not r.ok:
                print(f"# not found: {g} ({r.status_code})", file=sys.stderr)
                continue
            d = r.json()
            chrom = ("chr" if a.chr_prefix else "") + d["seq_region_name"]
            print(f"{chrom}\t{max(0, d['start'] - 1 - a.flank)}\t{d['end'] + a.flank}\t{g}\t{s}")


if __name__ == "__main__":
    main()
