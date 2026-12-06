#!/usr/bin/env python3
"""Check that a VCF and a reference FASTA index agree on build and contig names.

The 2019 data may be GRCh37 while the assembly comparison is done on GRCh38:
this is one of the first things that "breaks". Prints FATAL lines on mismatch.
"""
import argparse
import gzip
import re

CHR1_LEN = {249250621: "GRCh37", 248956422: "GRCh38", 248387328: "CHM13"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--fai", required=True)
    a = ap.parse_args()

    fai = {}
    for line in open(a.fai):
        name, length = line.split("\t")[:2]
        fai[name] = int(length)
    ref_build = next((CHR1_LEN[l] for n, l in fai.items() if n in ("1", "chr1") and l in CHR1_LEN), "unknown")

    opener = gzip.open if a.vcf.endswith(".gz") else open
    contigs, hints, first_chroms = {}, set(), set()
    with opener(a.vcf, "rt") as fh:
        for line in fh:
            if line.startswith("##contig"):
                m = re.search(r"ID=([^,>]+)(?:.*?length=(\d+))?", line)
                if m:
                    contigs[m.group(1)] = int(m.group(2)) if m.group(2) else None
            elif line.startswith("##reference") or line.startswith("##assembly"):
                for b in ("hg19", "GRCh37", "b37", "hs37d5", "hg38", "GRCh38"):
                    if b.lower() in line.lower():
                        hints.add(b)
            elif not line.startswith("#"):
                first_chroms.add(line.split("\t", 1)[0])
                if len(first_chroms) > 3:
                    break

    vcf_build = next((CHR1_LEN[l] for n, l in contigs.items() if n in ("1", "chr1") and l in CHR1_LEN), None)
    print(f"Reference build (from chr1 length): {ref_build}")
    print(f"VCF build (from ##contig chr1 length): {vcf_build or 'not stated'}; header hints: {sorted(hints) or 'none'}")
    if vcf_build and ref_build != "unknown" and vcf_build != ref_build:
        print(f"FATAL: VCF is {vcf_build} but reference is {ref_build}. Lift the VCF over first, e.g.\n"
              f"  bcftools +liftover (score plugin) or CrossMap vcf hg19ToHg38.over.chain.gz in.vcf ref.fa out.vcf")
    vcf_prefix = any(c.startswith("chr") for c in first_chroms or contigs)
    ref_prefix = any(c.startswith("chr") for c in fai)
    if (first_chroms or contigs) and vcf_prefix != ref_prefix:
        print("FATAL: contig naming differs ('chr1' vs '1'). Rename with:\n"
              "  bcftools annotate --rename-chrs chr_map.txt -Oz -o renamed.vcf.gz in.vcf.gz")
    missing = [c for c in first_chroms if c not in fai]
    if missing and vcf_prefix == ref_prefix:
        print(f"FATAL: VCF contigs not in reference: {missing}")
    if not vcf_build:
        print("WARNING: VCF does not state contig lengths; build inferred only from REF matching in bcftools norm.")


if __name__ == "__main__":
    main()
