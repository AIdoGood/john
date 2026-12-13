#!/usr/bin/env python3
"""
Annotate assembly-only variants (found by the near-T2T assembly but not the 2019 VCF)
with priority genes and GIAB difficult regions, and write a short summary.

Pure Python (no bedtools needed). Output goes to --out (git-ignored results folder).
"""
import argparse
import bisect
import csv
import gzip
from collections import Counter, defaultdict
from pathlib import Path


class Intervals:
    def __init__(self):
        self.d = defaultdict(list)

    def add(self, c, s, e, label):
        self.d[c].append((s, e, label))

    def finalize(self):
        for c in list(self.d):
            self.d[c].sort()
            self.d[c + "_starts"] = [x[0] for x in self.d[c]]
            # running max end, so overlap search can stop early
            m, ends = 0, []
            for s, e, _ in self.d[c]:
                m = max(m, e); ends.append(m)
            self.d[c + "_maxend"] = ends
        return self

    def hits(self, c, s, e):
        iv = self.d.get(c)
        if not iv:
            return []
        starts, maxend = self.d[c + "_starts"], self.d[c + "_maxend"]
        i = bisect.bisect_left(starts, e)
        out = []
        while i > 0:
            i -= 1
            if maxend[i] <= s:
                break
            st, en, lab = iv[i]
            if st < e and en > s:
                out.append(lab)
        return out


def read_bed(path, label_col=3):
    iv = Intervals()
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            lab = p[label_col] if len(p) > label_col else "region"
            iv.add(p[0], int(p[1]), int(p[2]), lab)
    return iv.finalize()


def read_vcf(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            chrom, pos, ref, alt, info = p[0], int(p[1]), p[3], p[4], p[7]
            infod = dict(kv.split("=", 1) if "=" in kv else (kv, True) for kv in info.split(";"))
            svtype = infod.get("SVTYPE")
            end = int(infod.get("END", pos + len(ref) - 1))
            if svtype:
                svlen = abs(int(str(infod.get("SVLEN", end - pos)).split(",")[0]))
                vtype = svtype
            else:
                svlen = abs(len(alt) - len(ref))
                vtype = "SNV" if len(ref) == len(alt) == 1 else ("INS" if len(alt) > len(ref) else
                                                                ("DEL" if len(ref) > len(alt) else "MNV"))
            gt = p[9].split(":")[0] if len(p) > 9 else ""
            yield dict(chrom=chrom, pos=pos, end=max(end, pos), ref=ref[:30], alt=alt[:30],
                       type=vtype, size=svlen, gt=gt)


def size_bin(n):
    for lim, lab in ((1, "1bp"), (49, "2-49bp"), (999, "50-999bp"), (9999, "1-10kb")):
        if n <= lim:
            return lab
    return ">10kb"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--asm-only", required=True)
    ap.add_argument("--old-only")
    ap.add_argument("--shared")
    ap.add_argument("--genes", required=True)
    ap.add_argument("--difficult-bed")
    ap.add_argument("--sv-vcf")
    ap.add_argument("--out", required=True, type=Path)
    a = ap.parse_args()

    genes = read_bed(a.genes, 3)
    gene_set = {}
    op = gzip.open if str(a.genes).endswith(".gz") else open
    with op(a.genes, "rt") as fh:
        for l in fh:
            if not l.startswith("#") and l.strip():
                p = l.split("\t"); gene_set[p[3]] = p[4].strip() if len(p) > 4 else ""
    diff = read_bed(a.difficult_bed, 3) if a.difficult_bed else None

    count = lambda f: sum(1 for _ in read_vcf(f)) if f else None
    n_old, n_shared = count(a.old_only), count(a.shared)

    rows, by_type, in_diff = [], Counter(), Counter()
    sources = [("small", a.asm_only)] + ([("sv", a.sv_vcf)] if a.sv_vcf else [])
    for src, path in sources:
        for v in read_vcf(path):
            if src == "sv" and v["size"] < 50:
                continue
            by_type[(src, v["type"], size_bin(v["size"]))] += 1
            d = bool(diff and diff.hits(v["chrom"], v["pos"] - 1, v["end"]))
            if d: in_diff[src] += 1
            g = genes.hits(v["chrom"], v["pos"] - 1, v["end"])
            if g:
                rows.append({**v, "source": src, "genes": ",".join(sorted(set(g))),
                             "gene_set": ",".join(sorted({gene_set.get(x, "") for x in g})),
                             "difficult_region": d})

    a.out.mkdir(parents=True, exist_ok=True)
    tsv = a.out / "asm_only_in_priority_genes.tsv"
    with tsv.open("w", newline="") as fh:
        cols = ["source", "chrom", "pos", "end", "ref", "alt", "type", "size", "gt", "genes", "gene_set", "difficult_region"]
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: (r["genes"], r["chrom"], r["pos"])))

    n_asm = sum(v for (s, _, _), v in by_type.items() if s == "small")
    L = ["# Near-T2T assembly vs 2019 VCF\n",
         f"- Small variants only in assembly: **{n_asm}**",
         f"- Only in 2019 VCF (inside assembly-covered regions): {n_old if n_old is not None else 'n/a'}",
         f"- Shared: {n_shared if n_shared is not None else 'n/a'}"]
    if diff:
        L.append(f"- Assembly-only small variants in GIAB difficult regions: {in_diff['small']} "
                 f"({100 * in_diff['small'] / max(n_asm, 1):.1f}%)")
        if a.sv_vcf:
            L.append(f"- Assembly SVs (>=50bp) in difficult regions: {in_diff['sv']}")
    L.append("\n## Counts by type and size\n\n| Source | Type | Size | n |\n|---|---|---|---|")
    for (s, t, b), n in sorted(by_type.items()):
        L.append(f"| {s} | {t} | {b} | {n} |")
    L.append("\n## Priority genes with assembly-only calls\n\n| Gene | Set | Small | SV | In difficult region |\n|---|---|---|---|---|")
    per_gene = defaultdict(Counter)
    for r in rows:
        for g in r["genes"].split(","):
            per_gene[g][r["source"]] += 1
            per_gene[g]["diff"] += int(r["difficult_region"])
    for g, c in sorted(per_gene.items(), key=lambda x: -sum(v for k, v in x[1].items() if k != "diff")):
        L.append(f"| {g} | {gene_set.get(g, '')} | {c['small']} | {c['sv']} | {c['diff']} |")
    L.append("\nDetails: `asm_only_in_priority_genes.tsv`. Caveats: assembly-only calls include assembly "
             "errors and calls the 2019 pipeline filtered out (not just true misses). Check each lead in "
             "the long-read alignments (IGV) before reporting it. Do not commit this file to the public repo.")
    (a.out / "t2t_summary.md").write_text("\n".join(L) + "\n")
    print(f"Wrote {a.out / 't2t_summary.md'} and {tsv}")


if __name__ == "__main__":
    main()
