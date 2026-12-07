#!/usr/bin/env python3
"""
Analyze John's long-read call sets (no external tools needed, pure Python):

  1. Small-variant summary of the dipcall VCF (SNV/indel, het/hom, phased, in confident regions)
  2. Candidate check: is each previously reported variant present, its genotype, and its
     haplotype (phase); pairs of candidates in the same gene are reported as cis/trans
  3. Structural variants: counts by caller/type/size, and how many assembly SVs are
     independently supported by HiFi and ONT Sniffles calls
  4. Region report: confident-region coverage, small variants and SVs per region of interest
     (e.g. TNXB/TNXA, which short reads handle poorly)

Inputs (all GRCh38, from the organizers' data folder):
  --dip john.dip.vcf.gz  --bed john.dip.bed  --asm-sv john.sv50.vcf.gz
  --hifi hifi.sniffles.vcf.gz  --ont ont.sniffles.vcf.gz
  --candidates candidates_grch38.tsv   (gene, label, chrom, pos, ref, alt, source)
  --regions regions_grch38.tsv         (name, chrom, start, end, note)
Outputs (JSON + TSV) go to --out, which must stay out of git (patient data).
"""
import argparse
import bisect
import gzip
import json
import re
from collections import Counter, defaultdict
from pathlib import Path


def opener(p):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


class Bed:
    def __init__(self, path):
        self.iv = defaultdict(list)
        for line in open(path):
            if line.strip() and not line.startswith("#"):
                c, s, e = line.split()[:3]
                self.iv[c].append((int(s), int(e)))
        for c in self.iv:
            self.iv[c].sort()
        self.starts = {c: [s for s, _ in v] for c, v in self.iv.items()}

    def contains(self, c, pos0):
        i = bisect.bisect_right(self.starts.get(c, []), pos0) - 1
        return i >= 0 and self.iv[c][i][0] <= pos0 < self.iv[c][i][1]

    def covered(self, c, s, e):
        tot = 0
        for a, b in self.iv.get(c, []):
            if b <= s or a >= e:
                continue
            tot += min(b, e) - max(a, s)
        return tot

    def total(self, autosomes_only=False):
        return sum(b - a for c, v in self.iv.items() for a, b in v
                   if not autosomes_only or re.fullmatch(r"chr\d+", c))


def sv_record(p):
    """Return (chrom, pos, end, type, length) for a VCF record that is an SV, else None."""
    chrom, pos, ref, alt, info = p[0], int(p[1]), p[3], p[4], p[7]
    m = re.search(r"SVTYPE=([A-Z]+)", info)
    if m:
        t = m.group(1)
        L = re.search(r"SVLEN=(-?\d+)", info)
        L = abs(int(L.group(1))) if L else 0
        e = re.search(r";END=(\d+)", ";" + info)
        end = int(e.group(1)) if e else pos
        return chrom, pos, max(end, pos), t, L
    alts = [a for a in alt.split(",") if a not in ("*", ".")]
    if not alts:
        return None
    a = max(alts, key=lambda x: abs(len(x) - len(ref)))
    d = len(a) - len(ref)
    if abs(d) < 50:
        return None
    return chrom, pos, pos + max(len(ref) - 1, 0), ("INS" if d > 0 else "DEL"), abs(d)


def size_bin(L):
    for lim, lab in ((99, "50-99bp"), (299, "100-299bp"), (999, "300-999bp"), (9999, "1-10kb")):
        if L <= lim:
            return lab
    return ">=10kb"


def load_svs(path, pass_only):
    out = defaultdict(list)
    with opener(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if pass_only and p[6] not in ("PASS", "."):
                continue
            r = sv_record(p)
            if r and r[3] in ("INS", "DEL", "DUP", "INV", "BND"):
                out[r[0]].append(r)
    for c in out:
        out[c].sort(key=lambda r: r[1])
    return out


def supported(sv, others, slop=1000, min_ratio=0.5):
    """Is there an SV of compatible type within `slop` bp and similar size in `others`?"""
    c, pos, _, t, L = sv
    lst = others.get(c, [])
    starts = [r[1] for r in lst]
    i = bisect.bisect_left(starts, pos - slop)
    while i < len(lst) and lst[i][1] <= pos + slop:
        o = lst[i]
        same = o[3] == t or (t == "INS" and o[3] == "DUP")
        if same and L and o[4] and min(L, o[4]) / max(L, o[4]) >= min_ratio:
            return True
        i += 1
    return False


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ("dip", "bed", "asm_sv", "hifi", "ont", "candidates", "regions"):
        ap.add_argument("--" + a.replace("_", "-"), required=a not in ("candidates", "regions"))
    ap.add_argument("--out", required=True, type=Path)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    bed = Bed(a.bed)
    res = {"confident_bp_total": bed.total(), "confident_bp_autosomes": bed.total(True)}

    cands = []
    if a.candidates:
        for line in open(a.candidates):
            if line.startswith("#") or line.startswith("gene\t") or not line.strip():
                continue
            g, lab, c, pos, ref, alt, src = line.rstrip("\n").split("\t")[:7]
            cands.append(dict(gene=g, label=lab, chrom=c, pos=int(pos), ref=ref, alt=alt, source=src))
    # several candidates can share a position (e.g. two ALT alleles), so keep a list per (chrom, pos)
    want = defaultdict(list)
    for x in cands:
        want[(x["chrom"], x["pos"])].append(x)

    # ---- 1 + 2: one pass over the small-variant VCF
    st = Counter()
    with opener(a.dip) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            c, pos, ref, alt, filt, sample = p[0], int(p[1]), p[3], p[4], p[6], p[9]
            gt = sample.split(":")[0]
            alts = alt.split(",")
            st["records"] += 1
            kind = "SNV" if len(ref) == 1 and all(len(x) == 1 for x in alts) else "indel/other"
            st[kind] += 1
            if "|" in gt:
                st["phased_gt"] += 1
            al = gt.replace("|", "/").split("/")
            if "." in al:
                st["one_haplotype_uncalled"] += 1
            elif al[0] == al[1] and al[0] != "0":
                st["hom_alt"] += 1
            else:
                st["het"] += 1
            if bed.contains(c, pos - 1):
                st["in_confident"] += 1
            ups = [y.upper() for y in alts]
            for x in want.get((c, pos), ()):
                if x.get("allele_match"):
                    continue  # already matched by an earlier record at this position (split multi-allelic VCF)
                match = ref.upper() == x["ref"].upper() and x["alt"].upper() in ups
                # 1-based index of the requested ALT in this record, so phase follows that allele only
                idx = (ups.index(x["alt"].upper()) + 1) if match else None
                x.update(found=True, vcf_ref=ref, vcf_alt=alt, gt=gt, filter=filt, allele_match=match, alt_index=idx)
    res["small_variants"] = dict(st)

    for x in cands:
        x.setdefault("found", False)
        x["confident_region"] = bed.contains(x["chrom"], x["pos"] - 1)
        gt = x.get("gt", "")
        if x["found"] and not x.get("allele_match"):
            # a record exists at this position, but not with the requested REF/ALT
            x["haplotypes"], x["zygosity"] = "", "allele not found (different allele at this site)"
        elif x["found"] and "|" in gt:
            k = str(x["alt_index"])
            carriers = [i + 1 for i, al in enumerate(gt.split("|")) if al == k]
            x["haplotypes"] = ",".join(map(str, carriers))
            x["zygosity"] = {2: "homozygous", 1: "heterozygous"}.get(len(carriers), "absent (requested allele not in GT)")
        elif x["found"]:
            x["haplotypes"], x["zygosity"] = "unphased", "see GT"
        else:
            x["haplotypes"], x["zygosity"] = "", "absent"
    # cis/trans for pairs in the same gene
    phase_pairs = []
    by_gene = defaultdict(list)
    for x in cands:
        # pair only candidates whose exact allele was found on exactly one phased haplotype
        if x["found"] and x.get("allele_match") and x["zygosity"] == "heterozygous" and x["haplotypes"] in ("1", "2"):
            by_gene[x["gene"]].append(x)
    for g, xs in by_gene.items():
        for i in range(len(xs)):
            for j in range(i + 1, len(xs)):
                rel = "cis (same haplotype)" if xs[i]["haplotypes"] == xs[j]["haplotypes"] else "trans (opposite haplotypes)"
                phase_pairs.append(dict(gene=g, a=xs[i]["label"], b=xs[j]["label"], relation=rel))
    res["candidates"] = cands
    res["phase_pairs"] = phase_pairs

    # ---- 3: structural variants
    asm = load_svs(a.asm_sv, pass_only=False)  # dipcall FILTER encodes haplotype gaps, not quality
    hifi = load_svs(a.hifi, pass_only=True)
    ont = load_svs(a.ont, pass_only=True)
    sv = {}
    for name, d in (("assembly", asm), ("hifi_sniffles", hifi), ("ont_sniffles", ont)):
        cnt = Counter()
        for c, lst in d.items():
            for r in lst:
                cnt[r[3]] += 1
                cnt["size:" + size_bin(r[4])] += 1
                cnt["total"] += 1
                if not re.fullmatch(r"chr(\d+|X|Y)", c):
                    cnt["non_primary_contig"] += 1
        sv[name] = dict(cnt)
    conc = Counter()
    for c, lst in asm.items():
        for r in lst:
            h, o = supported(r, hifi), supported(r, ont)
            conc["assembly_total"] += 1
            conc["supported_by_hifi"] += h
            conc["supported_by_ont"] += o
            conc["supported_by_both"] += h and o
            conc["supported_by_neither"] += (not h and not o)
            if r[4] >= 1000:
                conc["ge1kb_total"] += 1
                conc["ge1kb_supported_by_both"] += h and o
            if bed.contains(c, r[1] - 1):
                conc["in_confident_region"] += 1
    sv["assembly_concordance"] = dict(conc)
    res["structural_variants"] = sv

    # ---- 4: regions
    regs = []
    if a.regions:
        small_by_reg = Counter()
        rows = []
        for line in open(a.regions):
            if line.startswith("#") or line.startswith("name\t") or not line.strip():
                continue
            n, c, s, e = line.rstrip("\n").split("\t")[:4]
            note = line.rstrip("\n").split("\t")[4] if len(line.split("\t")) > 4 else ""
            rows.append(dict(name=n, chrom=c, start=int(s), end=int(e), note=note))
        with opener(a.dip) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                c, pos = line.split("\t", 2)[:2]
                pos = int(pos)
                for r in rows:
                    if r["chrom"] == c and r["start"] <= pos <= r["end"]:
                        small_by_reg[r["name"]] += 1
        for r in rows:
            L = r["end"] - r["start"]
            out = dict(r, length=L, confident_fraction=round(bed.covered(r["chrom"], r["start"], r["end"]) / L, 3),
                       small_variants=small_by_reg[r["name"]])
            for name, d in (("assembly", asm), ("hifi", hifi), ("ont", ont)):
                hits = [x for x in d.get(r["chrom"], []) if x[1] <= r["end"] and x[2] >= r["start"]]
                out[f"sv_{name}"] = len(hits)
                out[f"sv_{name}_list"] = [f"{x[3]} {x[4]}bp @{x[1]}" for x in hits][:12]
            regs.append(out)
    res["regions"] = regs

    (a.out / "longread_summary.json").write_text(json.dumps(res, indent=1))
    with open(a.out / "candidate_check.tsv", "w") as fh:
        cols = ["gene", "label", "chrom", "pos", "ref", "alt", "found", "allele_match", "alt_index", "gt", "zygosity",
                "haplotypes", "confident_region", "source"]
        fh.write("\t".join(cols) + "\n")
        for x in cands:
            fh.write("\t".join(str(x.get(k, "")) for k in cols) + "\n")
    print(json.dumps({k: res[k] for k in ("small_variants", "phase_pairs")}, indent=1))
    print(json.dumps(res["structural_variants"], indent=1))
    for r in regs:
        print(r["name"], {k: v for k, v in r.items() if k not in ("name",)})


if __name__ == "__main__":
    main()
