"""Unit tests for candidate phasing in analyze_longread_calls.py (synthetic data only).
Run: python tests/test_phase.py   (from 03_t2t_analysis/)"""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
SCRIPT = HERE / "analyze_longread_calls.py"
HDR = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"


def run(records, cands):
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        (d / "conf.bed").write_text("chr1\t0\t5000\n")
        (d / "sv.vcf").write_text(HDR)
        (d / "dip.vcf").write_text(HDR + "".join(f"chr1\t{p}\t.\t{r}\t{a}\t.\tPASS\t.\tGT\t{g}\n" for p, r, a, g in records))
        (d / "c.tsv").write_text("".join(f"GENE1\t{l}\tchr1\t{p}\t{r}\t{a}\tsynthetic\n" for l, p, r, a in cands))
        subprocess.run([sys.executable, str(SCRIPT), "--dip", d / "dip.vcf", "--bed", d / "conf.bed",
                        "--asm-sv", d / "sv.vcf", "--hifi", d / "sv.vcf", "--ont", d / "sv.vcf",
                        "--candidates", d / "c.tsv", "--out", d / "out"], check=True, capture_output=True)
        res = json.loads((d / "out" / "longread_summary.json").read_text())
        return res["phase_pairs"], {c["label"]: c for c in res["candidates"]}


def rel(pairs):
    return [p["relation"].split()[0] for p in pairs]


def test_biallelic_cis():
    pairs, _ = run([(100, "A", "C", "1|0"), (200, "A", "G", "1|0")], [("a", 100, "A", "C"), ("b", 200, "A", "G")])
    assert rel(pairs) == ["cis"], pairs


def test_biallelic_trans():
    pairs, _ = run([(100, "A", "C", "1|0"), (200, "A", "G", "0|1")], [("a", 100, "A", "C"), ("b", 200, "A", "G")])
    assert rel(pairs) == ["trans"], pairs


def test_multiallelic_follows_requested_allele():
    # A>C is ALT 1 and sits on haplotype 1 only (GT 1|2); A>G at 200 is also on haplotype 1 -> cis
    pairs, c = run([(100, "A", "C,T", "1|2"), (200, "A", "G", "1|0")], [("a", 100, "A", "C"), ("b", 200, "A", "G")])
    assert c["a"]["haplotypes"] == "1" and c["a"]["zygosity"] == "heterozygous", c["a"]
    assert rel(pairs) == ["cis"], pairs


def test_multiallelic_second_alt():
    # requesting A>T (ALT 2) at GT 1|2 -> haplotype 2
    _, c = run([(100, "A", "C,T", "1|2")], [("a", 100, "A", "T")])
    assert c["a"]["haplotypes"] == "2", c["a"]


def test_allele_mismatch_not_paired():
    pairs, c = run([(100, "A", "C", "1|0"), (200, "A", "G", "0|1")], [("a", 100, "A", "C"), ("b", 200, "A", "T")])
    assert c["b"]["allele_match"] is False and c["b"]["haplotypes"] == "", c["b"]
    assert pairs == [], pairs


def test_homozygous_not_paired():
    pairs, c = run([(100, "A", "C", "1|1"), (200, "A", "G", "0|1")], [("a", 100, "A", "C"), ("b", 200, "A", "G")])
    assert c["a"]["zygosity"] == "homozygous" and pairs == [], (c["a"], pairs)


def test_same_position_both_orders():
    # two candidates at one multi-allelic site (unphased 1/2): both must be found whatever the row order
    rec = [(100, "A", "C,T", "1/2")]
    for order in ([("cC", 100, "A", "C"), ("cT", 100, "A", "T")], [("cT", 100, "A", "T"), ("cC", 100, "A", "C")]):
        _, c = run(rec, order)
        assert c["cC"]["found"] and c["cC"]["allele_match"], c["cC"]
        assert c["cT"]["found"] and c["cT"]["allele_match"], c["cT"]


def test_split_records_same_position():
    # split (normalized) VCF: two records at one position; the matching record must not be overwritten
    for recs in ([(100, "A", "C", "1|0"), (100, "A", "T", "0|1")], [(100, "A", "T", "0|1"), (100, "A", "C", "1|0")]):
        _, c = run(recs, [("cC", 100, "A", "C"), ("cT", 100, "A", "T")])
        assert c["cC"]["allele_match"] and c["cC"]["haplotypes"] == "1", c["cC"]
        assert c["cT"]["allele_match"] and c["cT"]["haplotypes"] == "2", c["cT"]


def test_single_candidate_unchanged():
    _, c = run([(100, "A", "C,T", "1/2")], [("cC", 100, "A", "C")])
    assert c["cC"]["found"] and c["cC"]["allele_match"] and c["cC"]["zygosity"] == "see GT", c["cC"]


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for t in tests:
        t()
        print("ok  ", t.__name__)
    print(f"{len(tests)} passed")
