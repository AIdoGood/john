"""Unit test for the recheck_variants.py coordinate-column build mislabel (synthetic data only).
Run: python test_recheck_variants.py   (from 02_recheck_candidates/)"""
import importlib.util
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("recheck_variants", HERE / "recheck_variants.py")
rv = importlib.util.module_from_spec(spec)
sys.modules["recheck_variants"] = rv
spec.loader.exec_module(rv)

VEP_RESULT = [{
    "seq_region_name": "1", "start": 100, "end": 100, "allele_string": "A/C",
    "colocated_variants": [],
    "transcript_consequences": [{
        "gene_symbol": "GENE1", "variant_allele": "C", "mane_select": "NM_000001.1",
        "hgvsc": "c.1A>C", "hgvsp": "p.Lys1Thr", "consequence_terms": ["missense_variant"],
    }],
}]


def run_one(build):
    rv.BUILD = build
    rv.vep = lambda identifier: (VEP_RESULT, None)
    rv.clinvar_ids_by_position = lambda chrom, pos, ref, alt: ([], None)
    rv.clinvar = lambda rsid=None, hgvs=None, gene=None: []
    rv.gnomad = lambda chrom, pos, ref, alt, dataset=None: {"found": False}
    cand = {"id": "1-100-A-C", "gene": "GENE1", "team": "synthetic", "claim_2019": "test"}
    rows = rv.process(cand)
    assert len(rows) == 1, rows
    return rows[0]


row38 = run_one("GRCh38")
row37 = run_one("GRCh37")

assert "grch38" not in row38, "stale 'grch38' key should be gone: " + repr(row38)
assert "grch38" not in row37, "stale 'grch38' key should be gone: " + repr(row37)
assert row38["coords"] == "1-100-A-C" and row38["build"] == "GRCh38"
assert row37["coords"] == "1-100-A-C" and row37["build"] == "GRCh37"
print("ok: coords column no longer mislabeled 'grch38' on GRCh37 rows")
