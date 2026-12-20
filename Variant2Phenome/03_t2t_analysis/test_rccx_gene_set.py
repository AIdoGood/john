"""rccx_check.py tells a user who can't find its RCCX genes in a BED file to
"run fetch_gene_bed.py with the 'hard' set". RCCX_GENES there is C4A, C4B,
STK19, CYP21A2 and TNXB, so the "hard" gene set must cover all five or a
`--sets hard` run silently builds a window missing TNXB, the gene this check
exists for, with no error (window_from_bed still finds a chrom from the other
four genes).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fetch_gene_bed

RCCX_GENES = {"C4A", "C4B", "STK19", "CYP21A2", "TNXB"}


def test_hard_set_covers_every_rccx_gene():
    missing = RCCX_GENES - set(fetch_gene_bed.GENES["hard"])
    assert not missing, (
        f"'hard' gene set is missing {missing}: a --sets hard run would "
        "silently drop them from the RCCX window rccx_check.py builds"
    )


if __name__ == "__main__":
    test_hard_set_covers_every_rccx_gene()
    print("ok")
