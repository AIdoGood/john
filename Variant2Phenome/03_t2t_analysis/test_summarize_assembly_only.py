"""summarize_assembly_only.py on small synthetic files (made-up genes and positions, no patient data)."""
import gzip
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPT = HERE / "summarize_assembly_only.py"

GENES_BED = "chr1\t1000\t2000\tGENEA\tsetA\nchr1\t3000\t4000\tGENEB\tsetB\n"
VCF = (
    "##fileformat=VCFv4.2\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
    "chr1\t1500\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n"
)


def _run(tmp_path, genes_path):
    tmp_path.mkdir(parents=True, exist_ok=True)
    vcf_path = tmp_path / "asm_only.vcf"
    vcf_path.write_text(VCF)
    out_dir = tmp_path / "out"
    return subprocess.run(
        [sys.executable, str(SCRIPT), "--asm-only", str(vcf_path),
         "--genes", str(genes_path), "--out", str(out_dir)],
        capture_output=True, text=True,
    )


def test_gzipped_genes_file_does_not_crash_like_a_plain_genes_file(tmp_path):
    """read_bed() already decompresses a .gz --genes file, but the gene_set
    loop right after it in main() used to always open() it as plain text,
    crashing with a UnicodeDecodeError on real gzip-compressed input."""
    gz_path = tmp_path / "genes.bed.gz"
    with gzip.open(gz_path, "wt") as fh:
        fh.write(GENES_BED)

    res = _run(tmp_path, gz_path)
    assert res.returncode == 0, res.stderr


def test_gzipped_and_plain_genes_file_produce_identical_output(tmp_path):
    plain_path = tmp_path / "genes.bed"
    plain_path.write_text(GENES_BED)
    gz_path = tmp_path / "genes.bed.gz"
    with gzip.open(gz_path, "wt") as fh:
        fh.write(GENES_BED)

    plain_dir, gz_dir = tmp_path / "plain", tmp_path / "gz"
    r1 = _run(plain_dir, plain_path)
    r2 = _run(gz_dir, gz_path)
    assert r1.returncode == 0 and r2.returncode == 0
    assert (plain_dir / "out" / "t2t_summary.md").read_text() == (gz_dir / "out" / "t2t_summary.md").read_text()
