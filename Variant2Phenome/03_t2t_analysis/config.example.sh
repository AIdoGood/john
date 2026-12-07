# Copy to config.sh (git-ignored) and point at your LOCAL copies of the data.
# Nothing here should ever be committed with real paths to John's files.

# Near-T2T assembly. Diploid: set both haplotypes. Single/collapsed: set HAP1 only.
HAP1=/path/to/john_data/assembly/hap1.fa.gz
HAP2=/path/to/john_data/assembly/hap2.fa.gz

# Reference the 2019 VCF was called against, after any liftover. GRCh38 no-alt analysis set recommended.
REF=/path/to/ref/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna

# 2019 small-variant VCF (short-read). Must be on the same build and contig naming as REF.
OLD_VCF=/path/to/john_data/2019/john.vcf.gz

# Optional: 2019 SV calls, for truvari comparison (leave empty to skip)
OLD_SV_VCF=

# Optional but recommended: GIAB genome stratifications "all difficult regions" BED for GRCh38.
# Assembly-only calls inside these regions are the ones short reads most plausibly missed.
DIFFICULT_BED=

# Optional: dipcall's PAR BED (hs38.PAR.bed ships with dipcall). Needed for male samples.
DIPCALL_PAR=

THREADS=16
OUT=../results/t2t
SAMPLE=JOHN
