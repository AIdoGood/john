#!/usr/bin/env bash
# Analyze John's near-T2T assembly for variants the 2019 short-read data could miss.
#
#   1. Align each haplotype to the reference (minimap2 asm5)
#   2. Call small variants (dipcall if installed, otherwise paftools.js call per haplotype)
#   3. Call structural variants (SVIM-asm)
#   4. Normalize and intersect with the 2019 VCF -> assembly-only variants
#   5. Annotate assembly-only calls with priority genes / difficult regions
#   6. Check the TNXB / RCCX module structure (classic short-read blind spot)
#
# Usage: cp config.example.sh config.sh && edit && bash run_t2t.sh [config.sh]
# All outputs land in $OUT (default ../results/t2t, git-ignored).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CFG="${1:-$HERE/config.sh}"
[[ -f "$CFG" ]] || { echo "Config $CFG not found. cp config.example.sh config.sh and edit it."; exit 1; }
# shellcheck disable=SC1090
source "$CFG"
cd "$HERE"
THREADS="${THREADS:-8}"; SAMPLE="${SAMPLE:-JOHN}"; OUT="${OUT:-../results/t2t}"
mkdir -p "$OUT"
LOG="$OUT/run.log"; exec > >(tee -a "$LOG") 2>&1
step() { echo -e "\n=== [$(date +%H:%M:%S)] $* ==="; }
need() { command -v "$1" >/dev/null || { echo "Missing tool: $1 (see environment.yml)"; exit 1; }; }

step "Checking tools and inputs"
for t in minimap2 samtools bcftools tabix bgzip python3; do need "$t"; done
PAFTOOLS="$(command -v paftools.js || true)"
HAVE_DIPCALL=0; command -v run-dipcall >/dev/null && HAVE_DIPCALL=1
HAVE_SVIM=0;    command -v svim-asm   >/dev/null && HAVE_SVIM=1
for f in "$HAP1" "$REF" "$OLD_VCF"; do [[ -s "$f" ]] || { echo "Not found: $f"; exit 1; }; done
DIPLOID=0; [[ -n "${HAP2:-}" && -s "${HAP2:-}" ]] && DIPLOID=1
[[ -s "$REF.fai" ]] || samtools faidx "$REF"
echo "diploid=$DIPLOID dipcall=$HAVE_DIPCALL svim-asm=$HAVE_SVIM paftools=${PAFTOOLS:-none}"

step "Checking that the 2019 VCF matches the reference build and contig names"
python3 check_build.py --vcf "$OLD_VCF" --fai "$REF.fai" | tee "$OUT/build_check.txt"
grep -q "^FATAL" "$OUT/build_check.txt" && { echo "Fix the build/contig mismatch first (see build_check.txt)."; exit 1; }

step "Aligning haplotypes to reference"
HAPS=(hap1); [[ $DIPLOID == 1 ]] && HAPS+=(hap2)
declare -A HAPFA=([hap1]="$HAP1" [hap2]="${HAP2:-}")
for h in "${HAPS[@]}"; do
  if [[ ! -s "$OUT/$h.paf.gz" ]]; then
    minimap2 -t "$THREADS" -cx asm5 --cs -r2k "$REF" "${HAPFA[$h]}" \
      | sort -k6,6 -k8,8n | gzip > "$OUT/$h.paf.gz"
  fi
  if [[ $HAVE_SVIM == 1 && ! -s "$OUT/$h.bam" ]]; then
    minimap2 -t "$THREADS" -ax asm5 --cs -r2k "$REF" "${HAPFA[$h]}" \
      | samtools sort -@ 4 -m 4G -o "$OUT/$h.bam" - && samtools index "$OUT/$h.bam"
  fi
done

step "Calling small variants from the assembly"
ASM_VCF="$OUT/asm.small.norm.vcf.gz"
if [[ $DIPLOID == 1 && $HAVE_DIPCALL == 1 ]]; then
  PAR_OPT=(); [[ -n "${DIPCALL_PAR:-}" ]] && PAR_OPT=(-x "$DIPCALL_PAR")
  run-dipcall -t "$THREADS" "${PAR_OPT[@]}" "$OUT/dip" "$REF" "$HAP1" "$HAP2" > "$OUT/dip.mak"
  make -j2 -f "$OUT/dip.mak"
  RAW="$OUT/dip.dip.vcf.gz"; CONF_BED="$OUT/dip.dip.bed"
else
  [[ -n "$PAFTOOLS" ]] || { echo "Need dipcall or paftools.js (ships with minimap2; also needs k8)"; exit 1; }
  echo "dipcall not available: calling each haplotype with paftools.js (haploid calls)"
  for h in "${HAPS[@]}"; do
    zcat "$OUT/$h.paf.gz" | paftools.js call -f "$REF" -L 10000 -l 1000 -s "${SAMPLE}_$h" - \
      | bcftools sort -Oz -o "$OUT/$h.vcf.gz" && tabix -f -p vcf "$OUT/$h.vcf.gz"
    # region each haplotype covers confidently (used to avoid calling "missing" where asm has gaps)
    zcat "$OUT/$h.paf.gz" | awk '$11>=10000{print $6"\t"$8"\t"$9}' > "$OUT/$h.cov.bed"
  done
  if [[ $DIPLOID == 1 ]]; then
    bcftools merge -m none -Oz -o "$OUT/asm.raw.vcf.gz" "$OUT/hap1.vcf.gz" "$OUT/hap2.vcf.gz"
  else
    cp "$OUT/hap1.vcf.gz" "$OUT/asm.raw.vcf.gz"
  fi
  RAW="$OUT/asm.raw.vcf.gz"; CONF_BED="$OUT/hap1.cov.bed"
fi
bcftools norm -f "$REF" -m -any "$RAW" -Ou | bcftools sort -Oz -o "$ASM_VCF"
tabix -f -p vcf "$ASM_VCF"

step "Normalizing the 2019 VCF"
OLD_NORM="$OUT/old2019.norm.vcf.gz"
bcftools norm -f "$REF" -m -any -c w "$OLD_VCF" -Ou 2>"$OUT/old_norm.warnings.txt" \
  | bcftools view -i 'GT="alt"' -Ou | bcftools sort -Oz -o "$OLD_NORM"
tabix -f -p vcf "$OLD_NORM"
echo "REF mismatches in 2019 VCF: $(grep -c 'REF_MISMATCH' "$OUT/old_norm.warnings.txt" || true)"

step "Intersecting: assembly-only vs 2019-only vs shared"
# Restrict to regions the assembly covers confidently so assembly gaps don't look like 'old-only'
bcftools isec -R "$CONF_BED" -p "$OUT/isec" "$ASM_VCF" "$OLD_NORM" 2>/dev/null \
  || bcftools isec -p "$OUT/isec" "$ASM_VCF" "$OLD_NORM"
# 0000 = assembly-only, 0001 = 2019-only, 0002 = shared
for i in 0000 0001 0002; do echo "$i: $(grep -vc '^#' "$OUT/isec/$i.vcf")"; done | tee "$OUT/isec_counts.txt"

if [[ $HAVE_SVIM == 1 ]]; then
  step "Calling structural variants with SVIM-asm"
  if [[ $DIPLOID == 1 ]]; then
    svim-asm diploid --sample "$SAMPLE" "$OUT/svim" "$OUT/hap1.bam" "$OUT/hap2.bam" "$REF"
  else
    svim-asm haploid --sample "$SAMPLE" "$OUT/svim" "$OUT/hap1.bam" "$REF"
  fi
  bcftools sort -Oz -o "$OUT/asm.sv.vcf.gz" "$OUT/svim/variants.vcf" && tabix -f -p vcf "$OUT/asm.sv.vcf.gz"
  if [[ -n "${OLD_SV_VCF:-}" && -s "$OLD_SV_VCF" ]] && command -v truvari >/dev/null; then
    truvari bench -b "$OLD_SV_VCF" -c "$OUT/asm.sv.vcf.gz" -f "$REF" -o "$OUT/truvari" --passonly || true
  fi
else
  echo "svim-asm not installed: skipping SV calls"
fi

step "Building priority-gene BED and annotating assembly-only calls"
PREFIX_OPT=(); head -1 "$REF.fai" | grep -q '^chr' && PREFIX_OPT=(--chr-prefix)
[[ -s "$OUT/priority_genes.bed" ]] || python3 fetch_gene_bed.py --build GRCh38 "${PREFIX_OPT[@]}" > "$OUT/priority_genes.bed"
SV_OPT=(); [[ -s "$OUT/asm.sv.vcf.gz" ]] && SV_OPT=(--sv-vcf "$OUT/asm.sv.vcf.gz")
DIFF_OPT=(); [[ -n "${DIFFICULT_BED:-}" && -s "${DIFFICULT_BED:-}" ]] && DIFF_OPT=(--difficult-bed "$DIFFICULT_BED")
python3 summarize_assembly_only.py \
  --asm-only "$OUT/isec/0000.vcf" --old-only "$OUT/isec/0001.vcf" --shared "$OUT/isec/0002.vcf" \
  --genes "$OUT/priority_genes.bed" "${DIFF_OPT[@]}" "${SV_OPT[@]}" --out "$OUT"

step "Checking TNXB / RCCX module structure per haplotype"
for h in "${HAPS[@]}"; do
  python3 rccx_check.py --paf "$OUT/$h.paf.gz" --genes "$OUT/priority_genes.bed" --label "$h"
done | tee "$OUT/rccx_report.txt"

step "Done. Start with $OUT/t2t_summary.md"
