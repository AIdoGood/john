#!/usr/bin/env bash
# Run before every commit: fails if anything staged looks like John's data or results.
# Usage (from the repo root): bash Variant2Phenome/check_no_data.sh
set -euo pipefail
bad=0
while IFS= read -r f; do
  [[ -z "$f" ]] && continue
  case "$f" in
    *.vcf|*.vcf.gz|*.bcf|*.bam|*.cram|*.fa|*.fasta|*.fa.gz|*.fasta.gz|*.paf|*.paf.gz|*.tbi|*.bai|*/results/*)
      echo "BLOCKED (data/results file): $f"; bad=1 ;;
  esac
  if [[ -f "$f" ]] && (( $(wc -c < "$f") > 1000000 )); then
    echo "BLOCKED (>1 MB, check it isn't data): $f"; bad=1
  fi
done < <(git diff --cached --name-only)
if (( bad )); then
  echo "Unstage with: git restore --staged <file>"; exit 1
fi
echo "OK: no data files staged."
