#!/usr/bin/env bash
# Run the whole analysis for one patient on an HPC (Slurm) or any Linux machine.
# Step A needs internet (ClinVar/gnomAD/Ensembl APIs); steps B-D do not.
#
#   bash run_all_hpc.sh internet   # on a node WITH internet (often the login node; it is light: ~1 request/s)
#   sbatch run_all_hpc.sh          # steps B-D as a batch job (or: bash run_all_hpc.sh compute)
#
# Edit the paths below (or set them as environment variables). PRIVATE holds the patient's candidate lists and receives all results;
# it must NOT be inside the git repository.
#SBATCH -J variant2phenome
#SBATCH -p short              # change to a partition that exists on your cluster (check: sinfo)
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 03:00:00
#SBATCH -o variant2phenome-%j.log
set -euo pipefail
CODE=${CODE:-$HOME/john/Variant2Phenome}
PRIVATE=${PRIVATE:-$HOME/john/private}  # outside the git repo
DATA=${DATA:-$HOME/john/data}           # john.dip.vcf.gz, john.dip.bed, john.sv50.vcf.gz, hifi/ont sniffles
RECORDS=${RECORDS:-$DATA/records.pdf}
SUMMARY=${SUMMARY:-$DATA/summary.pdf}
OBO=${OBO:-$DATA/hp.obo}
MODE=${1:-compute}

if [[ "$MODE" == internet ]]; then
  echo "== A. ClinVar / gnomAD / Ensembl re-check (needs internet)"
  curl -s -o /dev/null -w "Ensembl reachable: HTTP %{http_code}\n" https://rest.ensembl.org/info/ping
  python "$CODE/02_recheck_candidates/recheck_variants.py" "$PRIVATE/candidates_main_grch38.tsv" --build GRCh38 --out "$PRIVATE/recheck"
  python "$CODE/02_recheck_candidates/recheck_variants.py" "$PRIVATE/candidates_remaining_grch37.tsv" --build GRCh37 --out "$PRIVATE/recheck"
  [[ -s "$OBO" ]] || curl -L -o "$OBO" https://github.com/obophenotype/human-phenotype-ontology/releases/latest/download/hp.obo
  exit 0
fi

echo "== B. Long-read analysis"
python "$CODE/03_t2t_analysis/analyze_longread_calls.py" \
  --dip "$DATA/john.dip.vcf.gz" --bed "$DATA/john.dip.bed" --asm-sv "$DATA/john.sv50.vcf.gz" \
  --hifi "$DATA/hifi.sniffles.vcf.gz" --ont "$DATA/ont.sniffles.vcf.gz" \
  --candidates "$PRIVATE/candidates_grch38.tsv" --regions "$PRIVATE/regions_grch38.tsv" --out "$PRIVATE/results"

echo "== C. OCR + HPO terms"
bash "$CODE/04_phenotype/ocr_records.sh" "$RECORDS" "$PRIVATE/ocr_records"
bash "$CODE/04_phenotype/ocr_records.sh" "$SUMMARY" "$PRIVATE/ocr_summary"
PT=${PAGE_TYPES:-}   # set PAGE_TYPES privately, e.g. "1-2:patient-written,30-60:lab" (layout of your own records)
LEX=${LEXICON:-$PRIVATE/hpo_lexicon.tsv}   # private, case-tuned term list; examples are used if missing
LEXARG=(); [[ -s "$LEX" ]] && LEXARG=(--lexicon "$LEX")
python "$CODE/04_phenotype/hpo_extract.py" "$PRIVATE/ocr_records/txt" "${LEXARG[@]}" --doc "records" --page-types "$PT" --out "$PRIVATE/hpo_records"
python "$CODE/04_phenotype/hpo_extract.py" "$PRIVATE/ocr_summary/txt" "${LEXARG[@]}" --doc "summary" --page-types "1-4:patient-written" --out "$PRIVATE/hpo_summary"
if [[ -s "$OBO" ]]; then
  (cd "$CODE/04_phenotype" && python validate_hpo.py "$OBO" --terms "$PRIVATE/hpo_records/hpo_terms.tsv" --out "$PRIVATE/hpo_records/hpo_validation.tsv") || true
else
  echo "hp.obo missing: run 'bash run_all_hpc.sh internet' first"; fi

echo "== D. Report"
python "$PRIVATE/build_report.py" --work "$PRIVATE" --out "$PRIVATE/research_summary_DRAFT.pdf"
echo "Done. Read $PRIVATE/research_summary_DRAFT.pdf before sharing it."
