# Variant2Phenome: Sundai Hack 152

Team Variant2Phenome (AIdoGood volunteer: AleenaI20).

Code for three tasks from the [John project](https://github.com/AIdoGood/john):

| Folder | Task |
|---|---|
| `01_reproduce_pipeline/` | Reproduce one 2019 team's variant-prioritization pipeline and report what breaks |
| `02_recheck_candidates/` | Re-check the 2019 candidate variants against current ClinVar, gnomAD v4 and Ensembl VEP |
| `03_t2t_analysis/` | Analyze the near-T2T assembly for variants the 2019 data could miss |
| `04_phenotype/` | Turn clinical notes into HPO terms, citing the source page and flagging uncertain mentions |

**Data rule:** this repo is public. John's data and anything derived from it stay on your machine.
Every script writes to `results/`, which is git-ignored. Run `bash Variant2Phenome/check_no_data.sh`
before each commit. Share findings through Research to the People.

## Run everything on an HPC (Slurm)

`run_all_hpc.sh` runs all steps for one patient. Step A needs internet (ClinVar, gnomAD, Ensembl);
steps B-D (long-read analysis, OCR + HPO, report) do not. Patient inputs and all results live in a
separate PRIVATE folder outside this repository.

```bash
bash run_all_hpc.sh internet   # on a node with internet access
sbatch run_all_hpc.sh          # everything else as a batch job
```

## Setup

```bash
conda env create -f environment.yml
conda activate john-sundai152
```

## 1. Reproduce a 2019 pipeline

```bash
cd 01_reproduce_pipeline
git clone https://github.com/patient-hackathons/Undiagnosed-1.git
python audit_team.py --repo Undiagnosed-1 --list               # which teams have code
python audit_team.py --repo Undiagnosed-1 --team <TEAM>        # static audit
python audit_team.py --repo Undiagnosed-1 --team <TEAM> --run --data-dir /path/to/john_data --check-urls
```

The report (`results/reproduce_report_<TEAM>.md`) lists Python 2 syntax, missing packages, APIs removed
from pandas/numpy/scikit-learn, hard-coded laptop/DNAnexus/cloud paths, missing external tools, the
reference build assumed, dead URLs, and the first error each script hits. Fix them one at a time,
note each fix, and compare the outputs with the team's 2019 slides. The generic findings (what broke
and why) can go in a PR; anything echoing John's data cannot.

## 2. Re-check 2019 candidates

```bash
cd 02_recheck_candidates
cp candidates.example.tsv candidates.tsv   # add every candidate from the team folders / issue #2
python recheck_variants.py candidates.tsv  # optional: export NCBI_API_KEY=... (faster)
```

Per variant: MANE transcript and HGVS, consequence, CADD/REVEL/AlphaMissense/SpliceAI (where
Ensembl provides them), current ClinVar classification and review status, gnomAD v4 counts and
homozygotes, plus flags (too common, now benign, absent from gnomAD, no MANE hit).

## 3. Near-T2T assembly

**Quick path (uses the organizers' processed files; pure Python, ~15 s):**

```bash
python 03_t2t_analysis/analyze_longread_calls.py \
  --dip john.dip.vcf.gz --bed john.dip.bed --asm-sv john.sv50.vcf.gz \
  --hifi hifi.sniffles.vcf.gz --ont ont.sniffles.vcf.gz \
  --candidates my_candidates_grch38.tsv --regions my_regions_grch38.tsv --out results/longread
```

Reports small-variant stats, whether each candidate is present and on which haplotype (cis/trans
for pairs in one gene), SV counts and HiFi/ONT support for each assembly SV, and per-region
confident coverage and SVs (e.g. TNXB/TNXA). Candidate and region files are TSVs with GRCh38
coordinates; keep them out of git if they list John's variants.

**Full path (from the raw assembly FASTAs):**

```bash
cd 03_t2t_analysis
cp config.example.sh config.sh   # point at local assembly, reference, 2019 VCF
bash run_t2t.sh
```

Steps: build/contig check of the 2019 VCF (GRCh37 vs GRCh38 is a likely break) → minimap2 alignment
of each haplotype → small variants (dipcall, or paftools.js) → SVs (SVIM-asm) → `bcftools isec`
against the 2019 VCF inside assembly-covered regions → assembly-only calls in EDS genes, 2019
candidate genes and paralog-rich genes, with GIAB difficult-region overlap → TNXB/RCCX module
structure per haplotype (TNXA/TNXB chimeras and module copy changes are a short-read blind spot,
and two 2019 teams flagged TNXB).

Assembly-only calls include assembly errors and variants the 2019 pipeline filtered out; confirm
each lead in long-read alignments before reporting it.

## 4. Phenotype (HPO) from clinical records

```bash
bash 04_phenotype/ocr_records.sh records.pdf results/ocr          # scanned PDF -> p-001.txt ...
python 04_phenotype/hpo_extract.py results/ocr/txt --doc "records" \
  --page-types "1-2:patient-written,30-60:lab" --out results/hpo
python 04_phenotype/validate_hpo.py hp.obo --terms results/hpo/hpo_terms.tsv
```

The term list (HPO ID, name, regex) is read from `04_phenotype/lexicon.tsv`, which is git-ignored, or from
`--lexicon`. A lexicon tuned on a patient's records describes that patient's phenotype, so keep it private;
`lexicon.example.tsv` shows the format with five generic terms, which are also used when no lexicon is given.

Each mention keeps its page and sentence, with flags for negation, family history (excluded),
descriptions of other patients or diseases (excluded), historical and uncertain wording, and
the source type. Every lexicon ID is marked web-verified or unverified; run `validate_hpo.py`
against the current `hp.obo` before any clinical use. Pattern matching misses unusual phrasing,
so a person must review the output.

*Research, not medical advice.*
