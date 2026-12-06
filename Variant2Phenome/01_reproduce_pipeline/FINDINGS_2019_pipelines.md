# 2019 Undiagnosed-1 pipelines: what they do and what breaks

Source: `patient-hackathons/Undiagnosed-1` at commit `7221dc4`. Every code file below was read in full.
This file describes public 2019 code only and contains no patient data.

## Which teams can be reproduced at all

Five team folders contain no code (write-ups or slides only): AZGEN, Genobank, TooBigToFail, tenasity
and thrive. Their analyses cannot be reproduced from the repository.

Code exists for Catch23, Crucigrama, TorontoHacktors, dons, pheerzphenomaps and splicey. Of these,
keyword counts pointed to Crucigrama and TorontoHacktors as the ones handling variants, and both were
read in full. Catch23, dons, pheerzphenomaps and splicey have not been reviewed yet.

## TorontoHacktors (`genomics/`)

**Stated goal:** a tool that prioritizes non-coding variants by combining annotation sources (README,
manuscript draft).

**What the code actually does:** three steps that join annotations onto chromosome 1 variants. No step
scores, filters or ranks variants, so the code does not prioritize anything yet.

1. `vcf_to_bed_CHR1.sh` converts the WGS DeepVariant VCF to BED, keeps chromosome 1 only, and attaches
   dbSNP 151 rsIDs with `bedtools intersect`.
2. `db_to_bed.sh` cuts four columns from a ClinVar `variant_summary` file (pre-filtered to chr1) and
   four from a pre-formatted GWAS file (EFO:0000589).
3. `final_join.R` merges ClinVar and GWAS by rsID and gene, joins that to the chr1 variants by rsID, then
   adds gut open-chromatin (Roadmap) and gut eQTL (GTEx v7) annotations by chromosome and position.

**What breaks:**

- **Build.** The manuscript draft states hg19 and UCSC dbSNP 151; the VCF uses unprefixed contigs
  (`1`, not `chr1`). John's new data is GRCh38 with `chr1` naming.
- **Silent empty output on GRCh38 data.** `grep "^1\s"` matches only unprefixed contigs, so a GRCh38
  `chr1` VCF yields zero variants with no error. The script then prepends `chr`, which would produce
  `chrchr1` if the filter were simply loosened.
- **Hard-coded paths.** Every input and output is under `/root/...` (the 2019 hackathon server),
  including the patient VCF.
- **Missing inputs and steps.**
  - The sorted dbSNP BED must already exist; its `sort` line is commented out.
  - The chr1-filtered ClinVar file, the formatted GWAS file, and both gut annotation files
    (`chr1_snps.gut.openchrom.txt`, `chr1_snps.gut.eQTL.txt`) are read but never created by any script
    in the folder. Only a commented-out `bedtools intersect` line hints at how the eQTL file was made.
- **Wrong working directory.** `db_to_bed.sh` writes to the current directory, but `final_join.R`
  reads from `/root/annot/db_to_bed/`.
- **R syntax error.** Line 65 of `final_join.R` ends with a stray `:`
  (`epi <- read.delim(epi,sep="\t",h=F,as.is=T):`). R joins it to the next line, so the script errors
  there even with every input present.
- **No output.** The final table (`x2`) is never written to disk or printed.
- **Position-only matching.** dbSNP rsIDs are attached by position overlap, not by allele, so a variant
  can inherit the rsID of a different allele at the same site. ClinVar is then joined by rsID alone.
- **Fragile column positions.** ClinVar and GWAS columns are selected by number (`$5,$7,$10,$14` and
  `$1,$3,$13,$15`). Any change to the source file layouts silently shifts them.
  - `uniq` only removes adjacent duplicates, and nothing filters ClinVar rows by assembly.
  - To verify: the current ClinVar `variant_summary` header, and whether the old TargetValidation.org
    API that produced the GWAS file still responds.
- **Windows line endings** on a Windows git checkout: the `.sh` files have CRLF endings, which bash on
  Linux or WSL rejects. This comes from the checkout, not the 2019 code; run `dos2unix` before running.

## Crucigrama

**What the code does:** two separate pieces.

**`Exome_DataAnalisys.ipynb`** is exploratory and does not prioritize variants.
- It downloads the exome VCF from a Google Cloud bucket in Colab, keeps PASS variants, and plots counts
  by chromosome, substitution word clouds and insertion/deletion counts.
- Its printed VCF header shows `assembly=b37`, so the 2019 exome is GRCh37.
- It depends on Colab authentication, the `gs://undiagnosed-patient-one-data` bucket, Python 3.6-era
  `vcfnp` (needs a Cython build), and `wordcloud`.

**The variant filter chain** is the actual prioritization pipeline: `getVariants.sh` →
(missing dedup step) → `ExtractGenes.py` / `ExtractFunctions.py` → `verify_genes_1st_pass.sh`.

1. `getVariants.sh` greps a VEP tab-delimited output file for 11 consequence terms (frameshift,
   in-frame indels, protein-altering, splice acceptor/donor, start/stop gained/lost/retained).
2. `ExtractGenes.py` reads the VEP `Extra` column (14th) for `SYMBOL=`, then attaches a GO term
   definition using GOA (`goa_human.gaf`) and `go.obo`.
3. `ExtractFunctions.py` does the same with HPO (`genes_to_phenotype`) and `hp.obo`.
4. `verify_genes_1st_pass.sh` greps the gene table for 16 named genes. Five are commented `#No`; the
   file does not say where the list came from.

**What breaks or is wrong:**

- **Missense variants are excluded.** `missense_variant` is not among the grep terms.
  `start_retained_variant` and `stop_retained_variant` are included, although they are usually
  synonymous.
- **No frequency filter.** Common variants pass if their consequence matches.
- **Loose matching.** `grep` matches the term anywhere on the line, not just in the Consequence column.
  A variant matching several terms is written several times (the file is named `...with.duplicates`).
- **Missing dedup step.** The step that turns that file into `vep.deleterious.vep.txt`, which both
  Python scripts take as input, is not in the repository. The VEP output file itself is named
  `UCqcWxeG4pF0tY8u.vep.txt`; how it was produced is not recorded.
- **One annotation per gene.** In both Python scripts, the loop over a gene's GO or HPO terms
  overwrites the result each time, so each gene keeps only its last annotation.
- **Genes silently dropped.** Genes absent from GOA (or HPO) are left out of the output; only a count is
  printed.
- **"Frequency" counts rows, not variants.** It counts VEP output rows: one per transcript, plus the
  grep duplicates.
- **Unused inputs required.** `ExtractFunctions.py` requires the GO files too, although it doesn't use
  them.
- **Fragile .obo parsing.** Definitions are parsed with `split(':')[1]`, which truncates any definition
  containing a colon.
- **HPO file format (to verify).** The script expects the 2019 `ALL_SOURCES_ALL_FREQUENCIES_genes_to_phenotype.txt`
  layout (gene symbol in column 2, HPO ID in column 4). If the current HPO file puts a different field
  in column 4, every lookup misses and the output is empty with no error. Check the header of the
  current release before rerunning.
- **Substring matching in the check script.** `grep TH` matches every gene symbol containing "TH", and
  `grep TTN` also matches TTN-AS1.

## Recommendation

Reproduce the **Crucigrama filter chain**.
- It is the only reviewed code that actually filters variants and links genes to phenotypes.
- Apart from the patient VEP file, its inputs (GO, GOA, HPO) are public.
- It is pure Python and shell, so it runs on any laptop.
- To run it on John's new GRCh38 data, it needs either VEP annotation of the new VCF or a small port to
  the `bcftools csq` annotations in `john.csq.vcf.gz`.

The TorontoHacktors code needs four undocumented intermediate files, bedtools, R and an hg19 dbSNP
dump. Even fully fixed, it would annotate chromosome 1 only and rank nothing.
