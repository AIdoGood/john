# Candidate genes, one copy at a time (Sundai Hack 152)

By Wilson Wu ([@wilsonwu-ai](https://github.com/wilsonwu-ai)), built at Sundai Hack 152 at the Harvard i-lab on
December 6, 2026. Source and history: [wilsonwu-ai/sundai-hack-152](https://github.com/wilsonwu-ai/sundai-hack-152)
(MIT). Write-up: [John's genome check](https://wilsonwu-ai.github.io/sundai-hack-152/john.html).

This folder holds code only. It contains none of John's data and no result derived from it.

## What it answers

For each gene you name (built for the 2019 candidates TNXB, ALDOB and TTN), using the near-T2T assembly's phased
calls:

1. **Does either copy carry a damaging change?** A premature stop, a frameshift, a broken splice site, or an allele
   ClinVar classifies as pathogenic or likely pathogenic.
2. **Do both copies?** That is what a recessive condition needs; two changes on the same copy do not count twice.
3. **Is each call in confident sequence?** Every call and every coding base is checked against `john.dip.bed`, and
   the report gives each gene's coverage, so "nothing found" means something.
4. **What does ClinVar say today?** The exact allele is looked up in a local ClinVar VCF, so no variant leaves the
   machine.
5. **Is a large rearrangement hiding?** Structural variants from `john.sv50.vcf.gz` and both Sniffles callsets are
   tested against the exons. For TNXB, events of 20 kb or more in the RCCX region are classified by their
   breakpoints: a TNXA-to-TNXB deletion is the fusion that disables TNXB, CYP21A1P-to-CYP21A2 is the classic
   CYP21A2 fusion, and C4A-to-C4B removes one module and leaves the genes intact.

## Run

```
python -I fetch_genes.py ALDOB TTN TNXB CYP21A2 C4A C4B TNXA CYP21A1P --out genes.json
python -I john_check.py --csq john.csq.vcf.gz --bed john.dip.bed --sv-assembly john.sv50.vcf.gz \
    --sv-reads hifi=hifi.sniffles.vcf.gz --sv-reads ont=ont.sniffles.vcf.gz \
    --clinvar clinvar.vcf.gz --annotation genes.json --genes ALDOB,TTN,TNXB --out out/check-1
```

- Case files: request access on [John's case page](https://researchtothepeople.notion.site/john).
- ClinVar: the GRCh38 VCF from https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz
- `fetch_genes.py` sends only gene symbols to the Ensembl REST API. `john_check.py` runs offline with the Python
  standard library, writes `report.md` and `results.json`, and refuses to overwrite an existing `--out`.
- `--genes` takes any symbols in `genes.json`, so the same check can sweep a wider panel.

## How it reads the data

- **Consequence per copy.** `john.csq.vcf.gz` carries a haplotype-aware bcftools/csq annotation. FORMAT/BCSQ is a
  bitmask that interleaves the two haplotypes (bit 2i: first copy, bit 2i+1: second copy of consequence i). One
  integer holds a limited number of consequences, so on genes with many transcripts (TTN) later entries have no
  bit. Since every listed consequence applies to at least one copy, an entry with no bit takes its copy from the
  genotype instead, and the report marks those rows.
- **Canonical transcript.** The headline consequence uses Ensembl's canonical transcript; a worse consequence on
  another transcript is shown beside it.
- **ClinVar matching.** Single-base changes match exactly. An insertion or deletion also matches when the same
  sequence is changed nearby (the same event written at another place in a repeat); those matches are labeled.
- **Verdict.** Damaging: a high-impact change on the canonical transcript, a ClinVar pathogenic allele, or an
  assembly deletion that removes coding exons. Uncertain: missense or in-frame changes, ClinVar uncertain or
  conflicting. ClinVar benign alleles are counted, not tabled.

## Tests

```
python -m pytest -q
```

Three tests on made-up genes, positions and alleles: the bitmask decoding and its genotype fallback, shifted-indel
matching, and a full run (verdicts, confident-region coverage, ClinVar matching, the RCCX fusion call, read-based
structural variants, and the refusal to overwrite a run).

## Caveats

- Copy 1 and copy 2 are the assembly's haplotypes; whether they are maternal or paternal is not known here.
- No population frequencies (gnomAD) are used. A missense change without a ClinVar record is listed as uncertain.
- Read-based structural variant calls are unphased unless marked.
- Every finding is a hypothesis with its evidence, for clinicians and geneticists to review, not a diagnosis.
- Never commit outputs: results derived from John's genome go to the case team through Research to the People.
