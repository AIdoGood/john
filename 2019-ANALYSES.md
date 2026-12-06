# What the 2019 teams found

Twelve teams worked on John's case at the June 2019 SV.AI Undiagnosed-1 hackathon. Their code and write-ups are at [patient-hackathons/Undiagnosed-1](https://github.com/patient-hackathons/Undiagnosed-1). This reviews what each team's own write-up actually says, read directly from that repo. Several teams left slides or a Google Doc as their only record, those aren't reproduced here since the content wasn't readable from this pass, and are noted as such rather than guessed at.

This is a summary of other people's 2019 work, not a new finding, and not medical advice.

## Concrete leads

**Toronto Hacktors (clinical team): possible hereditary fructose intolerance (HFI), partially explained**

Built a visual timeline of John's medical history from his records (a pedigree and a chronological event log), then compared the pattern against known conditions. They found John's history overlaps with HFI, and noted compound heterozygous variants in ALDOB (the gene HFI is caused by): a known pathogenic variant (c.488 C>T) and a variant of uncertain significance (c.448 G>C). John's paternal half-sister has a confirmed HFI diagnosis, which the team suspects means she carries the same c.488 C>T variant.

Their own open question: even granting HFI, this didn't explain why it stayed undiagnosed through a UCSF dietary intervention. Their suggested explanation was co-occurring, separate GI issues (IBS, noted in several family members) rather than HFI alone, and they ruled out lactose intolerance by genotype (John is homozygous reference at rs4988235).

Their stated follow-ups, still open:
- Confirm John and his half-sister share the c.488 C>T variant
- Check whether John's brother carries it (they predict not)
- Run an enzymatic assay on the c.448 G>C variant to see if it actually impairs ALDOB function
- Try dietary changes addressing both fructose and lactose together

**AZGEN: four candidate genes tied to specific symptoms**

Ran John's carrier, exome, pediatric, and cardio/neuro data through their internal pipeline (bwa alignment against hg19, vardict for variant calling, seq2C for copy number) and cross-referenced calls against symptoms. Four genes came up aligned to specific complaints: CPS1 (vomiting after feeding in infancy), SCN5A (abdominal/visceral pain), SGCB/DYSF (pelvic/knee pain), SP110/STAT1 (fungal infections). Their own caveat: treatments for the related diseases are mostly still research-stage or early clinical, so they could not reach a conclusion on treatment options, only candidate genes.

## Hypotheses raised, not resolved by their own write-up

**Dons: three working hypotheses, no stated findings**

From symptom review, Dons proposed three directions: brainstem-area dysfunction (nausea, temperature regulation, delayed gastric emptying), a probable collagen disorder, and a probable lysosomal storage disease. They ran IGV and CRAVAT/CHASM variant scoring plus Ingenuity Variant Analysis against these hypotheses, but their own write-up's "Findings & suggestion for next steps" section is empty, no conclusion is recorded.

**Toronto Hacktors (genomics team): noncoding-variant pipeline, no specific variant reported**

Built a pipeline to prioritize noncoding variants (50-80% of genetic associations fall outside or in intronic regions) by combining gut-tissue chromatin state data (Roadmap Epigenomics), gut eQTLs (GTEx), and GWAS associations for metabolic disorders, applied to both short-read (DeepVariant) and PacBio long-read (pbmm2/pbsv) data, with SpliceAI for splice-impact prediction. Their manuscript draft documents the method in detail but does not report a specific causal variant found. They frame cross-database integration itself as the hard, unsolved part.

**Pheerz Phenomaps and Thrive: pathway and UK Biobank enrichment, no stated causal gene**

Both teams filtered WGS variants against population databases (1000 Genomes, ExAC, gnomAD, NHLBI ESP), then ran pathway/gene-set enrichment (KEGG, DAVID, UK Biobank disorder associations). Pheerz additionally attempted long-read (Oxford Nanopore) variant calling, marked "TBD" in their own notes. Neither write-up names a specific candidate gene as a conclusion, both describe methodology and enrichment results without a stated diagnosis-level finding.

## Not reviewed here

Catch23, Crucigrama, Genobank, HLML, TooBigToFail, Splicey, and Tenasity left only slide decks, a Google Doc, or a Dropbox link as their record, with no findings written out as text in the repository itself. Someone with access to those slides could extend this summary; this pass only covers what was readable directly from the repo.

## Open questions worth a current look

These come directly from gaps the 2019 teams themselves left open, not new speculation:

1. Was the ALDOB c.488 C>T / c.448 G>C compound heterozygosity in John ever confirmed against his half-sister's genotype, and would an enzymatic assay on the VUS actually show impaired function? (Toronto Hacktors clinical team's own stated next step, apparently never followed up.)
2. Do any of AZGEN's four candidate genes (CPS1, SCN5A, SGCB/DYSF, SP110/STAT1) hold up against current ClinVar and gnomAD population frequencies six years later? None of the 2019 teams re-checked these against today's databases.
3. Toronto's noncoding-variant pipeline and the pathway-enrichment approaches (Pheerz, Thrive) never converged on a specific candidate. Re-running that style of analysis against the new near-T2T assembly, now that long-read structural variant calling has improved substantially since 2019, could cover ground the original PacBio attempt only got partway through.
4. No 2019 team's write-up mentions Ehlers-Danlos syndrome itself as a genetic target, despite it being John's existing diagnosis. Whether any variant in a known EDS-associated collagen gene (COL5A1, COL5A2, COL1A1, COL1A2, or the other EDS-subtype genes) was ever checked against his data isn't documented anywhere in this repo.
