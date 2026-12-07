# Comprehensive Synthesis & 2026 ClinVar Audit of the 2019 `Undiagnosed-1` Hackathon

**Contributor:** Berna, PhD (Medical Biology and Genetics — Independent Researcher, Türkiye)  
**Companion Document:** Complements `2019-ANALYSES.md` by incorporating full slide-deck reviews across all 12 teams from the June 2019 SV.AI `Undiagnosed-1` hackathon (`patient-hackathons/Undiagnosed-1`) and auditing key 2019 candidate variants against 2026 clinical and population databases.

*Disclaimer: This document is a research synthesis of historical open-science analyses and public variant databases. It is not medical advice and does not substitute for clinical evaluation.*

---

## 1. Methodological Overview Across All 12 Teams (2019)

* **Clinical NLP, Pedigree & Phenotype Trajectory:** *Toronto Hacktors (Clinical)*, *Dons*, *Human Learning Machine Learning (`uoftbiophysics`)*, *Crucigrama*
* **Rule-Based & Commercial Variant Filtering (`QIAGEN IVA`, `CRAVAT`, `bcbio`):** *Genobank*, *Dons*, *Thrive*, *AZGEN*, *Tenasity*
* **Multi-Omics & Metabolomics Integration:** *Too Big To Fail*, *Dons*, *Crucigrama*
* **Non-Coding, Splicing & Tissue-Specific Expression:** *Toronto Hacktors (Genomics)*, *Splicey*, *Dima Lituiev (Dons GI sub-analysis)*
* **Network Expansion & Early Structural Variant / Long-Read Assembly:** *Pheerz Phenomaps*, *Catch23*, *Thrive* (`Parliament2` & early `WTDBG2` ONT draft)

---

## 2. Concordant Findings Across Teams (Replicated Biological Axes)

| Biological Axis / Hypothesis | Overlapping Candidate Genes & Variants | Replicating Teams | Clinical & Molecular Genetics Relevance |
| :--- | :--- | :--- | :--- |
| **1. Hereditary Fructose Intolerance (HFI) & Carbohydrate Malabsorption** | ***ALDOB*** (`c.448G>C` / `p.Ala150Pro` / `rs1800546` & `c.488C>T` / `p.Ala163Val` in *trans*) | **Toronto Hacktors**, **Dons**, **Thrive** *(3 Teams)* | Strongest multi-team replication. Aligns with infantile onset of vomiting/food aversion at ~18 months, severe failure to thrive (<3rd–5th percentile), and family history (paternal half-sister diagnosed with HFI). |
| **2. Classic-Like / Hypermobile Ehlers-Danlos Syndrome (EDS)** | ***TNXB*** (Tenascin-X; `chr6:32,020,512` GRCh37 locus / `rs17207895` region) | **Genobank**, **Tenasity** *(2 Teams)* | Explains joint hypermobility, dislocations, chronic pain, and Tenascin-X–associated GI dysmotility (GERD, delayed gastric emptying, abdominal pain). |
| **3. Congenital Disorders of Glycosylation (CDG) & O-Glycosylation** | ***ALG9***, ***ALG11*** (`rs71436268`), ***GALNT3***, ***C1GALT1C1***, ***GALNT12***, ***PIGN*** | **Too Big To Fail**, **Tenasity**, **Thrive**, **Splicey** *(4 Teams)* | Independently flagged via Reactome enrichment (p = 3.42 × 10⁻¹¹), homozygous promoter/TFBS insertions (*ATP7B/ALG11*), SpliceAI, and metabolic mapping; links to hypotonia and FTT. |
| **4. Mitochondrial Bioenergetics & MNGIE Hypothesis** | ***POLG*** (`15:89876827-89876860`), ***RRM2B*** (`rs5893603`), ***TYMP***, ***SDHA*** (`rs112307877`) | **Crucigrama**, **Too Big To Fail**, **uoftbiophysics** *(3 Teams)* | Directly addresses the triad of gastroparesis, severe cachexia, and muscle weakness/fatigue via mtDNA maintenance and OXPHOS dysfunction. |
| **5. Lysosomal Storage & Autonomic Neuropathy / Visceral Pain** | ***GBA1 (GBA)*** (`p.Asn409Ser` / `rs76763715` + elevated plasma ceramide `acm402`), ***SCN5A***, ***WNK1*** | **Dons**, **Too Big To Fail**, **AZGEN**, **Tenasity** *(4 Teams)* | *GBA1* + elevated ceramide levels correlate with autonomic dysfunction (urinary hesitancy, gastroparesis, hyperhidrosis), supported by *WNK1* and *SCN5A* visceral pain/motility roles. |
| **6. Bile Acid, Lipid & Mucosal Barrier Dysfunction** | ***NR1H4***, ***SLC10A2***, ***MUC13***, ***A4GNT***, ***APOB***, ***ACADS / ACADSB*** | **Too Big To Fail**, **Dons (Lituiev)**, **Thrive**, **Splicey** *(4 Teams)* | Consistent with postprandial abdominal distension/pain, MCT/lipid intolerance, bile acid malabsorption, and GI mucosal vulnerability. |
| **7. Immune & Inflammatory Pathways** | ***HLA-B***, ***HLA-DRB1***, ***HLA-DQB1***, ***SAA1***, ***TLR6***, ***IL4R*** | **Crucigrama**, **Too Big To Fail**, **Thrive**, **Splicey**, **Dons** *(5 Teams)* | Aligns with chronically elevated histamine, IL-1β, CRP, and recurrent inflammatory manifestations. |
| **8. Technical Overlap (Background Noise)** | ***TTN*** (multiple heterozygous missense/stop-gain variants) | **Crucigrama**, **Tenasity**, **Thrive** *(3 Teams)* | **Methodological Artifact:** Due to the massive coding size of *TTN*, unfiltered scoring pipelines repeatedly ranked *TTN* at the top. |

---

## 3. Divergent / Team-Specific Findings (Unique Hypotheses)

| Team | Unique Hypothesis / Finding | Methodological Driver | Priority for 2026 Reanalysis & Near-T2T Assembly |
| :--- | :--- | :--- | :--- |
| **Too Big To Fail** | Chronic **Didodecyl Phthalate** accumulation & **Chr 8q21** (`8:85865408-103436006`) SVs | Sole team integrating Openome/Prodrome environmental/xenobiotic metabolomic peaks. | Evaluate whether phthalate retention is secondary to impaired lipid/peroxisomal metabolism. |
| **Toronto Hacktors (Genomics)** | Non-coding ***NEGR1*** gut eQTL (**`rs3101336`**, p < 1 × 10⁻¹³) | Intersected GTEx intestinal eQTLs with non-coding variants (`anno_epi_WGS.sh`). | Re-evaluate regulatory impact on body-weight homeostasis and severe leanness. |
| **uoftbiophysics (HLML)** | Early parasitic infection (*Schistosomiasis mansoni*) + ***TYMP* insertions** | Separated non-genetic symptom vectors from rare disease matrix (A₁–A₃). | **High Priority:** *TYMP* insertions were low-confidence in 2019 short reads; must be resolved in the 2026 near-T2T assembly. |
| **Dons (Dima Lituiev)** | ***TREH*** (17 kb del), ***MTTP*** (Abetalipoproteinemia), ***INSM1*** (25.8 kb del), ***HNF4A / PAX4*** | Filtered for 714 GI-enriched genes via Human Protein Atlas (HPA). | **High Priority:** Verify in T2T long reads whether large deletions in *MUC13*, *A4GNT*, *TREH*, and *INSM1* are true SVs or short-read alignment artifacts. |
| **Tenasity** | ***ATP7B / ALG11*** homozygous promoter/TFBS insertion (`chr13:52,585,246`) | Manual IGV inspection of homozygous regulatory insertions. | Assess secondary impact on copper-dependent lysyl oxidase (LOX) collagen cross-linking. |
| **AZGEN** | ***CPS1*** (urea cycle), ***SGCB / DYSF*** (limb-girdle muscular dystrophy) | Targeted `bcbio` cardio/neuro/pediatric gene panels on `hg19`. | Re-evaluate zygosity and carrier status against 2026 ClinVar criteria. |
| **Splicey** | Peroxisomal ***PEX5*** & complement regulator ***CD55*** splice candidates | Early GPU run of **SpliceAI** restricted to ~1,000 lipid/immune genes. | Re-score genome-wide using 2026 SpliceAI/Pangolin models and RNA-seq. |
| **Thrive** | **T-cell deficiency (SCID spectrum)** & 8 autoimmune neuropathies/endocrinopathies | UK Biobank phenotype matching & AARDA autoimmune disease survey. | Inspect TCR/IGH loci in the near-T2T assembly for structural rearrangements. |
| **Catch23 & Pheerz Phenomaps** | Catch23: SV+SNP intersection; Pheerz: Network hopping (547–885 genes) | Algorithmic/count-based frameworks without published gene shortlists. | Demonstrates high false-positive inflation in unconstrained network-hopping models. |

---

## 4. 2026 ClinVar & Population Frequency Audit of Key 2019 Candidate Variants

| Gene & Variant (2026 HGVS / rsID) | 2019 Hackathon Claim | 2026 ClinVar & AF Status | Medical Genetics Interpretation |
| :--- | :--- | :--- | :--- |
| ***ALDOB*** `NM_000035.4:c.448G>C` (`p.Ala150Pro`) — **`rs1800546`** | VUS (*Toronto Hacktors, Dons, Thrive*) | **Pathogenic / Likely pathogenic** (3★, 41 submitters; `gnomAD AF = 0.00319`) | **Confirmed Reclassification (VUS → Pathogenic):** Together with *trans* `p.Ala163Val`, confirms compound heterozygous Hereditary Fructose Intolerance (HFI). |
| ***GBA1*** `NM_000157.4:c.1226A>G` (`p.Asn409Ser`) — **`rs76763715`** | Gaucher / Ceramide candidate (*Dons, Too Big To Fail*) | **Pathogenic / Likely pathogenic; risk factor** (2★, 54 submitters; `gnomAD AF = 0.00191`) | **Autonomic / Sphingolipid Modifier:** Consistent with elevated plasma ceramide (`acm402`) and autonomic dysmotility features. |
| ***SDHA*** `NM_004168.4:c.1945_1946del` (`p.Leu649GlufsTer4`) — **`rs112307877`** | Mitochondrial frameshift (*Too Big To Fail*) | **Conflicting: VUS (6) / Likely pathogenic (1)** (1★; `gnomAD Exomes AF = 0.001%`) | **Monoallelic Carrier / Needs *Trans* Audit:** Rare truncating variant, but Complex II deficiency is autosomal recessive; requires screening the second *SDHA* allele in T2T. |
| ***TNXB*** `NM_001365276.2:c.9050A>G` (`p.Lys3017Arg`) — **`rs17207895`** | Locus tagged for heterozygous EDS frameshift (*Tenasity, Genobank*) | **Benign / Likely benign** (2★, 7/7 submitters — 100% Benign; `gnomAD AF = 0.02394` [~2.4%]) | **Locus Clarification / Pseudogene Audit Needed:** `rs17207895` (`chr6:32,020,512` GRCh37) is itself a common benign missense variant; the adjacent short-read IGV frameshift signal must be verified in the near-T2T assembly to exclude *TNXA* pseudogene misalignment. |
| ***RRM2B*** `NM_015713.5:c.48+215dup` (Alt: `p.Arg71fs`) — **`rs5893603`** | Mitochondrial frameshift (*Too Big To Fail, Crucigrama*) | **Benign** (2★, 2/2 submitters; `gnomAD AF = 0.07499` [~7.5%]) | **Transcript Isoform Artifact:** A common deep-intronic benign variant on the MANE Select transcript (`NM_015713.5`), misannotated as `p.Arg71fs` on a minor isoform (`NM_001172477.1`) in 2019. |
| ***ATP7B / ALG11*** locus — **`rs71436268`** | Homozygous promoter/TFBS insertion (*Tenasity*) | **Not in ClinVar** | Non-coding regulatory indel; requires RNA-seq expression validation rather than Mendelian classification. |
| ***NEGR1*** locus — **`rs3101336`** | Intestinal eQTL / leanness candidate (*Toronto Hacktors*) | **Not in ClinVar** | Common GWAS/eQTL polygenic modifier; not a monogenic disease variant. |

---

## 5. Priority Directions for Near-T2T Assembly & Multi-Omic Reanalysis (Tasks 3–5)

1. **Resolving Pseudogene & Repeat Blind Spots via Near-T2T (`T2T-CHM13v2.0`):** Audit the ***TNXB / RCCX*** locus (high homology with pseudogene *TNXA*) to distinguish true structural/gene-conversion events from alignment noise, and verify putative large GI deletions (*MUC13*, *TREH*, *A4GNT*, *INSM1*) and *TYMP* insertions.
2. **Haplotype Phasing (*Cis* vs. *Trans*) & Epigenetic Profiling:** Screen the opposite (*trans*) haplotype of ***SDHA*** for deep intronic or structural variants, and evaluate native long-read `5mC` promoter methylation across connective tissue, GI, and neuromuscular genes.
3. **Blended Phenotype Synthesis:** Integrate validated variants across extracellular matrix (*TNXB*), carbohydrate/lipid malabsorption (*ALDOB*, bile acid/mucin pathways), glycosylation (*ALG9/ALG11/GALNT3*), and bioenergetic/autonomic pathways (*SDHA*, *GBA1*/ceramide) into a testable clinical validation framework.
