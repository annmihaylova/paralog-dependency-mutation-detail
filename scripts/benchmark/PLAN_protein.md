# Protein of gene A: analysis plan

Fixed on 2026-12-02, before any proteomics data were downloaded. Changes after that go to "Deviations", with the
date and the reason.

## Why

`PLAN_zygosity.md` showed that the paralog dependency follows biallelic loss of A and that DepMap status 2 is a good
proxy for it. The mechanistic reading is "no functional A protein → the cell needs B". So far only mRNA of A was
seen (lower in homozygous truncating lines, consistent with NMD). This step checks the protein.

## Data

- Primary: ProCan-DepMapSanger (Gonçalves et al., Cancer Cell 2022; DIA-MS, 949 lines, 8,498 proteins), file
  `Proteomics_20250211.zip` from Cell Model Passports (https://cog.sanger.ac.uk/cmp/download/Proteomics_20250211.zip).
  Lines matched by `SangerModelID` in the 26Q3 `Model.csv`.
- Replication: CCLE proteomics (Nusinow et al., Cell 2020; TMT, 375 lines), file
  `protein_quant_current_normalized.csv.gz` (https://gygi.hms.harvard.edu/data/ccle/protein_quant_current_normalized.csv.gz).
  Lines matched by `CCLEName`.
- Everything else: DepMap 26Q3 and the zygosity classes of `PLAN_zygosity.md`.
- Protein values are used as provided (log scale), then z-scored per protein against the wild-type lines of the
  same dataset. Where a protein has several entries (isoforms or protein groups), the one with the most quantified
  lines is used. Missing values are treated as missing, not as zero (in DIA and TMT data, "not detected" is not a
  measured absence); the fraction of missing values by class is reported separately.

## Genes and lines

Genes A of the 5 signal pairs plus CREBBP (the 6 genes of the zygosity step). For each dataset, a gene is analysed
if its protein is quantified in ≥ 5 status-1 and ≥ 5 status-2 lines.

## Analyses

- P1, protein by status: per gene, `protein_z ~ status_factor + lineage_group` on lines with protein data
  (cluster-robust SE by PatientID); one-sided test β(status 2) < β(status 1). Pooled by inverse-variance weights,
  descriptive.
- P2, protein by zygosity class: mean protein z in wt / mono / possible_bi / bi; per gene, one-sided test
  bi < mono; position of possible_bi between mono and bi, as in Z2.
- P3, does protein of A explain the dependency: per signal pair, among lines with protein data,
  `effect_B ~ status_factor + expression_A + lineage_group` versus the same plus `protein_z`; change in β(status 2)
  and the coefficient of protein_z with its interval. Descriptive (small n).
- P4, missingness: fraction of lines without a protein value by status, per gene and dataset.
- P5, replication: P1 and P2 in the CCLE dataset.

Pre-specified reading:
- "Status 2 means loss of A protein" if β(status 2) < β(status 1) with one-sided p < 0.05 in ≥ 4 of the analysable
  genes in ProCan and the pooled difference is negative with a 95% interval excluding 0.
- "Possible-bi lines keep protein" if their pooled position is below 0.5 with an interval excluding 1.
- P3 is reported without a pass/fail reading.

Seed 20261205.

## Deviations

1. **2026-12-02, exploratory test added after the run.** In ProCan, the protein of A is missing far more often in
   status-2 lines than in wild-type lines (P4). Because the plan drops missing values, ProCan kept only 2 analysable
   genes and the primary reading could not pass. A one-sided Fisher test of missingness (status 2 vs 0 and vs 1)
   was added and is reported as exploratory. The primary reading is reported as pre-specified (not met).
   EP300 is not in ProCan at all, and CREBBP is missing in 90% of wild-type lines there.
