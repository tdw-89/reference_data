# Rendo et al. 2025 — ARGOS

[Paper and supplements](https://doi.org/10.1038/s41467-025-56301-2) · [Analysis repository](https://github.com/mschubert/ToxicGenes)

The authors analyzed 17 cancer cell lines across eight tumor types. The relevant measurements come from vehicle controls in open reading frame (ORF) screens. They track how the relative abundance of cells carrying each construct changed from the early time point after selection to the endpoint 14–21 days later. Loss of representation can reflect impaired proliferation or survival.

## Files

- `41467_2025_56301_MOESM4_ESM.xlsx` is Supplementary Data 1. It lists 343 genes classified as toxic, compensation calls in CCLE and TCGA, their intersection and nine ARGOS genes. The final ARGOS definition includes copy number and expression. We use none of these labels for scoring.
- `41467_2025_56301_MOESM7_ESM.xlsx` is Supplementary Data 4. Sheet 1 contains DMSO endpoint data. Sheet 2, `ORF_DMSO-ETP_2019-07`, has 17,255 construct barcodes and 12,753 distinct input gene labels, early and late log abundances and 16 supplied fold changes. Sheets 3 and 4 provide insert and ORF sizes, warnings, plasmid abundances and library assignments.
- `construct_mapping.tsv` retains every construct, both input gene labels, warning, HGNC matches and the inclusion flag. Join to the workbook by construct ID.
- `gene_log2fc.tsv` gives 11,434 genes, the count of retained constructs and median log2 change in each of 17 lines. The short cell labels follow the workbook.

## Interpretation and checks

For each line we subtract early (ETP) from late (DMSO) log abundance. The 16 published changes agree within 0.01 log2 units, up to floating-point rounding. WM266-4 has both measurements and no supplied difference. Hs936T has only ETP and is excluded.

Both the annotated gene and best match must resolve to the same HGNC ID. We exclude warnings about premature stops, frameshifts and mutated recombination sites. An untranslated V5 tag alone does not trigger exclusion. This retains 15,278 constructs. A missing score may reflect the filters. These summaries use medians and equal cell-line weights. The paper's pooled regression and toxicity calls answer a separate question. Cancer-specific effects and library representation can affect apparent sensitivity.
