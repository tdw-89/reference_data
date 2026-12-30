# Sack et al. 2018 — epithelial cells and fibroblasts

[Paper and supplements](https://doi.org/10.1016/j.cell.2018.02.037) · [Existing local preprocessing](../../intrinsic/scripts/07_sack.R)

`Sack-supplement-Table_S2.xlsx` and `sack.tsv` are snapshots of the existing workbook and processed gene table under `../../intrinsic/`. They preserve the mapping used in earlier primate analyses.

Tables S2B and S2C report open reading frame (ORF) clone abundance changes in human mammary epithelial cells (HMEC) and pancreatic nestin-expressing cells (HPNE). Library 1 also covers IMR90 fibroblasts. The earlier pipeline matched Entrez IDs and symbols, corrected spreadsheet dates and dropped rows with invalid gene labels. It pooled libraries and took separate medians across clones for each measurement and cell line.

- `sack_l2fc_*` measures log2 change in relative clone abundance. Negative values indicate depletion. We use this signed measurement to rank genes.
- `sack_slogp_*` is signed −log10 P. Negative values indicate depletion. A median across clones is a descriptive statistic, not a combined significance test.
- `sack_n_orfs` counts mapped clones across the libraries.

At least one fold change is available for 14,538 genes, including 14,338 in HMEC, 14,376 in HPNE and 9,389 in IMR90. We give available cell lines equal weight within Sack. The earlier two-cell cutoff is preserved in the [follow-up table](../derived/sack_followup.tsv). Large clone effects, delivery differences, and limited coverage of long proteins can influence the ranking.
