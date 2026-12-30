# Human overexpression and growth sensitivity

Start with [sensitivity.tsv](derived/sensitivity.tsv) for continuous ranks or [consistent_hits.tsv](derived/consistent_hits.tsv) for the 61 genes in the most depleted tenth of **all three** open reading frame (ORF) studies. The metric estimates how consistently cells expressing a gene lose representation during competitive growth. A high score supports a growth effect under experimental overexpression. The experiments do not establish the effect of a 50% rise in protein abundance or the fitness cost of a third genomic copy.

## Study inventory

Each study directory contains a guide to the original sheets, identifiers, units, and exclusions. Counts refer to mapped genes with usable effects after processing.

| Study | Growth data | Genes | Role |
|---|---|---:|---|
| [Sack 2018](sack_2018/README.md) | HMEC, HPNE and IMR90 | 14,538 | ORF score |
| [Rendo 2025, ARGOS](argos_2025/README.md) | 17 cancer cell lines, vehicle controls | 11,434 | ORF score |
| [Naxerova 2021](naxerova_2021/README.md) | HUES64 embryonic stem cells | 11,454 | ORF score |
| [Gilbert 2014](gilbert_2014/README.md) | K562 CRISPR activation | 15,779 | External comparison |
| [Jo, BOGO v2](bogo_2025/README.md) | HeLa drug responses | — | Supplement only |

The score uses no chromatin, clinical association, copy number, evolutionary retention, or primate outcomes. The two epithelial screens and fibroblast screen together receive the same study weight as the 17 cancer screens. HUES64 shares an ORF library with Sack. Biological contexts vary, and technical biases can recur.

## How to use the score

1. Within each screen, rank genes by depletion. The most negative effect receives the largest percentile, computed as (average ascending rank of the negated effect − 0.5) / number measured. Ties share a rank.
2. Within each study, average available cell percentiles and convert that average to a percentile among measured genes in the study. Every study therefore has a comparable range. The percentile is on a 0–1 scale.
3. Average study percentiles with equal weights if at least two ORF studies are available. This gives `mean_pct` for **14,004 genes**. The mean is a ranking statistic. It is neither a probability nor a fold change. No unmeasured response is filled in.
4. Use `n_studies == 3` for the most comparable panel of **7,956 genes**. For broader coverage, compare within `panel` or account for panel membership. The 6,048 genes with two studies have different evidence. Rank 1 is strongest within a panel.

For an evolutionary test, select the human threshold before looking at primate chromatin. Keep all eligible families as a comparison group. Preserve missing scores and distinguish multiple copies of one ancestral gene from independent events.

## Table guide

All files below are in [derived/](derived/). Join on `hgnc_id`. Gene names are for display. NA denotes missing or inapplicable.

| File | Contents |
|---|---|
| [genes.tsv](derived/genes.tsv) | Snapshot of the 19,360-gene reference and identifier history from the existing intrinsic analysis |
| [screens.tsv](derived/screens.tsv) | One row per measured gene and cell screen. Effect is signed log2 change for ORFs or gamma for Gilbert. More negative effects produce higher depletion percentiles. |
| [sensitivity.tsv](derived/sensitivity.tsv) | One row per reference gene. Each pct field is a study percentile. Each n field counts observed cell screens. The panel, combined score, rank and study count exclude Gilbert. |
| [consistent_hits.tsv](derived/consistent_hits.tsv) | Subset with worst_pct, the lowest of the three ORF percentiles, at least 0.90. The threshold is exploratory. |
| [coverage.tsv](derived/coverage.tsv) and [panels.tsv](derived/panels.tsv) | Counts by cell and by combination of studies |
| [agreement.tsv](derived/agreement.tsv) | Pairwise Spearman correlations and upper-decile overlap on shared genes. Expected overlap uses observed margins under independence. |
| [held_out.tsv](derived/held_out.tsv) | Agreement between each study and the average of the others in the complete ORF panel. The Gilbert comparison uses all three ORF studies. |
| [sack_followup.tsv](derived/sack_followup.tsv) | Previous 356 Sack hits with follow-up evidence. Both new studies cover 179. Of these, 41 reach the upper decile in both. Missing either follow-up yields NA. |

The previous cutoff required median log2 change ≤ −1 and median signed −log10 P ≤ −3 in both HMEC and HPNE. The continuous Sack percentile uses all available Sack lines, including IMR90, so the two selections differ.

## What replicated?

Rank correlations between pairs of ORF studies are modest (0.115–0.275). Genes at the most depleted end agree more often than the background rate. For each row below, rank the complete panel by the mean of the other two ORF studies. Count how often the highest-ranked tenth also reaches the held-out study's top decile. The baseline uses the same 7,956 genes. It can differ from 10% because each percentile was defined on that study's full measured set.

| Held-out study | Among the highest-ranked 795 | Panel baseline |
|---|---:|---:|
| Sack | 26.5% | 6.8% |
| ARGOS | 22.0% | 7.4% |
| HUES64 | 23.0% | 9.6% |

The combined ORF score correlates only weakly with endogenous activation in K562 (Spearman 0.044 over 6,996 genes). Treat small differences in rank cautiously. The score describes the measured contexts. Variation in cell biology, clone quality, expression levels and protein turnover remains.

## Reproduction

[manifest.tsv](manifest.tsv) records the exact input sources, retrieval or snapshot date, file sizes and SHA-256 hashes. The new symbol mappings prioritize current HGNC symbols, then unambiguous previous names and aliases. Ambiguous matches at the preferred level remain unresolved. The scripts restore spreadsheet dates consistent with legacy MARCH and SEPT symbols. See the study tables for individual decisions.

Run from this directory. The R script rebuilds the analysis tables from the eight frozen inputs and overwrites generated TSVs. The Python check verifies the snapshots and recomputes score and shortlist checks. Tested with R 4.5.1, data.table 1.18.6.1, readxl 1.5.0.1 and Python 3.

```sh
Rscript --vanilla scripts/build.R
python3 scripts/verify.py
```
