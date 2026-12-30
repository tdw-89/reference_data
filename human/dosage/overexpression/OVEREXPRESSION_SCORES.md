# Overexpression magnitude and agreement

[Gene scores](derived/overexpression_scores.tsv) · [Held-out comparisons](derived/overexpression_validation.tsv) · [Study guides and input processing](README.md)

**Use magnitude to rank genes and agreement to describe how much their positions differ across studies.** To compare all three studies on the same genes, filter to `n_studies == 3`. The table covers all 15,466 HGNC genes with a measurement in at least one of Sack, ARGOS or HUES64 stem cells. Gilbert does not contribute.

## Reading a row

- `magnitude` is the arithmetic mean of the available study percentiles on a 0–1 scale. Higher values indicate stronger relative growth inhibition upon overexpression. A mean of 0.90 says the gene averaged the 90th percentile. It does not imply 90% growth inhibition or establish the effect of adding a genomic copy.
- `agreement` is one minus the difference between the highest and lowest available percentiles. A score of 0.95 means the most distant ranks are five percentile points apart. Agreement can be high for consistently weak effects, too. It measures similarity of ranks, not the probability a result is correct.
- `pct_sack`, `pct_argos` and `pct_hesc` show the underlying percentiles. Each study gets one vote. The corresponding `n_*` columns count cell screens. `n_studies` counts studies and `panel` names them. Join on `hgnc_id`. Rank 1 is the highest magnitude within a panel, with ties assigned the average rank.

For instance, ANXA2R ranks at 98.1, 98.8 and 93.7 on a 100-point scale. Its magnitude is 0.969 and agreement is 0.949. PROP1 has two values, 99.3 and 95.3. ARGOS is missing, so its agreement describes just that pair.

## Coverage and interpretation

| Studies | Genes | Median agreement |
|---|---:|---:|
| Three | 7,956 | 0.579 |
| Two | 6,048 | 0.767 |
| One | 1,462 | NA |

With one study the magnitude is its percentile and agreement is unavailable. With two or three studies magnitude reproduces `mean_pct` in [sensitivity.tsv](derived/sensitivity.tsv). Missing studies never count as zero.

A third measurement can widen the observed range. Extreme means also constrain the range mathematically. Compare agreement within a panel and at similar magnitudes. Avoid weighting magnitude by agreement. For a strict shortlist, the [61 consistent hits](derived/consistent_hits.tsv) reached the upper decile of each study separately.

## How well do ranks transfer?

Among the 7,956 complete cases, hold out one study, rank by the remaining two, and measure the fraction of selected genes in the held-out study's most depleted tenth. The threshold uses the held-out study's entire measured gene set. Results below average across the three choices of held-out study.

| Ranking rule | Top 1% | Top 5% | Top 10% |
|---|---:|---:|---:|
| Mean percentile | 48.9% | 31.2% | 23.9% |
| Lower percentile | 46.0% | 29.0% | 22.5% |
| Mean × agreement | 44.7% | 28.3% | 21.4% |
| 0.5 + (mean − 0.5) × agreement | 46.4% | 29.1% | 22.8% |

These are descriptive checks. The three comparisons reuse genes, and Sack and HUES64 share a library. Differences may reflect cell biology or measurement quality. The check evaluates whether a high rank transfers to another screen.

## Rebuild

From the overexpression directory run `Rscript --vanilla scripts/overexpression_scores.R` after the main build. The script reads the existing sensitivity table and writes only the two tables linked above. It requires R and data.table.
