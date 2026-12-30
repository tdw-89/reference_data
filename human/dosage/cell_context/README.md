# Human LCL and fibroblast context

[gene_context.tsv](gene_context.tsv) contains one row per Collins GRCh37 `gene`
(18,641 autosomal genes). [wgbs_promoters.tsv](wgbs_promoters.tsv) adds
whole-genome methylation across tissues for the same gene list. Both are summaries of published calls, not model
predictions. No reads were aligned and no peaks or methylation were called here.

```julia
using CSV, DataFrames
path = joinpath(ENV["REF_DIR"], "human", "dosage", "cell_context", "gene_context.tsv")
ctx = CSV.read(path, DataFrame; delim='\t', missingstring="NA", strict=true)
wgbs = CSV.read(joinpath(dirname(path), "wgbs_promoters.tsv"), DataFrame;
                delim='\t', missingstring="NA", strict=true)
ctx = leftjoin(ctx, wgbs; on=:gene, validate=(true, true))
# With the exploration notebook's Collins feature matrix:
genes_with_context = leftjoin(features, ctx; on=:gene, validate=(true, true))
```

## What the columns mean

`chr`, `start`, `end` are Collins' original GRCh37 canonical transcript spans
(BED, zero-based, end exclusive; introns included). All matched GENCODE v19
transcripts by symbol, chromosome and both ends with unambiguous `strand`.
`prom_start`, `prom_end` span the 500 bp upstream and 200 bp downstream of
the transcription start boundary. These are not T2T coordinates.

### Broad promoter methylation (WGBS)

[Roadmap](https://egg2.wustl.edu/roadmap/data/byDataType/dnamethylation/WGBS/)
reports whole-genome bisulfite sequencing for [37 human samples](raw/WGBS_samples.tsv).
They span tissues, cell lines and developmental stages, not 37 distinct organs.
This is a different panel from the 98 ChromHMM maps and does not include the
GM12878 or skin fibroblast samples below.

| Column in `wgbs_promoters.tsv` | Meaning |
|---|---|
| `E066_wgbs`, `E066_wgbs_cpg`, etc. | Mean promoter methylation fraction and number of contributing CpGs in one sample (E066 is adult liver). All 37 samples are available. |
| `wgbs_mean` | Mean of available sample fractions, excluding E003 and E017, which [Roadmap flags as methylation outliers](https://egg2.wustl.edu/roadmap/web_portal/meta.html). |
| `wgbs_n`, `wgbs_sd` | Number of contributing samples (0-35) and standard deviation between samples (requires at least two). |
| `wgbs_mean_all` | Mean including both flagged samples, for comparison. |

Following the [matrix specification](https://egg2.wustl.edu/roadmap/data/byDataType/dnamethylation/README),
use the one-based C position minus one to match each CpG to the same hg19
promoter as RRBS. Each CpG has a C row and a G row. Use the C row only,
including where the two differ. Require a reported fraction and at least
four reads: some released depths are below this cutoff. The corrected E012
fraction file and the older depth file differ in missing sites; only sites
passing both checks contribute. Fractions are rounded by Roadmap. CpGs get
equal weight within samples, then samples get equal weight within genes.
One site is enough to report a sample mean. Zero sites gives `NA`, not 0%.

18,608 genes have a main-panel mean; 16,499 have all 35 samples. Among the
15,832 genes with both a duplication estimate and a protein record, 15,807
have a mean and 15,795 have at least 30 samples. Sample counts do not measure
the number of CpGs covered; inspect the individual `_wgbs_cpg` columns too.

### LCL and fibroblast measurements

| Roadmap prefix | Human sample | ENCODE RRBS prefix and experiment |
|---|---|---|
| E116 | GM12878 lymphoblastoid cell line | `GM12878` [ENCSR000DFT](https://www.encodeproject.org/experiments/ENCSR000DFT/) |
| E055, E056 | Neonatal foreskin fibroblasts, skin01 and skin02 | `NHDF_neo` [ENCSR000DFG](https://www.encodeproject.org/experiments/ENCSR000DFG/) and `BJ` [ENCSR000DEA](https://www.encodeproject.org/experiments/ENCSR000DEA/) are cell-type comparators, **not paired donors** |
| E126 | NHDF-Ad adult dermal fibroblasts | No adult RRBS sample in this table |

**Gene-body chromatin.** For each Roadmap prefix:

- `_chromhmm_<state>`: fraction of the span assigned to each of the 18
  `core_K27ac` states. These sum to one per sample and gene. `13_Het`,
  `12_ZNF/Rpts`, `16_ReprPC` and `17_ReprPCWk` retain the Collins state names.
  The six-mark model does not measure DNA methylation.
- `_H3K9me3_domain`, `_H3K27me3_domain`: fraction overlapped by published
  [Roadmap consolidated gappedPeak](https://egg2.wustl.edu/roadmap/web_portal/processed_data)
  **outer domains** (columns 1-3, including gaps between narrow blocks). These
  are observed ChIP-seq domain calls, not intensities or ChromHMM assignments.
  Zero means no called overlap, not proven absence. Domain breadth varies
  substantially across samples; avoid interpreting raw between-sample
  differences as purely biological.

**Promoter methylation.** For each RRBS prefix, `_meth` is the pooled
depth-weighted fraction `sum(depth * percent) / (100 * sum(depth))`. The
[HudsonAlpha track](https://raw.githubusercontent.com/ucscGenomeBrowser/kent/master/src/hg/makeDb/trackDb/human/hg19/wgEncodeHaibMethylRrbs.html)
provides uncapped depth and integer percentages (columns 10 and 11), not
exact methylated counts. Retain calls with at least 10 reads per strand per
replicate following UCSC's recommendation. Assign a CpG by its plus-strand C
(minus-strand BED start minus one). Both strands contribute depth.

- `_cpg`: distinct retained CpGs, counted once across strands and replicates.
  `_depth`: summed site depths, not unique fragments. `_shared_cpg`: CpGs
  retained in both replicates.
- `_rep1_` and `_rep2_` give separate `meth`, `cpg` and `depth`. The pooled
  value uses the union, not only shared sites. Replicates are not separate
  donors. `NA` methylation with zero support is distinct from measured zero.
- Bisulfite measures 5mC plus 5hmC, unlike the existing BJ long-read 5mC
  estimate. Do not average the assays. The GM12878 WGBS alternative
  [ENCSR890UQO](https://www.encodeproject.org/experiments/ENCSR890UQO/) had
  ENCODE coverage and replicate-concordance flags.

## RRBS coverage and limitations

For a stricter subset use `_shared_cpg >= 5` (an illustrative threshold,
not a filter on the table). Agreement compares the two separate replicate
promoter estimates on that subset. Differences are in percentage points.

| RRBS | Any retained CpG | At least 5 shared | Pearson r | Spearman rho | Median absolute difference |
|---|---:|---:|---:|---:|---:|
| GM12878 | 10,003 | 8,429 | 0.960 | 0.645 | 0.48 |
| NHDF-neo | 11,199 | 8,326 | 0.979 | 0.368 | 0.66 |
| BJ | 11,098 | 8,602 | 0.981 | 0.558 | 0.48 |

85-95% of these well-covered promoters have methylation below 5%. Small
absolute differences do not imply reliable fine ranking near zero.

Among the 15,832 genes with finite HP0000118 DUP `meta_lnOR` and an intrinsic
indicator row, 9,060 have any RRBS coverage in GM12878 and at least one
fibroblast sample; 7,628 pass the stricter threshold in both contexts.
Across all 18,641 genes, those passing in both contexts have median Collins
`promoter_cpg_count` 55 vs 20 among the rest and mean `chromhmm_13_Het_mean`
1.10% vs 2.41%. Requiring RRBS selects against heterochromatic genes. Keep
the full chromatin set and assess methylation separately on matched subsets.

## Rebuild

Run `Rscript --vanilla summarize.R` here with R, data.table, tar, zstd, gzip
and awk to build `gene_context.tsv`. Then run `Rscript --vanilla wgbs.R`
to build `wgbs_promoters.tsv` from its promoter coordinates. The latter
temporarily expands both WGBS archives (allow 20 GB of temporary space).
Each script checks its [manifest.tsv](manifest.tsv) hashes against
[raw/](raw/). Restore missing downloads from the manifest's `url` column
using its `file` names. RRBS hashes were checked against the
[UCSC release](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/encodeDCC/wgEncodeHaibMethylRrbs/md5sum.txt)
and both WGBS archives against Roadmap's published checksums. Other hashes
are local fingerprints. All tracks are native hg19.
The two existing local inputs are `../../GRCh37.tar.zst` (GENCODE v19 GTF)
and `../collins_et_al/Collins_rCNV_2022.gene_features_matrix.tar.gz`
([Collins raw feature BED](https://zenodo.org/records/6347673)).
