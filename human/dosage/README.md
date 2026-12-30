# Human gene dosage and primate duplicates

**Would an extra copy of a gene cause problems if the cell made more of its
protein?** That is the question behind this directory. Humans usually have
two copies of an autosomal gene. Sensitivity to a third copy is called
*triplosensitivity*.

An extra copy of DNA need not produce extra protein. Imagine a gene whose
protein normally works in a team. Too much of that one protein might upset
the balance. But if the new copy lands in a region where genes tend to be
switched off (heterochromatin), the extra copy might make very little
protein. We could then observe a tolerated duplication even though making
more protein would have been harmful.

That distinction matters for the primate project. One hypothesis is that
repressive chromatin spreading from nearby repetitive DNA sometimes helped
new copies survive. To investigate it, we want an expectation about the
gene **before looking at the chromatin around its primate copies**.

## Where to start

| Directory | What it tells us | What to open first |
|---|---|---|
| [collins_et_al/](collins_et_al/) | Are human duplications involving this gene more common in people with a clinical condition than in controls? What is the gene's usual genomic setting? | The [duplication results](collins_et_al/Collins_rCNV_2022.gene_association_sumstats/) and the raw gene features inside the [feature archive](collins_et_al/Collins_rCNV_2022.gene_features_matrix.tar.gz). |
| [intrinsic/](intrinsic/) | What does the protein do, and why might making more of it matter? Which primate genes resemble it? | [Protein and experimental indicators](intrinsic/intrinsic_indicators.tsv), then the [primate mappings](intrinsic/primates/). |
| [cell_context/](cell_context/) | How methylated is the promoter across tissues? What does chromatin look like in the cell types available in other primates? | [Broad methylation](cell_context/wgbs_promoters.tsv) and [cell-specific measurements](cell_context/gene_context.tsv). |

**There is no finished chromatin-adjusted score here.** Two existing scores
answer related questions. Collins' `pTriplo` predicts sensitivity using, among
other things, chromatin. Our earlier `score_model` ranks proteins using
experiments and evolutionary comparisons. Both are useful benchmarks. Neither
is the observed human duplication result, and neither needs to be an input to
the proposed model.

## How the pieces could fit together

1. **Start with what happened in humans.** Use the strength and uncertainty
   of the association between duplications and disease, not a list of genes
   that passed a significance threshold. This is *realized* sensitivity: any
   protection already provided by the genome is part of what we observe.
2. **Separate protein properties from context.** A simple model could relate
   that association to protein disorder, binding partners and membership in
   protein complexes, alongside gene length and measures of repressive
   chromatin. Including context while estimating the protein effects is
   different from simply ignoring it.
3. **Compare genes on the same footing.** Keep each protein's own properties
   but give every gene the same reference chromatin values when scoring it.
   In a simple additive model, changing that common reference shifts every
   score equally. The ranking comes from the estimated protein effects and
   any other properties allowed to vary. Decide explicitly whether a feature
   such as length should contribute to the ranking or only be adjusted for.
4. **Take the human ranking to primate relatives.** Use the mapping tables
   below to attach an expectation to each related copy. Then ask separately
   whether families with more surviving copies than expected also have more
   repressive chromatin near those copies, especially near transposable
   elements (DNA sequences that can copy or move around the genome).

Call the result a **chromatin-adjusted ranking**, not a probability of harm.
The human data do not show us the same duplication with and without
repression. They also do not tell us whether repression preceded a copy's
survival or developed later. The primate copy counts, local chromatin and
nearby repeats belong on the testing side of that question.

### One gene, from human cases to chimpanzee copies

Look up `SAMD11` in the human duplication results. Its estimated log odds
ratio is **0.10**, with a 95% interval from **-0.57 to 0.76**. The estimate
leans slightly positive, but the data are compatible with effects in either
direction. That is not a firm label of either sensitivity or tolerance.

The [identifier table](collins_et_al/original_scores/Collins_rCNV_2022.dosage_sensitivity_scores.T2T.tsv)
connects `SAMD11` to `HGNC:28706`. The protein table reports 23 detected
binding partners and about 39% predicted disorder. The human cell table
reports six promoter sites measured in both GM12878 methylation replicates.
These are three different kinds of evidence: an outcome, protein properties
and support for a context measurement.

In [chimp.tsv](intrinsic/primates/chimp.tsv), `human_hgnc_id = HGNC:28706`
leads to `gene-SAMD11`, `gene-LOC112209800` and `gene-LOC107973254`. The
first match comes from NCBI; the other two come from coding-sequence
similarity. They are candidates to inherit the same human expectation, not
three independent measurements of sensitivity or proof of three functional
copies.

## 1. Collins et al.: human evidence and a published prediction

[Collins et al. (2022)](https://doi.org/10.1016/j.cell.2022.06.036) studied
rare changes in the number of copies of stretches of DNA. These are called
copy-number variants, or CNVs. The two archives come from the authors'
[Zenodo release](https://zenodo.org/records/6347673). Each contains a README
and compressed genomic tables (`.bed.gz`). A matching `.tbi` is an index for
looking up a region quickly, not another dataset.

### The observations

[Collins_rCNV_2022.gene_association_sumstats.tar.gz](collins_et_al/Collins_rCNV_2022.gene_association_sumstats.tar.gz)
contains separate duplication (`DUP`) and deletion (`DEL`) results for 54
phenotype categories. They overlap, so these are not 54 independent studies
to average together.

Only [HP0000118.rCNV.DUP.gene_association.meta_analysis.stats.bed.gz](collins_et_al/Collins_rCNV_2022.gene_association_sumstats/HP0000118.rCNV.DUP.gene_association.meta_analysis.stats.bed.gz)
and its index have been extracted for convenient use. `HP0000118` is the broad
category "Phenotypic abnormality". It gives us an overall human comparison,
not a disease outcome measured in a fibroblast or blood cell.

- `meta_lnOR` summarizes the association across cohorts. Zero means no
  difference in odds; a positive value means duplications are more common
  among cases. `meta_lnOR_lower` and `meta_lnOR_upper` give the 95% interval.
  Wider intervals mean less precise estimates.
- `case_freq` and `control_freq` give useful context about rarity. The
  `_secondary` results show what happens if the strongest cohort is left out.
- A single duplication can span several genes. Nearby genes may therefore
  share evidence. An association does not identify which gene caused it.

### The genomic setting

Inside [Collins_rCNV_2022.gene_features_matrix.tar.gz](collins_et_al/Collins_rCNV_2022.gene_features_matrix.tar.gz),
`Collins_rCNV_2022.raw_gene_features.bed.gz` gives the original measurements
for 18,641 autosomal protein-coding genes. "Raw" here means before statistical
transformation, not sequencing reads. It includes gene length, repeat
coverage, how easily reads can be placed uniquely, and summaries of chromatin
states across 98 human epigenomes. These provide a broad baseline against
which to read the cell-specific tables.

`Collins_rCNV_2022.gene_eigenfeatures.bed.gz` combines measurements into
statistical components. Keep it for reproducing the published approach.
The original columns are easier to interpret when asking about specific
marks or trying to keep protein properties separate from chromatin.

### Published scores and gene names

In [original_scores/](collins_et_al/original_scores/):

- [The original score table](collins_et_al/original_scores/Collins_rCNV_2022.dosage_sensitivity_scores.tsv)
  contains `pTriplo` for a gain and `pHaplo` for a loss. These are predictions,
  not the case-control statistics above. Using `pTriplo` as the outcome would
  bring the published model's chromatin information into the answer.
- [The T2T version](collins_et_al/original_scores/Collins_rCNV_2022.dosage_sensitivity_scores.T2T.tsv)
  keeps those scores and adds identifiers and positions on the newer,
  telomere-to-telomere human genome. **Keep this file even if neither score
  is used.** It connects the older Collins gene names to modern human IDs.
- [human_dosage_mapping.md](collins_et_al/original_scores/human_dosage_mapping.md)
  explains the local conversion and unresolved names. For example, the old
  `NAA38` is now `LSM8`; matching that name literally would select a different
  gene today.

### Paper supplements

[supp_tables/](collins_et_al/supp_tables/) contains the seven published
workbooks and a [short index](collins_et_al/supp_tables/supp_table_guide.txt).
They explain the evidence behind the release. Most are references rather
than extra predictors.

| Workbook | When to consult it |
|---|---|
| [S1](collins_et_al/supp_tables/supp_table_1.xlsx) and [S2](collins_et_al/supp_tables/supp_table_2.xlsx) | Who contributed data, how conditions were grouped, and how many cases and controls were available. |
| [S3](collins_et_al/supp_tables/supp_table_3.xlsx) and [S4](collins_et_al/supp_tables/supp_tables_4.xlsx) | The 163 large disease-associated regions identified in the analysis and the 178-region consensus set including prior studies. Useful when several neighboring genes share a signal. |
| [S5](collins_et_al/supp_tables/supp_table_5.xlsx) | Definitions of gene sets and features. Start here when interpreting an unfamiliar measurement. |
| [S6](collins_et_al/supp_tables/supp_tables_6.xlsx) | Groups of plausible genes behind association signals, rather than a single confirmed causal gene. |
| [S7](collins_et_al/supp_tables/supp_table_7.xlsx) | Published gain and loss predictions. The score TSV is more convenient for routine comparisons. |

## 2. Intrinsic: protein properties, earlier scores and primate links

This directory predates the proposed human adjustment. Its most reusable
products are the **individual measurements** and the **gene mappings**.
[Indicators of intrinsic triplosensitivity](intrinsic/Indicators%20of%20intrinsic%20triplosensitivity.md)
is the original argument, literature review and research plan. References
to numbered tests there describe that plan. The [build notes](intrinsic/README.md)
explain what was actually calculated, including definitions and exclusions.

### The measurements

[genes.tsv](intrinsic/genes.tsv) connects official human gene IDs (HGNC)
to names and identifiers used by sequence and protein databases.
[intrinsic_indicators.tsv](intrinsic/intrinsic_indicators.tsv) joins seven
tables from [indicators/](intrinsic/indicators/) onto those 19,360 human
genes. It includes experiments and checks as well as candidate predictors.
There is no need to put every column into one model.

| Intermediate table | Source and reason for keeping it |
|---|---|
| [disorder.tsv](intrinsic/indicators/disorder.tsv) | MobiDB estimates which parts of a protein lack a fixed structure. Flexible regions can bind other molecules; extra protein might create unwanted interactions. Keep protein length alongside the disorder fraction. |
| [complexes.tsv](intrinsic/indicators/complexes.tsv) | CORUM and Complex Portal record curated protein teams. hu.MAP infers teams from experiments. Too much of one member could upset the balance. No recorded membership does not prove a protein works alone. |
| [interactions.tsv](intrinsic/indicators/interactions.tsv) | HuRI measures binding partners; STRING supplies another evidence source. Publication counts help check whether well-studied proteins simply have more recorded partners. An unscreened HuRI gene is missing, not a gene with zero partners. |
| [function.tsv](intrinsic/indicators/function.tsv) | Lambert's transcription factors, Gene Ontology categories and gene-family flags help distinguish biological roles. For example, check whether a pattern is concentrated in clustered zinc-finger genes rather than spread across families. |
| [ohnologs.tsv](intrinsic/indicators/ohnologs.tsv) | OHNOLOGS and HCOP identify copies retained after ancient whole-genome duplications in humans and zebrafish. Duplicating an entire protein team differs from duplicating one member. Useful for comparison, not a direct measure of human disease. |
| [yeast.tsv](intrinsic/indicators/yeast.tsv) | HCOP links human genes to yeast relatives. Makanae's copy limits and growth effects from the Saccharomyces Genome Database, including Sopko's screen, give independent experimental perspectives on excess dosage. |
| [sack.tsv](intrinsic/indicators/sack.tsv) | Sack et al. increased expression in three human cell lines. Changes in cell growth are useful checks, but forced expression is not equivalent to one additional genomic copy. |

### What the earlier model produced

[intrinsic_score.tsv](intrinsic/intrinsic_score.tsv) contains two rankings.
`score_composite` averages ranks for disorder, curated complex count and HuRI
partner count. `score_model` averages predictions from four collections of
decision trees trained on yeast copy limits, yeast toxicity, human cell growth
and zebrafish duplicate retention. Related genes were kept together when
holding out examples for testing. A score of 0.8 does **not** mean an 80%
chance of disease.

The predictions carry modest information, and differences in protein length
and annotation can matter. For example, `HSPA1A` and `HSPA1B` encode identical
proteins but received scores of about 0.70 and 0.26. Use these scores for
comparison, not as unquestioned labels for recently duplicated genes.

The six tables in [score/](intrinsic/score/) explain the evidence:

- [performance.tsv](intrinsic/score/performance.tsv) checks each model against
  its own held-out outcome. [cross_target.tsv](intrinsic/score/cross_target.tsv)
  checks the other outcomes. [agreement.tsv](intrinsic/score/agreement.tsv)
  asks whether the predictions rank the same genes highly.
- [importance.tsv](intrinsic/score/importance.tsv) shows which features the
  models relied on. [extrapolation.tsv](intrinsic/score/extrapolation.tsv)
  checks whether the training examples covered the feature ranges being
  scored. [validation.tsv](intrinsic/score/validation.tsv) compares the scores
  with other evidence, including human ancient duplicates and Collins scores.

### Following a human gene into other primates

[intrinsic_score.T2T.tsv](intrinsic/intrinsic_score.T2T.tsv) starts from
**human protein-coding loci** on the new assembly, unlike the Collins T2T
table, which starts from **old human gene names**. The same layout is used
for [chimpanzee](intrinsic/primates/chimp.tsv), [bonobo](intrinsic/primates/bonobo.tsv),
[gorilla](intrinsic/primates/gorilla.tsv), [Sumatran orangutan](intrinsic/primates/pongo_abelii.tsv)
and [rhesus macaque](intrinsic/primates/macaque.tsv).
[summary.tsv](intrinsic/primates/summary.tsv) reports coverage and earlier
score summaries. Roughly 92-93% of distinct protein-coding genes in each
nonhuman assembly have a human match. That is **mapping coverage**, not
coverage of a future adjusted score.

An *ortholog* is a relative separated by a species split; *paralogs* are
relatives created by duplication. Several primate paralogs may point to the
same human gene. Official links are supplemented by names and coding-sequence
matches, especially for unnamed `LOC...` genes. Check `method`, `cds_ident`,
`cds_qcov` and `cds_tcov` before relying on such matches. Similarity alone
does not establish the history of a duplication.

The `paralog90` columns summarize the old scores across near-identical or
nearly tied human matches. Taking the maximum can compensate for a poorly
annotated copy, but also gives larger groups more chances to score highly.
**Reuse the IDs, not the old score columns**, when transferring a new ranking.
Keep `putative_retrocopy` for checking copies that may have arisen through
an RNA intermediate. Count distinct `ncbi_gene_id` values within a species,
not simply rows: one gene can have multiple annotated locations.

### Where the underlying files came from

[manifest.tsv](intrinsic/manifest.tsv) records sources, versions and checksums.
The following is a guide to [raw/](intrinsic/raw/) for anyone tracing a value
back to its source. These files need not be loaded alongside the joined table.

| Files or filename patterns | Purpose |
|---|---|
| `hgnc_complete_set.txt`, `MANE.GRCh38.summary.txt.gz`, `MANE.GRCh38.ensembl_protein.faa.gz` | Official names and selected reference transcripts and proteins. Used to connect IDs and check protein lengths, not to assign GRCh37 chromatin coordinates. |
| `mobidb_human_reviewed.jsonl.gz`, `corum_human.txt`, `complexportal_9606.tsv`, `humap3_complexes.csv` | Original disorder and protein-team records. |
| `HuRI.tsv`, `HuRI_paper_SuppTable1_space.txt`, both `string_9606.*` files, `gene2pubmed.gz` | Observed interactions, which genes were screened, STRING links and aliases, and publications linked to genes. |
| `DatabaseExtract_v_1.01.csv`, `go-basic.obo`, `goa_human.gaf.gz`, `Tribolet-Hardy_Supplemental_Table_S1.xlsx` | Human transcription factors, the Gene Ontology hierarchy and human annotations, and the KRAB zinc-finger family census. |
| Both `hcop_human_*` files, `ohnologs_drerio.Pairs.Strict.3R.txt`, `sgd_phenotype_data.tab`, `Makanae_Supp_Tables.xls` | Human-to-yeast and human-to-fish links, fish duplicate pairs and yeast experiments. Human ancient duplicate pairs come from [the neighboring ohnologs directory](../ohnologs/). |
| `Sack-supplement-Table_S1.xlsx` through `S7.xlsx` | Only **S2**, sheets S2B and S2C, supplies the expression-screen measurements. S1 and S3-S7 are unused companion tables. |
| `ensembl_paralogs.tsv`, `gene_orthologs.gz`, `all_vgnc_gene_set_All.tsv.gz` | Human gene-family links from Ensembl and cross-species links from NCBI and the Vertebrate Gene Nomenclature Committee. |
| `downloads.tsv` | Download log used to build the manifest. It does not replace the manifest's records of manually acquired supplements. |

[raw/primate_prep/](intrinsic/raw/primate_prep/) is **generated**, despite
the folder name. Each of the six assemblies has a `*_genes.tsv` inventory
and `*_cds_hits.tsv` coding-sequence matches. `human_cds_meta.tsv` describes
the human reference sequences; `human_self_paralog90.tsv` links similar
human copies. These are reusable intermediate results, not additional
experiments.

In [scripts/](intrinsic/scripts/), `download.sh` and `fetch_mobidb.py` fetch
inputs; `common.R` supplies shared helpers. `run_all.sh` runs the numbered
steps: `00_genes.R` builds the ID table, `01_disorder.R` through `07_sack.R`
build the seven indicator groups in the order above, and `08_join.R` combines
them. `09_score.R` fits the **earlier** model. `10_primates.R` uses
`prep_primate_homologs.py` and the local genome references to map its results.
None of these steps fits the proposed chromatin-adjusted model.

## 3. Cell context: broad methylation and matched human cell types

[wgbs_promoters.tsv](cell_context/wgbs_promoters.tsv) gives promoter methylation
across 37 Roadmap samples measured by whole-genome bisulfite sequencing (WGBS).
The main average, `wgbs_mean`, excludes two flagged samples. `wgbs_n` reports
how many of the other 35 contributed. This panel is separate from the 98
samples used for Collins' chromatin states. The two sets of averages describe
broad human patterns, not matched measurements in the same tissues.

[gene_context.tsv](cell_context/gene_context.tsv) summarizes published human
tracks for all 18,641 Collins genes. It supplements the broad Collins averages
with lymphoblastoid cell lines (LCLs, derived from B cells) and fibroblasts
(connective-tissue cells). These are the cell types available for comparison
in other primates, not necessarily the tissues in which a condition arises.

| Source | Human cells | Measurement |
|---|---|---|
| Roadmap `E116` | GM12878 LCL | Chromatin states and two individual histone marks |
| Roadmap `E055`, `E056`, `E126` | Two neonatal foreskin fibroblast samples and adult dermal fibroblasts, respectively | The same chromatin measurements, kept separate |
| ENCODE `GM12878`, `NHDF_neo`, `BJ` | The LCL and two neonatal fibroblast sources | Promoter DNA methylation, two replicates per source |

The fibroblasts correspond by **cell type**, not by donor. The two replicates
are not two different people. There is no matching adult methylation track
in this table.

Three measurements are easy to confuse:

- **Chromatin states** describe combinations of histone marks. For example,
  `E116_chromhmm_13_Het` is the fraction of the gene span classified as
  heterochromatin. The 18 fractions sum to one. They do not measure DNA
  methylation.
- **Individual marks** such as `E116_H3K9me3_domain` and
  `E116_H3K27me3_domain` give the fraction of the gene inside regions called
  enriched for each mark. These are not signal intensities. They overlap
  biologically with the states, so they are alternative ways to describe
  repression, not independent confirmations.
- **Promoter methylation** describes DNA near the start of the gene, not the
  whole gene. `GM12878_meth`, for example, summarizes measured sites from
  500 bases upstream to 200 downstream. `_shared_cpg` counts sites supported
  in both replicates. `NA` means no usable measurement, not zero methylation.

**Why keep cell-specific methylation separate?** Unlike WGBS, RRBS preferentially samples
DNA rich in CpG sites. Requiring five sites in both replicates in the LCL
and at least one fibroblast source leaves 7,628 of 15,832 genes with human
duplication and protein data. The retained genes also have less
heterochromatin on average. Compare results with and without methylation
**on the same subset**, then compare that subset with the full analysis.
Otherwise, changing which genes are included could look like a methylation
effect.

The [cell-context README](cell_context/README.md) gives the exact definitions,
replicate checks and a Julia loading example. [summarize.R](cell_context/summarize.R)
summarizes cell-specific calls; [wgbs.R](cell_context/wgbs.R) uses the same
promoters for the broad panel. [manifest.tsv](cell_context/manifest.tsv)
records download addresses, accessions and checksums. In [raw/](cell_context/raw/):

- `EID_metadata.tab` identifies the Roadmap samples. Each has one
  `*_18_core_K27ac_mnemonics.bed.gz` state map and two `*.gappedPeak.gz`
  domain files, one per mark.
- `FractionalMethylation.tar.gz` and `ReadCoverage.tar.gz` contain the
  Roadmap WGBS fractions and read depths. `WGBS_samples.tsv` gives column order.
- The six `wgEncodeHaibMethylRrbs*SitesRep*.bed.gz` files are the processed
  ENCODE methylation calls. These measure 5mC and 5hmC together. The separate
  BJ long-read data in the primates project distinguish them; the two assays
  should not simply be averaged.

## Joining the tables without losing track of genes

| Step | Key and expected coverage |
|---|---|
| Start with Collins raw features and add cell context and WGBS | Match `gene` to `gene`: 18,641 unique rows in each. All use GRCh37, also called hg19. |
| Add the broad duplication results | Match `gene` again. There are 17,263 rows, of which 16,672 have a finite `meta_lnOR`. Keep missing estimates distinct from zero. |
| Attach current human IDs | Match `gene` to `grch37_symbol` in the Collins T2T table. For `CLN3` retain the protein-coding record, not the fragment. Some older genes share a modern target; keep the original rows identifiable. |
| Add protein properties | Match nonmissing `hgnc_id` to `intrinsic_indicators.tsv`. There are 17,574 matches, including 15,832 with a duplication estimate. Individual predictors may still be missing. |
| Transfer a future human ranking | Resolve shared human targets before joining `hgnc_id` to `human_hgnc_id` in each species table. Use `species` and `gff_id` to locate each copy in its own genome. Leave unresolved matches unscored. |

Use identifiers to move between assemblies, **not chromosome positions**.
The Collins and cell-context intervals start counting at zero and exclude
the end. The primate annotation tables count from one and include the end,
on different genomes.

## What is safe to set aside?

For routine analysis, the archives, downloaded tracks and intermediate
tables need not all be open at once. Keep the source copies and manifests
for reproducibility: compressed files and `intrinsic/raw/` are ignored by
Git, and some downloads change over time. The unused Sack supplements,
the Collins deletion results and the earlier score diagnostics are background
material for this question. `.DS_Store` files are Finder metadata only.

One historical wrinkle matters if rebuilding: [ref_converter.R](../../ref_converter.R)
and [09_score.R](intrinsic/scripts/09_score.R) still look for the original
Collins scores directly under `collins_et_al/`. The files now live in
`collins_et_al/original_scores/`. Check those paths before rerunning the
older workflows. Reading the existing tables does not require a rebuild.
