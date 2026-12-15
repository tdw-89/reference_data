# Indicators of intrinsic triplosensitivity: data build

This folder holds one table of gene-level indicators for every human protein-coding gene, built as set out in the "Getting the indicator data" section of the *Indicators of intrinsic triplosensitivity* doc. This note records what was downloaded, what each column means, and the choices made where the plan left room. It was built on 13 December 2026. The intrinsic score was added on 14 December 2026, and the human T2T and primate mappings (last section) on 15 December 2026.

## Files

| File | What it is |
|---|---|
| `intrinsic_indicators.tsv` | The result: 19,360 genes × 50 columns, one row per gene, keyed by HGNC ID. |
| `intrinsic_score.tsv` | The intrinsic dosage-sensitivity score built from those indicators (see "Intrinsic score"). |
| `intrinsic_score.T2T.tsv` | `intrinsic_score.tsv` mapped onto all 20,089 protein-coding gene loci of human `T2T-CHM13v2.0`. |
| `primates/*.tsv` | The score mapped onto the five non-human primate RefSeq T2T assemblies (`chimp`, `bonobo`, `gorilla`, `pongo_abelii`, `macaque`), plus `primates/summary.tsv`. |
| `score/*.tsv` | The score's diagnostics: model performance, cross-target checks, validation, feature importance, extrapolation. |
| `genes.tsv` | The gene table and ID crosswalk (HGNC, Ensembl, Entrez, UniProt, MANE Select). |
| `indicators/*.tsv` | One table per indicator group, before the join. |
| `manifest.tsv` | Every input file, its source, release, download date, size and checksum. |
| `scripts/download.sh` | Fetches all inputs into `raw/`. `scripts/fetch_mobidb.py` pages through the MobiDB API for it. |
| `scripts/run_all.sh` | Rebuilds everything from `raw/` (R with `data.table`, `jsonlite`, `readxl` and `ranger`, plus Python 3 and `minimap2` for the T2T/primate CDS alignments). |
| `raw/` | The downloads. Not in git (about 600 MB); run `scripts/download.sh` to fetch them again, apart from the three files downloaded by hand (below). |

## Files downloaded by hand

Three paper supplements came from PubMed Central, which blocks scripted downloads with a CAPTCHA. They were downloaded by hand into `raw/`, so `scripts/download.sh` does not fetch them. Their checksums are in `manifest.tsv`.

| File in `raw/` | Paper | Sheets used | Columns |
|---|---|---|---|
| `Tribolet-Hardy_Supplemental_Table_S1.xlsx` | de Tribolet-Hardy et al. 2023, Genome Research ([PMC10547255](https://pmc.ncbi.nlm.nih.gov/articles/PMC10547255/)) | "human KZFPs" | `is_kzfp`, `kzfp_cluster` |
| `Makanae_Supp_Tables.xls` | Makanae et al. 2013, Genome Research ([PMC3561871](https://pmc.ncbi.nlm.nih.gov/articles/PMC3561871/)) | Tables S1 and S5 | `yeast_cnl`, `yeast_gtow_sensitive` |
| `Sack-supplement-Table_S2.xlsx` | Sack et al. 2018, Cell ([PMC6643283](https://pmc.ncbi.nlm.nih.gov/articles/PMC6643283/)) | Tables S2B and S2C | `sack_l2fc_hmec`, `sack_l2fc_hpne`, `sack_l2fc_imr90`, `sack_n_orfs` |

The other Sack et al. tables (S1 and S3–S7) are also in `raw/` but are not used.

The Sopko et al. 2006 list did not need its supplement. SGD has curated that screen's results (768 yeast genes, against 769 in the paper), so it is taken from SGD's phenotype file.

## The gene table

**Which genes.** The table contains HGNC's approved protein-coding genes (19,300) and 60 more genes that HGNC files as "complex locus constituents" but that make a protein: the clustered protocadherins (PCDHA, PCDHB, PCDHG), the UGT1A genes, AKAP2 and PALM2. HGNC gives the clustered protocadherins the protein-coding label only at the level of the whole cluster (`PCDHA@` and so on), which has no Ensembl or UniProt ID. Without this addition, Test 3's protocadherin exclusion would find only 3 genes instead of 53.

**One UniProt accession per gene.** HGNC sometimes lists several UniProt accessions for a gene. The `uniprot` column takes the first one that is a reviewed (Swiss-Prot) entry. Sources keyed on UniProt (complexes, GO) are matched against all of a gene's accessions, not only that one.

**Mapping names from other sources.** Where a source gives only gene symbols, a name is matched to the current HGNC symbol first. If that fails, it is matched to a previous symbol, then to an alias, and in both cases only when the name points to a single gene.

## Disordered fraction

MobiDB's API was queried for the reviewed human proteome. Isoforms were dropped, keeping canonical entries only (20,416 proteins).

- `disorder_frac_consensus` and `longest_idr_aa` use **MobiDB-lite**, MobiDB's own consensus predictor and the disorder annotation that UniProt and InterPro show. It reports only stretches of at least 20 residues, so a protein with no MobiDB-lite region counts as 0, not missing.
- `disorder_frac_th50` is a looser alternative: residues that at least half of MobiDB's predictors call disordered. It adds short, scattered regions, which is why MobiDB-lite was preferred as the main measure.
- `disorder_frac_alphafold` uses MobiDB's AlphaFold-derived track. Its regions can overlap, so each residue is counted once. For 33 proteins the AlphaFold model was built on an older version of the sequence (the model length differs from the current protein). Their value is NA rather than a fraction computed on mismatched positions.
- `uniprot_mane_len_mismatch` is TRUE for 1,610 genes whose chosen UniProt protein differs in length from the MANE Select protein. The disorder values describe the UniProt protein.

## Complex membership

- **Curated** columns combine CORUM (5,628 human complexes) and the curated Complex Portal set (release 2026-11-20). The Complex Portal's predicted set is a separate file and was not used. A complex that appears in both databases is counted once in each, so `n_complex_curated` can double-count it.
- **Complex size.** For CORUM, size is the number of distinct subunits. For the Complex Portal, it is the number of positions in the complex. A "molecule set" (a slot that any of several paralogs can fill) counts as one position, but every paralog in it counts as a member.
- **hu.MAP 3.0** complexes are kept at every confidence level, from 1 (highest) to 6. `humap_best_conf` gives the best level among a gene's complexes, so the table can be filtered later. At level 1 only, 5,468 complexes remain.
- Genes in no complex get 0 and FALSE rather than NA, because both resources aim to cover the whole proteome.

## Interaction degree

- **HuRI.** `huri_degree` is the number of distinct partners, excluding the protein itself; `huri_homodimer` records self-interactions separately. `huri_screened` is TRUE for genes in HuRI's screened search space ("Space III": 17,408 Ensembl genes, of which 17,214 match a gene here), taken from Supplementary Table 1 in the paper's [GitHub repository](https://github.com/CCSB-DFCI/HuRI_paper). Genes outside it get NA for degree, as the plan asked. TP53 is one of them.
- **STRING.** `string_exp_degree` counts partners whose experimental score is at least 400 (STRING's "medium confidence"). The detailed file's experimental channel also includes evidence transferred from other species. Proteins were mapped to genes through STRING's own HGNC ID aliases. Genes with no STRING protein get NA (338 genes).
- **Publications.** `n_pubs` is the number of distinct PubMed IDs linked to the gene in NCBI's gene2pubmed.

## Functional class

- **Transcription factors** come from Lambert et al. 2018 (`Is TF?` = Yes), matched on Ensembl ID and then on symbol. 11 of the 1,639 did not match a current gene: readthroughs (CCDC169-SOHLH2, BORCS8-MEF2B), clone-based IDs, and a few genes HGNC no longer lists as protein-coding (e.g. ZNF286B, NFE4).
- **GO classes** include a gene if any annotation (including electronic ones) is to the term or to a descendant through `is_a` or `part_of`. Annotations marked NOT were dropped. "Regulation of" terms are linked by a different relationship and so are not included; for example, "regulation of cell cycle" does not count towards `go_cell_cycle`. Counts are 569 kinases, 903 cell cycle, 4,411 signalling and 4,555 development genes.
- **KZFPs** are the 378 entries that de Tribolet-Hardy et al. class as protein-coding. Their gene names were matched to HGNC symbols; 375 matched. The three that did not are ZNF705E and ZNF781, which HGNC does not list as protein-coding, and a clone-named gene (AC115220.1). `kzfp_cluster` is the paper's cluster label (for example `chr19.11`, or `noCluster`).
- **Exclusions for Test 3.** `is_olfr` and `is_pcdh` come from HGNC gene groups ("Olfactory receptors, family …" and "Clustered protocadherins", not the non-clustered ones).

## Ohnologs

- **Human 2R.** Taken from the existing copy in `human/ohnologs/`, at the strict criterion. OHNOLOGS uses older Ensembl IDs, so a failed ID match falls back to the symbol. 71 of 4,940 genes did not match: readthroughs, clone-based names, and genes since reclassified as pseudogenes.
- **Zebrafish 3R.** The strict 3R pairs were downloaded from the OHNOLOGS site, as were the human ones. Zebrafish orthologs of each human gene come from HCOP, kept when at least three resources support them (see the note on HCOP under Yeast). A 3R pair is matched to HCOP's zebrafish genes by Ensembl ID, or by ZFIN symbol where the ID has been retired. 1,837 of the 2,536 pairs have both members among those orthologs.
- **Retention rule.** `zf_3r_retained` is TRUE when two of a gene's zebrafish orthologs form a 3R pair, and FALSE when it has exactly one ortholog. It is NA when there is no ortholog, or when there are several that do not form a 3R pair. The plan did not cover that last case; it may reflect later small-scale duplication rather than 3R retention. `zf_n_orthologs` gives the count either way.

## Yeast

- **Orthologs** are from HCOP, kept when at least three resources support them. HCOP sometimes splits the resources supporting one gene pair over several rows, so they are pooled per pair before counting. Without pooling, EEF1A1 and its yeast ortholog TEF2 would be missed: they have two resources on one row and a third on another. `yeast_ortholog_type` describes the whole group around a human gene (one-to-one, one-to-many and so on), and `yeast_orfs` lists the yeast genes. Genes with no supported yeast ortholog get NA in every yeast column.
- **Toxicity** uses SGD rows with mutant type "overexpression" and one of these phenotypes: decreased vegetative growth or growth rate, inviable, decreased viability, or decreased competitive fitness. Rows where a chemical was added were left out, because those describe drug sensitivity. A human gene is flagged if any of its yeast orthologs is.
  - `yeast_oe_toxic_sopko`: SGD rows from Sopko et al. 2006.
  - `yeast_oe_toxic_sgd`: all qualifying SGD rows, which includes the two screens as well as the small-scale literature.
- **Copy-number limit** comes from Makanae et al. 2013 Table S1, which covers all 5,806 yeast genes tested by gTOW (5,782 with a value; 24 are "N.A."). `yeast_cnl` is the "LU average" column: the plasmid copy number at which the gene starts to harm growth under the stronger selection. Where a human gene has several yeast orthologs, the lowest limit is kept. Actin (ACT1, 1.2 copies) and beta-tubulin (TUB2, 2.7) are among the lowest, as the paper reports.
- `yeast_gtow_sensitive` marks the paper's 115 dosage-sensitive genes, from its Table S5. These are the same 115 genes SGD lists for the paper. It is NA when none of a gene's yeast orthologs was tested.

## Human ORF overexpression screens

The Sack et al. 2018 screens overexpressed barcoded ORF clones in three cell lines and measured how each clone's abundance changed. The values here are the per-clone log2 fold changes (`sack_l2fc_*`) and signed −log10 p-values (`sack_slogp_*`; negative means depleted) from Table S2B (library 1: HMEC, HPNE and IMR90) and Table S2C (library 2: HMEC and HPNE only, so IMR90 values come from library 1 alone).

- **One value per gene.** Clones from both libraries were pooled, and each cell line's value (fold change or p-value) is the median across a gene's clones. `sack_n_orfs` gives the number of clones (1 to 10). Table S2D's combined results were not used, because they split each gene into separate "enrich" and "drop" scores rather than giving one fold change.
- **Matching** is by Entrez ID, then by symbol. 14,538 genes have a value (9,389 for IMR90). Of the 776 clones that did not match, most are lncRNAs, pseudogenes or readthroughs, which are not in this table.
- **Errors in the supplement.** 443 rows have the text "NA" as their gene symbol but carry the Entrez ID of PDE7A (library 1) or SOX10 (library 2). They are not clones of those genes, so they were dropped. 103 rows have the symbol "0" and no Entrez ID, and cannot be matched. 43 symbols had been turned into dates by Excel (41888 is 8 September 2014, originally SEPT8). They were converted back, which recovers 22 SEPTIN and MARCHF genes.

## Intrinsic score

`intrinsic_score.tsv` ranks genes by predicted intrinsic dosage sensitivity. It is built by `scripts/09_score.R`. Only the ranking is meant to be used: the values have no absolute meaning.

### Approach

Random forests (R package `ranger`, 500 trees, default settings) learn to predict outcomes that do not depend on the chromatin of the human locus, using protein-level features that every gene has. One forest is fitted per outcome. A gene's score is the average of its percentile ranks under the forests that pass a performance threshold.

**Features.** All 19 are available for nearly every gene:
- disorder: the three fractions, the longest disordered region and protein length;
- complexes: curated and hu.MAP membership, number of complexes, median size and best hu.MAP confidence;
- HuRI degree and homodimer flag;
- TF, kinase and the three GO classes.

Genes in no complex get size 0 and hu.MAP confidence 7. HuRI values are missing outside the screened space and are left missing, since `ranger` learns where to send missing values.

Features deliberately left out:
- `is_kzfp`, `is_olfr` and `is_pcdh`: they are stratifiers or exclusions in the tests. KZFPs are also the main class covered by H3K9me3, so the flag could let the model learn buffering.
- `tf_dbd`: its C2H2 zinc-finger class would do the same.
- `n_pubs` and `string_exp_degree`: they track how much a gene has been studied.
- Ohnolog status: it is kept for validation. As a feature or target, it would make the sanity check in Test 2 circular.

The 18 genes with no UniProt protein get NA.

**Outcomes (training targets)**, each oriented so that higher means more sensitive:

| Target | From | Genes | Type |
|---|---|---|---|
| `yeast_cnl` | −log2 of the yeast ortholog's gTOW copy-number limit | 2,955 | regression |
| `yeast_toxic` | Sopko et al. overexpression toxicity of the yeast ortholog | 2,968 (424 toxic) | classification |
| `sack` | the larger absolute signed −log10 p of HMEC and HPNE in Sack et al., ranked | 14,517 | regression |
| `zf_retained` | zebrafish ortholog retained as a 3R pair (vs a single ortholog) | 12,523 (1,830 retained) | classification |

Three choices about the Sack target:
- **It uses p-values, not fold changes.** The absolute log2 fold change rises steadily with protein length (Spearman 0.26; the median is 0.22 in the shortest tenth of genes and 0.50 in the longest). This most likely reflects noisier measurement of long clones, not biology. The p-value accounts for replicate noise, and its length correlation is 0.06. Its correlations with disorder (0.13), TF status (0.15) and ohnolog status (0.11) are about the same as for the fold change.
- **The effect is absolute.** Strong effects in either direction count, as agreed, because a gene that drives proliferation is as dosage-sensitive as one that stops it.
- **The target is ranked.** Raw −log10 p has a long tail (values above 20), which a squared-error forest chases; unranked, the model did no better than chance.

IMR90 is left out because library 2 was not screened in it. The SGD literature flag and the gTOW-sensitive set are not targets: the first is biased toward well-studied genes, and the second is the same data as `yeast_cnl`.

**Cross-fitting by paralog family.**
- *Families* are connected groups of genes linked by any Ensembl paralog relationship (`raw/ensembl_paralogs.tsv`, BioMart June 2026 archive) or by sharing a yeast or zebrafish ortholog (HCOP, at least three resources). There are 6,816 families, of which 3,990 are single genes; the largest has 175 genes.
- *Folds.* Whole families are assigned to five folds, and each gene, whether or not it has a target value, is predicted by forests trained on the other four folds. This is repeated with three different fold assignments, and the predictions are averaged.
- *Why.* A gene's score never uses the outcome of the gene itself or any of its paralogs. Without this, paralogs sharing one yeast ortholog would score each other from a shared label, and duplicated genes, the variable under test, would be scored differently from single-copy ones.

**Inclusion rule.** A target enters the combined score if its cross-fitted predictions reach AUC ≥ 0.55 or Spearman ≥ 0.10 against its own outcome. The thresholds were set before the models were run.

### Results

Performance against each target's own outcome (cross-fitted; 95% intervals from resampling whole families):

| Target | Metric | Value | 95% interval | Included |
|---|---|---|---|---|
| yeast_cnl | Spearman | 0.18 | 0.15–0.22 | yes |
| yeast_toxic | AUC | 0.555 | 0.52–0.60 | yes, narrowly |
| sack | Spearman | 0.20 | 0.17–0.22 | yes |
| zf_retained | AUC | 0.61 | 0.60–0.62 | yes |

The signal is modest, as expected from the literature, but every target is predicted above chance from protein features alone.

**Agreement between models.** The four models' predictions correlate with each other at 0.17–0.39 (`score/agreement.tsv`). Each model also predicts the other targets better than chance (`score/cross_target.tsv`), except that the Sack model barely predicts the yeast copy-number limit (Spearman 0.03). For example, the yeast copy-number model reaches AUC 0.57 on zebrafish retention. So the features carry a shared signal, not four unrelated ones.

**Validation on outcomes no model was trained on** (`score/validation.tsv`):

| Outcome | Metric | `score_model` | `score_composite` |
|---|---|---|---|
| Human 2R ohnolog (strict) | AUC | 0.62 | 0.56 |
| Toxic in SGD literature, among Sopko non-toxic yeast orthologs | AUC | 0.61 | 0.50 |
| pTriplo (Collins et al. 2022; realized) | Spearman | 0.17 | 0.30 |
| pHaplo (Collins et al. 2022; realized) | Spearman | 0.21 | 0.27 |

- **Ohnologs.** The model score ranks ohnologs higher, which is the sanity check in Test 2, and ohnolog status was never seen in training.
- **The yeast-toxicity model is the weak one.** On its own it does not separate ohnologs (AUC 0.50) and correlates slightly negatively with pTriplo. It mostly learns that complex subunits are *less* often toxic, which agrees with Sopko et al.'s finding that toxicity is regulatory, not stoichiometric. It passed the inclusion rule only narrowly. Dropping it is a defensible alternative, and its predictions are kept in their own column so that this can be done later.
- **The composite.** `score_composite` is the rank-average of MobiDB-lite disorder, number of curated complexes and HuRI degree. It tracks realized sensitivity (pTriplo) better than the model does, but does worse on the chromatin-independent outcomes. One reason may be that interaction degree is itself one of Collins' model inputs.

**What drives the score** (`score/importance.tsv`: permutation importance, plus the Spearman correlation of each feature with the model's predictions):
- Disorder measures are the most important features for every target, and higher disorder predicts higher sensitivity.
- TF status, GO development and signalling also raise the score.
- Complex membership matters for the yeast copy-number target, and for yeast toxicity, where it points the other way (see above).
- As a result, the top of the ranking is dominated by developmental and immune transcription factors (CEBPA/B/E, GATA3, SPI1, the HOX and GLI genes, FOS, EGR1). The bottom is small, ordered subunits of stoichiometric complexes (RNA polymerase II, LSm, SF3B, mitoribosome).
- Under the balance hypothesis, these complex subunits would be expected to be sensitive. That they rank low fits the evidence that excess subunits are degraded (Ishikawa et al. 2017), which the doc already raises.

**Correlates to keep in mind.**
- *Protein length.* The score correlates with protein length (Spearman 0.31). The yeast copy-number and zebrafish models' predictions each correlate with it at about 0.3, and the Sack model's at 0.18. Length correlates with gene length, which Test 3 already includes as a covariate.
- *Functional classes.* TFs have a median score of 0.71 against 0.49 for other genes. KZFPs have a median of 0.60, and olfactory receptors 0.30.

**Extrapolation.** 4,405 genes have neither a yeast nor a zebrafish ortholog, a rough proxy for young genes. None of them is in the yeast or zebrafish training sets, but 64% are in the Sack training set. Under 1% have any feature outside the range a model was trained on (`score/extrapolation.tsv`). So their scores are interpolated, not extrapolated. They still rest on the assumption that what predicts sensitivity in old genes also does in young ones.

### Columns of `intrinsic_score.tsv`

| Column | Meaning |
|---|---|
| `family_id`, `family_size` | Paralog family used for cross-fitting. It is also usable for grouped statistics later. |
| `pred_yeast_cnl` | Predicted −log2 copy-number limit (higher = lower limit = more sensitive). |
| `pred_yeast_toxic` | Predicted probability that the yeast ortholog is toxic when overexpressed. |
| `pred_sack` | Predicted rank of the Sack effect (out of 14,517). |
| `pred_zf_retained` | Predicted probability of 3R retention in zebrafish. |
| `score_model` | Mean percentile of the four predictions, 0–1. **The intrinsic score.** |
| `score_composite` | Mean percentile of disorder, curated complex count and HuRI degree, 0–1, for comparison. |

## Human T2T and primate mapping

`scripts/10_primates.R` (with `scripts/prep_primate_homologs.py`) maps `intrinsic_score.tsv` onto the protein-coding gene annotations (`gene_biotype=protein_coding`) of six RefSeq T2T genomes already in this repository:

- `intrinsic_score.T2T.tsv`: human `T2T-CHM13v2.0` (`GCF_009914755.1`, RS_2025_08);
- `primates/chimp.tsv`: chimpanzee `mPanTro3 v2.1` (`GCF_028858775.2`, TaxID 9598);
- `primates/bonobo.tsv`: bonobo `mPanPan1 v2.1` (`GCF_029289425.2`, TaxID 9597);
- `primates/gorilla.tsv`: western lowland gorilla `mGorGor1 v2.1` (`GCF_029281585.2`, TaxID 9595);
- `primates/pongo_abelii.tsv`: Sumatran orangutan `mPonAbe1 v2.1` (`GCF_028885655.2`, TaxID 9601);
- `primates/macaque.tsv`: rhesus macaque `T2T-MMU8v2.0` (`GCF_049350105.2`, TaxID 9544).

All six tables share the same 44-column schema, with one row per `protein_coding` gene record in the target GFF3, so they can be stacked directly across species.

### Two-tier mapping

NCBI's `gene_orthologs.gz` covers 1-to-1 orthologs cleanly (~17,600–17,900 genes per primate) but omits almost all multi-copy and lineage-specific duplicates, which RefSeq labels as `LOC...` records (3,568–5,167 protein-coding genes per non-human primate, plus 762 on `T2T-CHM13v2.0`). Each gene is therefore matched through ordered tiers; the first tier with a match decides:

1. **Official orthology / database IDs.**
   - *Human T2T:* GFF `HGNC` Dbxref (`hgnc_id`), then NCBI `GeneID` (`entrez_id`).
   - *Non-human primates:* NCBI `gene_orthologs.gz` (`ncbi_orthologs`, matching human `GeneID`s via `genes.tsv` and `T2T-CHM13v2.0`), then VGNC's complete vertebrate set (`vgnc`, matched by `VGNC` Dbxref or NCBI `GeneID`).
2. **Gene symbol (`symbol`).** Non-`LOC...` GFF gene names matched against current official HGNC symbols (including the 13 RefSeq mitochondrial names `ND1`–`ND6`, `COX1`–`COX3`, `CYTB`, `ATP6`, `ATP8` → `MT-*`). Matches through HGNC previous symbols, aliases or GFF synonyms are accepted only when confirmed by ≥60% CDS nucleotide identity, which avoids false alias collisions (such as `RSC1A1` → `DDI2` or `CTF2` → `CEBPZ`).
3. **RefSeq CDS sequence homology (`cds_homology`).** One representative CDS per `GeneID` (`NP_` preferred over `XP_`, then longest CDS) is extracted from each species' `*_fasta.tar.zst` archive and aligned with `minimap2` (`-c -k12 -w4 -A2 -B4 -O6,24 -E2,1 -r500,2000 -m30 -s40 --secondary=yes -N 50 -p 0.7`) against a reference CDS database covering 19,298 of the 19,360 human HGNC genes (`T2T-CHM13v2.0` supplemented by `GRCh38.p14` for 118 genes absent on the CHM13 haplotype, such as `GSTM1`, `CFHR1` and `UGT2B17`). Non-overlapping colinear blocks are merged per pair. A Tier-2 match requires sense-strand alignment with **nucleotide identity ≥ 70%**, **coverage ≥ 50% of the shorter CDS**, and **coverage ≥ 25% of the longer CDS**. Benchmarked against the 17,505 macaque–human pairs in `gene_orthologs.gz`, this alignment step recalls 99.7% of known orthologs (99.3% exact top-1 match).

Where a tier yields near-tied human candidates (in Tier 2, all qualifying hits within 98% of the top hit's matched bases), the primary `human_hgnc_id` breaks ties by symbol match, matched bases, CDS identity, non-missing score and human publication count (`n_pubs`). CDS identity and coverage against the chosen `human_hgnc_id` are also reported for Tier-1 matches.

### Handling annotation asymmetry across near-identical human paralogs

Although protein disorder and length dominate `score_model` on average, database features (`GO`, `CORUM`, `hu.MAP 3.0`, `HuRI` Space III) are not always annotated symmetrically across recent human duplicates—and `hu.MAP` comes from endogenous proteomics, where a silenced copy cannot be detected. For example, `HSPA1A` and `HSPA1B` encode 100% identical 641-aa proteins yet score `0.7015` and `0.2626`; `LGALS9` and `LGALS9C` (94.4% identical) score `0.7140` and `0.3006`.

To prevent annotation gaps on a derived copy from masquerading as low intrinsic sensitivity, every mapped row also summarizes the human **`paralog90` neighborhood**: all near-tied human candidates plus any human paralogs with ≥90% sequence identity over ≥90% of the shorter protein and ≥70% of the longer (from Ensembl bidirectional paralog identity and human self-CDS alignment; this groups `NOTCH2NLA/B/C/R` while keeping full-length `NOTCH2` separate). Alongside the primary `score_model` and `score_composite`, each table gives `score_model_paralog90_mean` and `score_model_paralog90_max` (and the same pair for `score_composite`).

### Duplicates, PAR loci and retrocopies

- **PAR and multi-locus GeneIDs.** Pseudoautosomal genes present on both chrX and chrY carry two GFF `gene` records with the same `ncbi_gene_id` (`n_gff_loci = 2`; 30–38 rows in human and the four great apes). Ortholog counts (`n_species_co_orthologs`, `n_species_in_human_paralog90`, `n_species_in_human_family`) and `ortholog_rel` (`one-to-one`, `one-to-many`, `many-to-one`, `many-to-many`, oriented human-to-species like `yeast_ortholog_type`) count distinct `ncbi_gene_id`s so PAR genes are not misclassified as duplications.
- **Coding exons and putative retrocopies.** `n_cds_exons` counts coding intervals separated by introns of at least 30 bp in RefSeq's `[location=...]` header, ignoring 1–5 bp frameshift-correction splits. In the great-ape RefSeq annotations, 825–1,040 mapped `LOC...` protein-coding genes are single-exon copies of multi-exon human genes (`n_cds_exons == 1` and `human_n_cds_exons >= 3`), such as intronless copies of `PPIA`, `RPL21` and `EEF1A1`. These are flagged with `putative_retrocopy = TRUE` so DNA duplicates can be analysed with or without processed retrocopies.

### Coverage summary (`primates/summary.tsv`)

Counts below are distinct `protein_coding` `ncbi_gene_id`s per assembly:

| Species | Distinct PC genes | Mapped (%) | Tier 1 (official + symbol) | Tier 2 (`cds_homology`) | `LOC...` mapped | Putative retrocopies | Median `score_model`: ohnolog / 1:1 / non-retro dup / retrocopy |
|---|---|---|---|---|---|---|---|
| `human` (T2T-CHM13v2.0) | 20,070 | 19,571 (97.5%) | 19,214 | 357 | 276 / 762 (36.2%) | 47 | 0.571 / 0.511 / 0.462 / 0.569 |
| `chimp` (mPanTro3 v2.1) | 22,543 | 20,845 (92.5%) | 18,318 | 2,527 | 2,532 / 4,145 (61.1%) | 847 | 0.572 / 0.513 / 0.461 / 0.413 |
| `bonobo` (mPanPan1 v2.1) | 22,895 | 21,237 (92.8%) | 17,724 | 3,513 | 3,540 / 5,167 (68.5%) | 1,040 | 0.571 / 0.514 / 0.461 / 0.419 |
| `gorilla` (mGorGor1 v2.1) | 22,640 | 21,077 (93.1%) | 17,714 | 3,363 | 3,386 / 4,918 (68.9%) | 833 | 0.566 / 0.514 / 0.457 / 0.395 |
| `pongo_abelii` (mPonAbe1 v2.1) | 22,203 | 20,692 (93.2%) | 17,685 | 3,007 | 3,019 / 4,481 (67.4%) | 825 | 0.568 / 0.515 / 0.438 / 0.395 |
| `macaque` (T2T-MMU8v2.0) | 21,513 | 19,727 (91.7%) | 17,892 | 1,835 | 1,863 / 3,568 (52.2%) | 321 | 0.569 / 0.514 / 0.436 / 0.441 |

Across every primate species, the Test 2 duplicability ordering holds: 2R ohnolog orthologs (~0.57) > 1-to-1 orthologs (~0.51) > non-retrocopy multi-copy duplicates (~0.44–0.46) > putative processed retrocopies (~0.39–0.42 in apes). The ~7–8% of primate `protein_coding` genes left `unmapped` are mainly short partial duplication fragments covering <25% of large human proteins (such as `MALRD1`-like and `EYS`-like fragments), families pseudogenized in humans (such as `ELOA3`, which HGNC classes solely as pseudogenes `ELOA3P`/`B`/`C`/`D`), and uncharacterized `LOC...`/`FLJ...` ORFs with no human protein-coding homolog.

### Columns of `intrinsic_score.T2T.tsv` and `primates/<species>.tsv`

| Column | Meaning |
|---|---|
| `species` | `human`, `chimp`, `bonobo`, `gorilla`, `pongo_abelii` or `macaque`. |
| `gff_id`, `symbol`, `ncbi_gene_id` | Target gene record ID, gene symbol (`Name`) and NCBI `GeneID` from the RefSeq GFF3. |
| `seqid`, `start`, `end`, `strand` | 1-based genomic coordinates on the target RefSeq T2T assembly. |
| `cds_len_bp`, `n_cds_exons`, `n_gff_loci` | Representative RefSeq CDS length (bp), coding exon count (introns ≥ 30 bp), and number of GFF loci sharing `ncbi_gene_id` (`2` for X/Y PAR genes). |
| `status`, `method` | `mapped` or `unmapped`; winning tier (`hgnc_id`, `entrez_id`, `ncbi_orthologs`, `vgnc`, `symbol`, `cds_homology`). |
| `cds_ident`, `cds_qcov`, `cds_tcov` | Nucleotide identity and query/human CDS coverage (`0`–`1`) to `human_hgnc_id`. |
| `ortholog_rel` | `one-to-one`, `one-to-many`, `many-to-one` or `many-to-many` (human-to-species, across connected `paralog90` components). |
| `n_species_co_orthologs`, `n_species_in_human_paralog90`, `n_species_in_human_family` | Distinct `ncbi_gene_id`s in this assembly sharing the same `human_hgnc_id`, `paralog90` component, or human paralog `family_id`. |
| `putative_retrocopy` | `TRUE` when `n_cds_exons == 1` and `human_n_cds_exons >= 3`. |
| `human_hgnc_id`, `human_symbol`, `human_entrez`, `human_n_cds_exons` | Primary matched human gene and its RefSeq coding exon count. |
| `human_family_id`, `human_family_size` | Human paralog family from `intrinsic_score.tsv`. |
| `human_is_ohnolog_2R`, `human_is_tf`, `human_is_kzfp`, `human_is_olfr`, `human_is_pcdh` | Human functional/duplication stratifiers and Test 3 cluster exclusions. |
| `pred_yeast_cnl`, `pred_yeast_toxic`, `pred_sack`, `pred_zf_retained`, `score_model`, `score_composite` | Predictions and scores of `human_hgnc_id` from `intrinsic_score.tsv`. |
| `n_human_paralog90`, `human_paralog90_symbols` | Size and gene symbols of the human ≥90%-identity paralog / near-tied co-ortholog neighborhood. |
| `score_model_paralog90_mean`, `score_model_paralog90_max`, `score_composite_paralog90_mean`, `score_composite_paralog90_max` | Mean and max of `score_model` and `score_composite` across the `paralog90` neighborhood. |
