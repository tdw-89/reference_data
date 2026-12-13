# Indicators of intrinsic triplosensitivity: data build

This folder holds one table of gene-level indicators for every human protein-coding gene, built as set out in the "Getting the indicator data" section of the *Indicators of intrinsic triplosensitivity* doc. This note records what was downloaded, what each column means, and the choices made where the plan left room. It was built on 13 December 2026.

## Files

| File | What it is |
|---|---|
| `intrinsic_indicators.tsv` | The result: 19,360 genes × 46 columns, one row per gene, keyed by HGNC ID. |
| `genes.tsv` | The gene table and ID crosswalk (HGNC, Ensembl, Entrez, UniProt, MANE Select). |
| `indicators/*.tsv` | One table per indicator group, before the join. |
| `manifest.tsv` | Every input file, its source, release, download date, size and checksum. |
| `scripts/download.sh` | Fetches all inputs into `raw/`. `scripts/fetch_mobidb.py` pages through the MobiDB API for it. |
| `scripts/run_all.sh` | Rebuilds everything from `raw/` (R, with `data.table` and `jsonlite`). |
| `raw/` | The downloads. Not in git (about 600 MB); run `scripts/download.sh` to fetch them again. |

## Still missing

Three paper supplements could not be fetched by script. Their columns are present but NA.

| Columns | Source needed |
|---|---|
| `is_kzfp`, `kzfp_cluster` | Supplemental Table S1 of de Tribolet-Hardy et al. 2023, Genome Research ([PMC10547255](https://pmc.ncbi.nlm.nih.gov/articles/PMC10547255/)). |
| `yeast_cnl` | The gTOW copy-number table in the supplement of Makanae et al. 2013, Genome Research ([PMC3561871](https://pmc.ncbi.nlm.nih.gov/articles/PMC3561871/)). |
| `sack_l2fc_hmec`, `sack_l2fc_hpne`, `sack_l2fc_imr90` | Supplementary tables S1–S7 of Sack et al. 2018, Cell ([PMC6643283](https://pmc.ncbi.nlm.nih.gov/articles/PMC6643283/)). Which table holds the per-ORF screen results still needs checking. |

PubMed Central started showing a CAPTCHA after a few requests, so these need downloading by hand. Once they are in `raw/`, `06_yeast.R`, `04_function.R` and `07_sack.R` need a few lines each to read them.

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
- **Exclusions for Test 3.** `is_olfr` and `is_pcdh` come from HGNC gene groups ("Olfactory receptors, family …" and "Clustered protocadherins", not the non-clustered ones).

## Ohnologs

- **Human 2R.** Taken from the existing copy in `human/ohnologs/`, at the strict criterion. OHNOLOGS uses older Ensembl IDs, so a failed ID match falls back to the symbol. 71 of 4,940 genes did not match: readthroughs, clone-based names, and genes since reclassified as pseudogenes.
- **Zebrafish 3R.** The strict 3R pairs were downloaded from the OHNOLOGS site, as were the human ones. Zebrafish orthologs of each human gene come from HCOP, kept when at least three resources support them. A 3R pair is matched to HCOP's zebrafish genes by Ensembl ID, or by ZFIN symbol where the ID has been retired. 1,832 of the 2,536 pairs have both members among those orthologs.
- **Retention rule.** `zf_3r_retained` is TRUE when two of a gene's zebrafish orthologs form a 3R pair, and FALSE when it has exactly one ortholog. It is NA when there is no ortholog, or when there are several that do not form a 3R pair. The plan did not cover that last case; it may reflect later small-scale duplication rather than 3R retention. `zf_n_orthologs` gives the count either way.

## Yeast

- **Orthologs** are from HCOP, kept when at least three resources support them. `yeast_ortholog_type` describes the whole group around a human gene (one-to-one, one-to-many and so on), and `yeast_orfs` lists the yeast genes. Genes with no supported yeast ortholog get NA in every yeast column.
- **Toxicity** uses SGD rows with mutant type "overexpression" and one of these phenotypes: decreased vegetative growth or growth rate, inviable, decreased viability, or decreased competitive fitness. Rows where a chemical was added were left out, because those describe drug sensitivity. A human gene is flagged if any of its yeast orthologs is.
  - `yeast_oe_toxic_sopko`: SGD rows from Sopko et al. 2006.
  - `yeast_oe_toxic_sgd`: all qualifying SGD rows, which includes the two screens as well as the small-scale literature.
  - `yeast_gtow_sensitive`: SGD rows from Makanae et al. 2013. These are the 115 dosage-sensitive genes only. It is a stand-in until `yeast_cnl`, the full per-gene copy-number limit, can be read from the paper's supplement.
