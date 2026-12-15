# Indicators of intrinsic triplosensitivity

Dec 12, 2026 · @Tom

## pTriplo is not independent of H3K9me3

pTriplo can't measure intrinsic triplosensitivity, for two reasons. First, H3K9me3-defined chromatin states are among the model's inputs. Second, its training signal measures realized, not intrinsic, sensitivity. Ohnolog status is not an input, so the ohnolog–pTriplo association is not built into the score.

**How pTriplo is built** ([Collins et al. 2022](https://doi.org/10.1016/j.cell.2022.06.036), Methods):

- **Gene-level signal:** rare-CNV duplication associations, meta-analysed across about 950,000 individuals and 54 disorders. They were converted to a Bayesian false-discovery probability (BFDP) per gene.
- **Truth sets:** 178 curated triplosensitive genes had their BFDP set to 0, and 150 triploinsensitive genes had theirs set to 1.
- **Model:** an ensemble of eight machine-learning models predicts the BFDP from 145 gene-level features. The features are first Box-Cox transformed and collapsed by PCA into "eigenfeatures" that keep 99% of the variance. So no single feature can be dropped without retraining.
- **Chromatin features:** Roadmap Epigenomics 18-state ChromHMM across 98 tissues, as the mean and SD per state per gene. These include state 13 "Het" (H3K9me3) and state 12 "ZNF/Rpts" (H3K36me3 + H3K9me3), plus 20 chromatin PCs, repeat coverage and EpiScore.

**The training labels are also realized measures.** A triplosensitive truth gene must meet three of four criteria:

- missense constraint;
- a ClinGen/DECIPHER triplosensitive or gain-of-function disease mechanism;
- intolerance of high-expressor outliers in GTEx;
- no whole-gene duplication among 8,342 gnomAD-SV non-neuro samples.

A triploinsensitive gene needs frequent high-expressor outliers and at least one whole-gene duplication in gnomAD-SV. If H3K9me3 silences the extra copy, a gene passes both the expression and the CNV criteria for tolerance.

**Genome-wide Spearman correlation with pTriplo** (18,641 genes, from Collins' released feature matrix; all are model inputs):

| Feature | What it measures | ρ with pTriplo |
| --- | --- | --- |
| chromhmm\_13\_Het\_mean | Fraction of gene in H3K9me3 heterochromatin, mean of 98 tissues | −0.21 |
| chromhmm\_12\_ZNF/Rpts\_mean | H3K36me3 + H3K9me3 state (KZFP clusters, repeats) | −0.09 |
| chromhmm\_18\_Quies\_mean | No marks | −0.33 |
| chromhmm\_1\_TssA\_mean | Active promoter | +0.24 |
| repeat\_cov | Repeat coverage of the gene | +0.09 |
| ppi\_degree | Protein–protein interaction degree | +0.24 |
| n\_tissues\_expressed | GTEx expression breadth | +0.39 |
| median\_expression\_mean | GTEx expression level | +0.42 |
| gnomad\_oe\_lof\_upper | LOEUF (loss-of-function constraint) | −0.61 |

A correlation is not a feature weight, since the features enter as PCs. Still, H3K9me3 coverage and expression both feed the score directly. Expression is also the route by which a silencing mark would act.

The raw per-gene duplication association statistics are released separately (`Collins_rCNV_2022.gene_association_sumstats` on [Zenodo](https://zenodo.org/records/6347673)). They are free of model features but noisy for most genes.

## Intrinsic and realized triplosensitivity

**Intrinsic triplosensitivity** is the fitness cost of a third copy that is expressed like the other two. It is set by what the protein does: what it binds, whether it works in fixed stoichiometry, whether it sits at a regulatory node. **Realized triplosensitivity** is what is observed in carriers: the intrinsic cost, scaled by how much the extra copy is actually expressed and how much excess protein survives.

```latex
\text{realized} \approx \text{intrinsic} \times (1 - \text{buffering})
```

Buffering can be transcriptional (H3K9me3, DNA methylation, dosage-sharing down-regulation) or post-translational (degradation of excess subunits). Under the heterochromatin-buffering hypothesis, small-scale duplicates that persist are of two kinds:

- intrinsically tolerant genes, which need no buffering;
- intrinsically sensitive genes that are buffered.

Both kinds show low realized sensitivity, so pTriplo can't distinguish them.

An indicator of intrinsic sensitivity must therefore be causally upstream of chromatin at the human locus. That means one of two things:

- a property of the protein product: structure, binding or complex membership;
- a measurement in a system where the locus chromatin is bypassed or absent, such as cDNA overexpression or a yeast ortholog. *S. cerevisiae* has neither H3K9 methylation nor DNA methylation.

## Protein complex membership

Membership in a multi-subunit complex is the classic balance-hypothesis indicator. For triplosensitivity, though, it is weaker than it looks, because excess subunits are often degraded.

**Evidence for:**

- In yeast, complex subunits are harmful both under- and over-expressed, and rarely belong to large gene families ([Papp et al. 2003](https://doi.org/10.1038/nature01771)).
- Genome-wide copy-number limits in yeast show:
  - 115 genes tolerate 10 or fewer copies, and over 80% of genes tolerate about 100 copies;
  - the sensitive genes tend to be highly expressed complex members;
  - some toxicity is rescued by co-amplifying partner subunits ([Makanae et al. 2013](https://doi.org/10.1101/gr.146662.112)).
- After small-scale duplication, deletion phenotypes differ between duplicate types only for complex members ([Hakes et al. 2007](https://doi.org/10.1186/gb-2007-8-10-r209)).
- For general theory, see [Birchler & Veitia 2007](https://doi.org/10.1105/tpc.106.049338), [Veitia et al. 2008](https://doi.org/10.1016/j.tig.2008.05.005) and [Birchler & Veitia 2012](https://doi.org/10.1073/pnas.1207726109).

**Evidence that complex membership predicts buffering instead:**

- About 10% of yeast genes are dosage-compensated at the protein level when their copy number rises, mostly complex subunits. The mechanism is ubiquitin-dependent degradation ([Ishikawa et al. 2017](https://doi.org/10.1371/journal.pgen.1006554)).
- Complex subunits are recurrently buffered at the protein level in aneuploid human cancers ([Schukken & Sheltzer 2022](https://doi.org/10.1101/gr.276378.121)).
- Subunits are synthesised in stoichiometric proportion with no general feedback on synthesis, so excess is handled after translation ([Taggart & Li 2018](https://doi.org/10.1016/j.cels.2018.11.003)).
- Most overexpression toxicity in yeast looks like regulatory imbalance, not stoichiometry ([Sopko et al. 2006](https://doi.org/10.1016/j.molcel.2005.12.011)).
- In mammalian duplicates, complex-member genes are not consistently heavily methylated in the gene body ([Chang & Liao 2012](https://doi.org/10.1093/molbev/msr174)). This suggests complexes may rely on proteolysis, not chromatin.

**Measures:**

- binary membership;
- number of complexes;
- complex size;
- whether the protein is an obligate (core) subunit.

**Sources:** CORUM ([Tsitsiridis et al. 2023](https://doi.org/10.1093/nar/gkac1015)), Complex Portal ([Meldal et al. 2022](https://doi.org/10.1093/nar/gkab991)) and hu.MAP 2.0 ([Drew et al. 2021](https://doi.org/10.15252/msb.202010016)).

The proteolysis evidence is itself a prediction. If complex members are buffered post-translationally, they should show *less* need for H3K9me3 than equally sensitive non-complex genes.

## Interaction degree, intrinsic disorder and promiscuous binding

Intrinsic disorder is the best-supported protein-level predictor of overexpression toxicity, and it is the closest match to the "weakly or promiscuously binding" idea. [Vavouri et al. 2009](https://doi.org/10.1016/j.cell.2009.04.029) tested candidate causes of yeast overexpression phenotypes and found:

- intrinsic disorder and interaction promiscuity explain much of the toxicity;
- disordered regions make mass-action-driven, non-specific interactions as concentration rises;
- the pattern holds in *Drosophila* and *C. elegans* and marks dosage-sensitive oncogenes in mouse and human;
- dosage-sensitive genes are tightly regulated at the transcript, RNA and protein level.

That last point matters here: tight regulation is the kind of control your hypothesis says heterochromatin could supply.

**Measures:**

- **Disordered fraction of the canonical protein:** from IUPred3 ([Erdős et al. 2021](https://doi.org/10.1093/nar/gkab408)), or from AlphaFold pLDDT < 50 ([Tunyasuvunakool et al. 2021](https://doi.org/10.1038/s41586-021-03828-1)). Low pLDDT tracks disorder well ([Akdel et al. 2022](https://doi.org/10.1038/s41594-022-00849-w)).
- **Longest disordered segment:** captures exposed binding surfaces better than the fraction does.
- **Interaction degree:** take it from HuRI ([Luck et al. 2020](https://doi.org/10.1038/s41586-020-2188-x)), a systematic binary screen that is not biased toward well-studied genes. STRING v12 ([Szklarczyk et al. 2023](https://doi.org/10.1093/nar/gkac1000)) is already in `dicty_data/.../h_sapiens/STRING`, but its degree tracks research effort. Use the experimental channel only, or normalise by publication count.

**Caveat:**

- `ppi_degree` is one of Collins' 145 features (ρ = +0.24 with pTriplo), so degree is not independent of pTriplo either.
- Disorder is not a feature, but it correlates with TF and signalling function, which are covered next.

## Direct overexpression screens

Overexpression screens measure toxicity directly while bypassing the native locus. That makes them the cleanest intrinsic measure available, but coverage of human genes, and especially of young duplicates, is the limit.

| Screen | System | Result | Use here |
| --- | --- | --- | --- |
| [Sopko et al. 2006](https://doi.org/10.1016/j.molcel.2005.12.011) | Yeast, 5,280 inducible ORFs | 769 genes (\~15%) slow growth; enriched for cell-cycle genes, signalling molecules and TFs | Toxicity of the yeast ortholog |
| [Makanae et al. 2013](https://doi.org/10.1101/gr.146662.112) | Yeast, copy-number limits (genetic tug-of-war) | 115 genes with limits of 10 or fewer copies | Graded copy-number limit of the ortholog |
| [Sack et al. 2018](https://doi.org/10.1016/j.cell.2018.02.037) | Human cell lines, barcoded ORF libraries | About 10% of genes regulate proliferation, mostly cell-type specific | Proliferation effect, not general toxicity |
| [Joung et al. 2023](https://doi.org/10.1016/j.cell.2022.11.026) | Human ES cells, TF ORF overexpression | Atlas of TF isoforms that drive differentiation | TFs only |

**Strengths:**

- The cDNA is expressed from an exogenous promoter, so the human locus's chromatin plays no part.
- Yeast lacks the marks entirely.

**Limits:**

- Yeast orthologs exist mainly for conserved core genes. Vertebrate-specific young duplicates, the class your hypothesis is about, are mostly missing.
- Human screens read out proliferation or fate, not organismal fitness.
- Overexpression levels are far above a single extra copy. For how to read them quantitatively, see [Prelich 2012](https://doi.org/10.1534/genetics.111.136911) and [Moriya 2015](https://doi.org/10.1091/mbc.E15-07-0512).

## Evolutionary signatures

Copy-number history is strong evidence of dosage sensitivity, but most of it is realized evidence. If buffering lets sensitive genes duplicate, the buffered genes will look tolerant here too. Retention after whole-genome duplication (WGD) is the exception.

**Signatures and what they reflect:**

- **Retention after WGD:** WGD duplicates every gene at once, so balance is kept, and retention reflects sensitivity to relative dose. Human ohnologs are depleted of later small-scale duplication (SSD), are refractory to CNV and are enriched for disease ([Makino & McLysaght 2010](https://doi.org/10.1073/pnas.0914697107)). This is intrinsic, but using it means ohnolog status, the variable just excluded.
- **An alternative account of ohnolog retention:** many ohnologs may be retained because they are prone to dominant deleterious mutations, not because of dosage balance as such ([Singh et al. 2012](https://doi.org/10.1016/j.celrep.2012.09.034)).
- **Refractoriness to SSD:** few later SSDs and small gene families ([Papp et al. 2003](https://doi.org/10.1038/nature01771); [Makino & McLysaght 2010](https://doi.org/10.1073/pnas.0914697107)). This is realized, and circular for your question, since it is SSD survival itself.
- **CNV deserts:** even non-ohnolog neighbours of ohnologs rarely carry CNVs ([Makino et al. 2013](https://doi.org/10.1038/ncomms3283)). This is realized, and it is regional, not gene-specific.
- **Copy-number conservation across mammals:** genes in pathogenic CNVs have more conserved copy number ([Rice & McLysaght 2017](https://doi.org/10.1038/ncomms14366)). This is realized, though less tied to human chromatin.
- **eQTL breadth:** dosage-sensitive genes are depleted of broad-tissue eQTLs and carry tissue-restricted ones ([Rice et al. 2025](https://doi.org/10.1093/gbe/evaf132)). This is realized, since it reads expression variation.

**One way to keep the WGD logic without human ohnolog status:** ask whether the zebrafish orthologs of each human gene were retained after the teleost-specific WGD. Retention in an independent WGD lineage is a property of the gene family, not of human chromatin. This needs a source for teleost ohnologs. The Ensembl zebrafish paralogs in `zebrafish_and_stickleback` may already supply one.

For reviews that link these signatures to disease, see [Rice & McLysaght 2017 (BMC Biol)](https://doi.org/10.1186/s12915-017-0418-y) and [Kondrashov & Koonin 2004](https://doi.org/10.1016/j.tig.2004.05.001). The latter covers the shared logic of dominance and duplicate fate.

## Functional classes

Transcription factors, signalling and cell-cycle regulators, and developmental genes recur as dosage-sensitive across independent screens. This makes functional class a cheap, chromatin-independent covariate or stratifier.

- **TFs:** enriched among toxic overexpressors in yeast ([Sopko et al. 2006](https://doi.org/10.1016/j.molcel.2005.12.011)). A curated human list is in [Lambert et al. 2018](https://doi.org/10.1016/j.cell.2018.01.029).
- **Signalling molecules and cell-cycle-regulated genes:** also enriched in [Sopko et al. 2006](https://doi.org/10.1016/j.molcel.2005.12.011). Dosage-sensitive oncogenes are disordered and promiscuous ([Vavouri et al. 2009](https://doi.org/10.1016/j.cell.2009.04.029)).
- **Cytoskeletal organisation and intracellular transport:** enriched among low copy-number-limit genes in yeast ([Makanae et al. 2013](https://doi.org/10.1101/gr.146662.112)).
- **Developmental genes:** enriched in pathogenic human CNVs ([Rice & McLysaght 2017](https://doi.org/10.1038/ncomms14366)).

There is one confound specific to this project. KRAB zinc-finger genes are TFs, yet they  are also the main H3K9me3-covered paralog class. A TF stratum would need KZFPs analysed separately, or it will show a spurious link between sensitivity and H3K9me3.

## Which indicators are usable

The usable intrinsic indicators are disorder, complex membership, HuRI degree, functional class and yeast-ortholog toxicity. Expression-, constraint- and CNV-based metrics are downstream of the mechanism being tested and should be avoided.

| Indicator | Upstream of locus chromatin? | Collins model input? | Covers young human duplicates? | Verdict |
| --- | --- | --- | --- | --- |
| Disordered fraction (IUPred3, AlphaFold pLDDT) | Yes, protein sequence | No | Yes, every protein | Primary |
| Complex membership (CORUM, hu.MAP) | Yes | No | Partly; annotation favours conserved complexes | Primary; expect post-translational buffering |
| Interaction degree, HuRI | Yes | Yes (`ppi_degree`, from another source) | Partly | Secondary |
| Functional class (TF, kinase, cell cycle) | Yes | No | Yes | Stratifier; handle KZFPs separately |
| Yeast-ortholog toxicity or copy limit | Yes; no H3K9me3 in yeast | No | Rarely | Validation subset |
| Human ORF overexpression screens | Yes; exogenous promoter | No | Partly | Validation subset |
| Teleost WGD retention of orthologs | Yes; another lineage | No | Partly | Worth building |
| Human ohnolog status | Yes | No | No, by definition | Already used; can't apply to SSDs |
| SSD refractoriness, CNV frequency | No; realized | Yes (`exac_dup_z`, `ccdg_dup`) | Yes | Avoid |
| Expression level, breadth, noise | No; downstream of marks | Yes (GTEx features) | Yes | Avoid as predictor; collider if adjusted |
| LOEUF, missense constraint | Partly; selection on sequence, not dose | Yes; also in truth-set criteria | Yes | Haploinsufficiency more than triplosensitivity; secondary |

Expression should not be used as a covariate either. Under the hypothesis, mark → lower expression → lower realized sensitivity. Adjusting for expression would remove the effect being tested. For expression-noise evidence, see [Fraser et al. 2004](https://doi.org/10.1371/journal.pbio.0020137). For expression-variance dosage tolerance, see [Mohammadi et al. 2019](https://doi.org/10.1126/science.aay0256). Both are realized measures.

## Getting the indicator data

All eight indicators marked upstream of locus chromatin can be built from downloads and table joins, with no scores to calculate. Two sub-sources are dropped: the Joung et al. 2023 TF atlas, because a per-TF score means reprocessing pooled single-cell data, and the obligate-subunit measure, because no source annotates it. LOEUF, marked only partly upstream, is left out.

### Step 0: gene table and ID crosswalk

The sources below key on UniProt, Ensembl gene, HGNC symbol or yeast systematic name, so one crosswalk comes first.

1. Download the HGNC complete set (`hgnc_complete_set.txt`). It carries HGNC ID, symbol, previous symbols, Ensembl gene, Entrez, UniProt and gene group.
2. Download the NCBI MANE Select summary to fix one canonical transcript and protein per gene.
3. Keep protein-coding genes. Use HGNC ID as the primary key, and map to Collins' GRCh37 names and your T2T gene set through it.

**Output:** `genes.tsv` with hgnc\_id, symbol, ensg, entrez, uniprot, mane\_enst.

### Disordered fraction

1. Download [MobiDB](https://mobidb.org/) annotations for the human reference proteome (UP000005640) through its bulk download or API ([2025 update](https://doi.org/10.1093/nar/gkae969)). Select the consensus disorder track and the AlphaFold-derived disorder track. Both are precomputed, so IUPred3 and AlphaFold-disorder need no local run.
2. Per canonical UniProt accession, disordered fraction = disordered residues ÷ protein length, from the region coordinates.
3. Longest disordered segment = the longest single region.
4. Flag genes whose UniProt canonical isoform differs in length from the MANE protein.

**Output:** disorder\_frac\_consensus, disorder\_frac\_alphafold, longest\_idr\_aa.

### Complex membership

1. Download all complexes from [CORUM 5.0](https://doi.org/10.1093/nar/gkae1033) (7,193 mammalian complexes) and keep the human ones.
2. Download the human ComplexTAB file from the [Complex Portal](https://doi.org/10.1093/nar/gkae1085), curated set only. Count members of a "molecule set" (interchangeable paralogs) as members.
3. Download [hu.MAP 3.0](https://doi.org/10.1038/s44320-025-00121-5) complexes with their confidence level, from humap3.proteincomplexes.org or its Hugging Face release. The Complex Portal's predicted human set is a copy of these, so use only one.
4. Explode subunit lists to one row per complex and UniProt accession.
5. Per gene, compute membership, number of complexes and median complex size. Keep curated (CORUM + Complex Portal) and predicted (hu.MAP) columns separate.

**Output:** in\_complex\_curated, n\_complex\_curated, med\_size\_curated, and the same three for hu.MAP.

### Interaction degree

1. Download HuRI from [interactome-atlas.org](http://www.interactome-atlas.org/). It is a tab-separated file of interacting pairs as Ensembl gene IDs ([Luck et al. 2020](https://doi.org/10.1038/s41586-020-2188-x)).
2. Degree = number of distinct partners. Record homodimers in a separate flag.
3. Take the list of screened ORFs from the HuRI release or the paper's supplement. Genes outside the screened space get NA, not 0.
4. Optional STRING degree: use the `experiments` channel of the human `protein.links.detailed` v12 file, if your copy is the combined-score file. Download NCBI `gene2pubmed` for publication counts per gene.

**Output:** huri\_degree, huri\_homodimer, huri\_screened, string\_exp\_degree, n\_pubs.

### Functional class

1. **TFs:** download `DatabaseExtract_v_1.01.csv` from [humantfs.ccbr.utoronto.ca](https://humantfs.ccbr.utoronto.ca/download.php). Keep rows with "Is TF?" = Yes, and keep the DBD column.
2. **KZFPs:** take Supplemental Table S1 of [de Tribolet-Hardy et al. 2023](https://doi.org/10.1101/gr.277722.123), which lists 378 protein-coding human KZFPs and their genomic clusters. Use it for the KZFP flag rather than inferring KRAB status from the Lambert DBD column.
3. **Kinases, cell cycle, signalling, development:** download `goa_human.gaf` and `go-basic.obo`. Flag genes annotated to protein kinase activity (GO:0004672), cell cycle (GO:0007049), signal transduction (GO:0007165) and developmental process (GO:0032502), including descendant terms through is\_a and part\_of. The last two are broad and will tag a large share of genes.
4. **Cluster exclusions for Test 3:** take olfactory-receptor and clustered-protocadherin membership from the HGNC gene group column already in `genes.tsv`.

**Output:** is\_tf, tf\_dbd, is\_kzfp, kzfp\_cluster, is\_kinase, go\_cell\_cycle, go\_signalling, go\_development, is\_olfr, is\_pcdh.

### Human ohnolog status

This is already in hand. To refresh it, download the human ohnolog pairs from [OHNOLOGS v2](http://ohnologs.curie.fr) ([Singh & Isambert 2020](https://doi.org/10.1093/nar/gkz909)) at the same criterion (strict, intermediate or relaxed) you used before. OHNOLOGS v2 uses older Ensembl IDs, so map retired IDs with Ensembl's ID History Converter or join through HGNC symbols.

**Output:** is\_ohnolog\_2R.

### Yeast-ortholog toxicity and copy-number limit

1. Download the human–*S. cerevisiae* file from [HCOP](https://genenames.org/tools/hcop) ([Yates et al. 2021](https://doi.org/10.1093/bib/bbab155)). Keep pairs supported by at least three resources, and record one-to-one versus one-to-many.
2. Download the supplementary Excel file of [Makanae et al. 2013](https://doi.org/10.1101/gr.146662.112) and take the per-gene copy number from the genome-wide gTOW run. Check that it covers all genes tested, not only the 115 sensitive ones.
3. Take the 769 overexpression-toxic genes from the supplement of [Sopko et al. 2006](https://doi.org/10.1016/j.molcel.2005.12.011).
4. Download SGD's `phenotype_data.tab`. Keep rows with mutant type "overexpression" and a growth or viability phenotype. This adds the small-scale literature to the two screens.
5. Join on yeast systematic name. Where one human gene maps to several yeast genes, keep the lowest copy-number limit and an any-toxic flag.

**Output:** yeast\_ortholog\_type, yeast\_cnl, yeast\_oe\_toxic\_sopko, yeast\_oe\_toxic\_sgd.

### Human ORF overexpression screens

1. Download the supplementary tables of [Sack et al. 2018](https://doi.org/10.1016/j.cell.2018.02.037). Take per-ORF log2 fold change from the HMEC, HPNE and IMR90 screens, one column per cell line.
2. Collapse to one value per gene where several ORFs or barcodes map to it, and map symbols through HGNC previous symbols.
3. **Dropped: Joung et al. 2023.** Its data are pooled single-cell RNA-seq, so a per-TF effect needs barcode assignment and per-TF differential expression on the raw counts. It also covers TFs only.

CRISPRa screens are not a substitute, because they act on the endogenous locus, so its chromatin is in play.

**Output:** sack\_l2fc\_hmec, sack\_l2fc\_hpne, sack\_l2fc\_imr90.

### Teleost WGD retention

1. Download the zebrafish 3R-ohnolog pairs from the [OHNOLOGS v2](http://ohnologs.curie.fr) download page, at a stated criterion.
2. Get human–zebrafish orthologs from the same HCOP download (at least three resources), or from the Ensembl zebrafish data in `zebrafish_and_stickleback`.
3. Per human gene, count zebrafish co-orthologs. Retained = two co-orthologs that form an OHNOLOGS 3R pair. Lost = exactly one ortholog. NA = no zebrafish ortholog.
4. Map OHNOLOGS' older zebrafish Ensembl IDs through the ID History Converter or ZFIN symbols.

OHNOLOGS v2 also covers three other teleosts, so the same steps give a retention count across species if one fish is too noisy.

**Output:** zf\_n\_orthologs, zf\_3r\_retained.

### Final join

Left-join every output onto `genes.tsv` by hgnc\_id: one row per protein-coding gene, with NA where a source doesn't cover the gene. Keep the download date and release of each file in a manifest beside it.

## Testing the buffering hypothesis

The hypothesis makes interaction predictions. Intrinsic sensitivity should predict repressive marks in duplicated genes, most of all in young ones, and not in single-copy genes. Main effects alone can't separate it from the confound "marked genes are tissue-restricted and tolerant".

**Background:**

- [Rodin & Riggs 2003](https://doi.org/10.1007/s00239-002-2446-6) proposed that epigenetic silencing aids duplicate survival.
- Young mammalian duplicates are down-regulated to single-copy levels ([Lan & Pritchard 2016](https://doi.org/10.1126/science.aad8411); [Qian et al. 2010](https://doi.org/10.1016/j.tig.2010.07.002)).
- Duplicate promoters start heavily methylated and lose methylation with age, usually asymmetrically within a pair ([Keller & Yi 2014](https://doi.org/10.1073/pnas.1321420111)).
- Upstream methylation accompanies dosage rebalancing ([Chang & Liao 2012](https://doi.org/10.1093/molbev/msr174)).

**Tests, in order:**

1. **Score every coding gene.** Compute disordered fraction, complex membership, HuRI degree and TF/KZFP class. H3K9me3 coverage already exists for all coding genes: it is the background set in Figure 5.
2. **Sanity check on duplicability.** Intrinsic score should be lower in SSD genes than in single-copy genes, and higher in ohnologs ([Makino & McLysaght 2010](https://doi.org/10.1073/pnas.0914697107)). If this fails, the indicators aren't capturing dosage sensitivity.
3. **Core test.** Fit `HasK9me3 ~ intrinsic × duplicated + gene length + cluster membership` over all coding genes. Then within duplicated genes, fit it with `× age bin`. The prediction is a positive intrinsic slope in young SSDs, flat in single-copy genes. Repeat for TE density and promoter methylation, and run once with the KZFP, olfactory-receptor and protocadherin clusters excluded.
4. **Within-pair asymmetry.** Both partners share the intrinsic score. If buffering silences one copy, young pairs with high intrinsic scores should show more unequal H3K9me3 or methylation between partners.
5. **pTriplo as an outcome.** The prediction is a negative H3K9me3 slope on pTriplo among intrinsically sensitive genes, and none among tolerant ones. Because H3K9me3 is a model input, repeat the test with Collins' raw gene-level duplication association statistics in place of pTriplo.

**Results so far:**

| Group | pTriplo with H3K9me3 | pTriplo without | Marked |
| --- | --- | --- | --- |
| Ohnolog paralog genes | 0.56 | 0.55 | 52% |
| Non-ohnolog paralog genes | 0.30 | 0.33 | 40% |

- Taking ohnolog status as the intrinsic indicator, the buffering prediction fails among ohnologs and holds among non-ohnologs.
- One reading: ohnologs are about 500 million years old and kept as balanced sets, so buffering is not expected in them.
- The other reading: the non-ohnolog effect is the tissue-restriction confound.
- Tests 3 and 4 separate the two readings.

## References

Every entry below was checked against PubMed for authors, year, journal and DOI. Claims about Collins et al. come from the full text ([PMC9742861](https://pmc.ncbi.nlm.nih.gov/articles/PMC9742861/)) and the released feature matrix ([Zenodo 6347673](https://zenodo.org/records/6347673)).

- Akdel M et al. 2022. A structural biology community assessment of AlphaFold2 applications. *Nat Struct Mol Biol* 29:1056–1067. [doi:10.1038/s41594-022-00849-w](https://doi.org/10.1038/s41594-022-00849-w)
- Birchler JA, Veitia RA. 2007. The gene balance hypothesis: from classical genetics to modern genomics. *Plant Cell* 19:395–402. [doi:10.1105/tpc.106.049338](https://doi.org/10.1105/tpc.106.049338)
- Birchler JA, Veitia RA. 2012. Gene balance hypothesis: connecting issues of dosage sensitivity across biological disciplines. *PNAS* 109:14746–14753. [doi:10.1073/pnas.1207726109](https://doi.org/10.1073/pnas.1207726109)
- Chang AY, Liao BY. 2012. DNA methylation rebalances gene dosage after mammalian gene duplications. *Mol Biol Evol* 29:133–144. [doi:10.1093/molbev/msr174](https://doi.org/10.1093/molbev/msr174)
- Collins RL et al. 2022. A cross-disorder dosage sensitivity map of the human genome. *Cell* 185:3041–3055. [doi:10.1016/j.cell.2022.06.036](https://doi.org/10.1016/j.cell.2022.06.036)
- Drew K et al. 2021. hu.MAP 2.0: integration of over 15,000 proteomic experiments builds a global compendium of human multiprotein assemblies. *Mol Syst Biol* 17:e10016. [doi:10.15252/msb.202010016](https://doi.org/10.15252/msb.202010016)
- Erdős G, Pajkos M, Dosztányi Z. 2021. IUPred3. *Nucleic Acids Res* 49:W297–W303. [doi:10.1093/nar/gkab408](https://doi.org/10.1093/nar/gkab408)
- Fraser HB et al. 2004. Noise minimization in eukaryotic gene expression. *PLoS Biol* 2:e137. [doi:10.1371/journal.pbio.0020137](https://doi.org/10.1371/journal.pbio.0020137)
- Hakes L et al. 2007. All duplicates are not equal: the difference between small-scale and genome duplication. *Genome Biol* 8:R209. [doi:10.1186/gb-2007-8-10-r209](https://doi.org/10.1186/gb-2007-8-10-r209)
- Ishikawa K et al. 2017. Post-translational dosage compensation buffers genetic perturbations to stoichiometry of protein complexes. *PLoS Genet* 13:e1006554. [doi:10.1371/journal.pgen.1006554](https://doi.org/10.1371/journal.pgen.1006554)
- Joung J et al. 2023. A transcription factor atlas of directed differentiation. *Cell* 186:209–229. [doi:10.1016/j.cell.2022.11.026](https://doi.org/10.1016/j.cell.2022.11.026)
- Keller TE, Yi SV. 2014. DNA methylation and evolution of duplicate genes. *PNAS* 111:5932–5937. [doi:10.1073/pnas.1321420111](https://doi.org/10.1073/pnas.1321420111)
- Kondrashov FA, Koonin EV. 2004. A common framework for understanding the origin of genetic dominance and evolutionary fates of gene duplications. *Trends Genet* 20:287–290. [doi:10.1016/j.tig.2004.05.001](https://doi.org/10.1016/j.tig.2004.05.001)
- Lambert SA et al. 2018. The human transcription factors. *Cell* 172:650–665. [doi:10.1016/j.cell.2018.01.029](https://doi.org/10.1016/j.cell.2018.01.029)
- Lan X, Pritchard JK. 2016. Coregulation of tandem duplicate genes slows evolution of subfunctionalization in mammals. *Science* 352:1009–1013. [doi:10.1126/science.aad8411](https://doi.org/10.1126/science.aad8411)
- Luck K et al. 2020. A reference map of the human binary protein interactome. *Nature* 580:402–408. [doi:10.1038/s41586-020-2188-x](https://doi.org/10.1038/s41586-020-2188-x)
- Makanae K et al. 2013. Identification of dosage-sensitive genes in *Saccharomyces cerevisiae* using the genetic tug-of-war method. *Genome Res* 23:300–311. [doi:10.1101/gr.146662.112](https://doi.org/10.1101/gr.146662.112)
- Makino T, McLysaght A. 2010. Ohnologs in the human genome are dosage balanced and frequently associated with disease. *PNAS* 107:9270–9274. [doi:10.1073/pnas.0914697107](https://doi.org/10.1073/pnas.0914697107)
- Makino T, McLysaght A, Kawata M. 2013. Genome-wide deserts for copy number variation in vertebrates. *Nat Commun* 4:2283. [doi:10.1038/ncomms3283](https://doi.org/10.1038/ncomms3283)
- Meldal BHM et al. 2022. Complex Portal 2022: new curation frontiers. *Nucleic Acids Res* 50:D578–D586. [doi:10.1093/nar/gkab991](https://doi.org/10.1093/nar/gkab991)
- Mohammadi P et al. 2019. Genetic regulatory variation in populations informs transcriptome analysis in rare disease. *Science* 366:351–356. [doi:10.1126/science.aay0256](https://doi.org/10.1126/science.aay0256)
- Moriya H. 2015. Quantitative nature of overexpression experiments. *Mol Biol Cell* 26:3932–3939. [doi:10.1091/mbc.E15-07-0512](https://doi.org/10.1091/mbc.E15-07-0512)
- Papp B, Pál C, Hurst LD. 2003. Dosage sensitivity and the evolution of gene families in yeast. *Nature* 424:194–197. [doi:10.1038/nature01771](https://doi.org/10.1038/nature01771)
- Prelich G. 2012. Gene overexpression: uses, mechanisms, and interpretation. *Genetics* 190:841–854. [doi:10.1534/genetics.111.136911](https://doi.org/10.1534/genetics.111.136911)
- Qian W et al. 2010. Maintenance of duplicate genes and their functional redundancy by reduced expression. *Trends Genet* 26:425–430. [doi:10.1016/j.tig.2010.07.002](https://doi.org/10.1016/j.tig.2010.07.002)
- Rice AM, McLysaght A. 2017. Dosage sensitivity is a major determinant of human copy number variant pathogenicity. *Nat Commun* 8:14366. [doi:10.1038/ncomms14366](https://doi.org/10.1038/ncomms14366)
- Rice AM, McLysaght A. 2017. Dosage-sensitive genes in evolution and disease. *BMC Biol* 15:78. [doi:10.1186/s12915-017-0418-y](https://doi.org/10.1186/s12915-017-0418-y)
- Rice AM et al. 2025. Evolution of dosage-sensitive genes by tissue-restricted expression changes. *Genome Biol Evol* 17:evaf132. [doi:10.1093/gbe/evaf132](https://doi.org/10.1093/gbe/evaf132)
- Rodin SN, Riggs AD. 2003. Epigenetic silencing may aid evolution by gene duplication. *J Mol Evol* 56:718–729. [doi:10.1007/s00239-002-2446-6](https://doi.org/10.1007/s00239-002-2446-6)
- Sack LM et al. 2018. Profound tissue specificity in proliferation control underlies cancer drivers and aneuploidy patterns. *Cell* 173:499–514. [doi:10.1016/j.cell.2018.02.037](https://doi.org/10.1016/j.cell.2018.02.037)
- Schukken KM, Sheltzer JM. 2022. Extensive protein dosage compensation in aneuploid human cancers. *Genome Res* 32:1254–1270. [doi:10.1101/gr.276378.121](https://doi.org/10.1101/gr.276378.121)
- Singh PP et al. 2012. On the expansion of "dangerous" gene repertoires by whole-genome duplications in early vertebrates. *Cell Rep* 2:1387–1398. [doi:10.1016/j.celrep.2012.09.034](https://doi.org/10.1016/j.celrep.2012.09.034)
- Sopko R et al. 2006. Mapping pathways and phenotypes by systematic gene overexpression. *Mol Cell* 21:319–330. [doi:10.1016/j.molcel.2005.12.011](https://doi.org/10.1016/j.molcel.2005.12.011)
- Szklarczyk D et al. 2023. The STRING database in 2023. *Nucleic Acids Res* 51:D638–D646. [doi:10.1093/nar/gkac1000](https://doi.org/10.1093/nar/gkac1000)
- Taggart JC, Li GW. 2018. Production of protein-complex components is stoichiometric and lacks general feedback regulation in eukaryotes. *Cell Syst* 7:580–589. [doi:10.1016/j.cels.2018.11.003](https://doi.org/10.1016/j.cels.2018.11.003)
- Tsitsiridis G et al. 2023. CORUM: the comprehensive resource of mammalian protein complexes—2022. *Nucleic Acids Res* 51:D539–D545. [doi:10.1093/nar/gkac1015](https://doi.org/10.1093/nar/gkac1015)
- Tunyasuvunakool K et al. 2021. Highly accurate protein structure prediction for the human proteome. *Nature* 596:590–596. [doi:10.1038/s41586-021-03828-1](https://doi.org/10.1038/s41586-021-03828-1)
- Vavouri T et al. 2009. Intrinsic protein disorder and interaction promiscuity are widely associated with dosage sensitivity. *Cell* 138:198–208. [doi:10.1016/j.cell.2009.04.029](https://doi.org/10.1016/j.cell.2009.04.029)
- Veitia RA, Bottani S, Birchler JA. 2008. Cellular reactions to gene dosage imbalance: genomic, transcriptomic and proteomic effects. *Trends Genet* 24:390–397. [doi:10.1016/j.tig.2008.05.005](https://doi.org/10.1016/j.tig.2008.05.005)
