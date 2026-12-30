# Gilbert et al. 2014 — endogenous activation in K562

[Paper](https://doi.org/10.1016/j.cell.2014.09.029) · [BioGRID ORCS screen 6](https://orcs.thebiogrid.org/Screen/6)

`25307932_Table_S3.xlsx` is the gene phenotype table downloaded from BioGRID ORCS. The two header rows distinguish repression (CRISPRi) from activation (CRISPRa), and growth from toxin response. Only column D, the CRISPRa growth phenotype, is used here. The reported gamma summarizes the top three guides per gene. More negative gamma indicates a larger growth disadvantage. Its units differ from the ORF fold changes.

`activation.tsv` preserves the source gene, mapping and gamma for 15,977 input rows. The analysis uses 15,779 mapped genes with finite measurements, taking the median if a gene occurs more than once.

The activation screen operates at the native locus. Local chromatin and the ability to activate a promoter can affect the result. We retain K562 for comparison under `pct_gilbert`, separate from all ORF scores, ranks and hit calls. A weak K562 response can arise from weak activation.
