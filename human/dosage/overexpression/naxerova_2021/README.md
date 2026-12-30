# Naxerova et al. 2021 — embryonic stem cells

[Paper and supplements](https://doi.org/10.1101/gad.349048.121)

The HUES64 screen measures how expression of human open reading frames (ORFs) affects the representation of cells over 13 population doublings. The experiment used Sack's Library 2. It adds a different developmental context while sharing constructs and potentially some technical biases with Sack.

## Reading Table S1

`supp_gad.349048.121_Supplemental_Table_S1_.xlsx` contains the authors' column definitions and parallel screens for proliferation and differentiation into ectoderm, mesoderm and endoderm. CRISPR sheets concern loss of function. The ORF sheets concern gain of function. edgeR and MAGeCK analyze the same underlying screens.

`proliferation.tsv` preserves all 11,708 rows from **ORF Proliferation edgeR**, with source and resolved symbols, HGNC ID and match method. The PD13vsPD0 columns report the number of barcode reagents, direction, two-sided P value, adjusted P value and average centered log2 fold change. Negative fold changes indicate relative depletion. Direction comes from the authors' statistical comparison and can disagree with the centered mean, especially near the null. We rank by the numeric fold change.

We left 214 rows unresolved and used the median where more than one row mapped to a gene, yielding 11,454 genes. Differentiation phenotypes and alternative analyses do not enter the growth score. Changes in stem cell state can affect proliferation, so an effect may depend on the developmental context.
