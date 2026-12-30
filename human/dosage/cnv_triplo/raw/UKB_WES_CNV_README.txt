This directory contains data from our manuscript analyzing associations between 57 quantitative traits and copy number variants in UK Biobank:

"Hidden protein-altering variants influence diverse human phenotypes"

Margaux LA Hujoel, Robert E. Handsaker, Maxwell A Sherman, Nolan Kamitaki, Alison R Barton, Ronen E Mukamel, Chikashi Terao, Steven A. McCarroll, Po-Ru Loh

- sumstats/ contains BOLT-LMM association analysis results from our primary analyses of up to N~455K individuals who self-reported White ethnicity.

1st output column ("SNP"): CNV variant;  coded as 100bp-level, gene-level, gene-burden-level, or common-SV-level; 

100bp-level tests are displayed as chr#.bin#.LOC.{DUP, DEL}; 

gene-level tests are displayed as chr#.geneNAME.{DUP, pLoF_DEL, pLoF_DEL_IED, pLoF_highConf}; 

gene-burden-level tests are displayed as geneName.{M1/M2}.{singleton/0.001/0.01} (M1 denotes pLoF SNV/indel and M2 denotes pLoF SNV/indel + pLoF_highConf; and singleton, 0.001, 0.01 = singleton-only, MAF<0.1%, MAF<1%);

common-SV-level tests are displayed as chr#_START_END.{Q0,Q1} (Q0 denotes reads with any mapping quality were considered and Q1 only reads with positive mapping quality; each common-SV-level test also contains a corresponding statistics chr#_START_END.{Q0,Q1}.nbrMean which is computed using  only information derived from haplotype neighbors).



