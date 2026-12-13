# Join all indicators onto genes.tsv -> intrinsic_indicators.tsv, plus manifest.tsv
source("scripts/common.R")

g <- load_genes()
out <- g[, .(hgnc_id, symbol, ensg, entrez, uniprot, mane_enst)]
for (f in c("disorder", "complexes", "interactions", "function", "ohnologs", "yeast", "sack")) {
  d <- fread(file.path("indicators", paste0(f, ".tsv")), na.strings = "NA")
  stopifnot(!anyDuplicated(d$hgnc_id))
  out <- merge(out, d, by = "hgnc_id", all.x = TRUE, sort = FALSE)
}
setorder(out, symbol)
fwrite(out, "intrinsic_indicators.tsv", sep = "\t", na = "NA", quote = FALSE)
message("intrinsic_indicators.tsv: ", nrow(out), " genes x ", ncol(out), " columns")

# Manifest: what each raw file is, its release, and when it was fetched
rel <- fread(text = "
file\tsource\trelease
hgnc_complete_set.txt\tHGNC complete set\tdaily build
MANE.GRCh38.summary.txt.gz\tNCBI MANE summary\tv1.5
MANE.GRCh38.ensembl_protein.faa.gz\tNCBI MANE Ensembl proteins\tv1.5
mobidb_human_reviewed.jsonl.gz\tMobiDB API, UP000005640 reviewed\tlive API
corum_human.txt\tCORUM human complexes\tcurrent
complexportal_9606.tsv\tComplex Portal ComplexTAB, curated\t2026-11-20
humap3_complexes.csv\thu.MAP 3.0 complexes\t2024-09-22
HuRI.tsv\tHuRI (Luck et al. 2020)\t2020
HuRI_paper_SuppTable1_space.txt\tHuRI paper Supp. Table 1 (CCSB-DFCI/HuRI_paper)\t2020
string_9606.protein.links.detailed.v12.0.txt.gz\tSTRING protein links, detailed\tv12.0
string_9606.protein.aliases.v12.0.txt.gz\tSTRING protein aliases\tv12.0
gene2pubmed.gz\tNCBI gene2pubmed\tdaily build
DatabaseExtract_v_1.01.csv\tHuman TFs (Lambert et al. 2018)\tv1.01
goa_human.gaf.gz\tGO annotations, human\tgenerated 2026-05-21
go-basic.obo\tGene Ontology\treleases/2026-07-26
hcop_human_s.cerevisiae_fifteen_column.txt.gz\tHCOP human-yeast\t2026-10-01
hcop_human_zebrafish_fifteen_column.txt.gz\tHCOP human-zebrafish\t2026-10-01
sgd_phenotype_data.tab\tSGD phenotype annotations\tdaily build
ohnologs_drerio.Pairs.Strict.3R.txt\tOHNOLOGS v2 zebrafish 3R pairs, strict\tv2
", sep = "\t")
dl <- fread(raw("downloads.tsv"), colClasses = "character")
man <- merge(rel, dl, by = "file", all = TRUE, sort = FALSE)
man <- rbind(man, data.table(
  file = c("../../ohnologs/hsapiens.Pairs.Strict.2R.txt", "(pending)", "(pending)", "(pending)"),
  source = c("OHNOLOGS v2 human 2R pairs, strict (existing copy)", "KZFP list (de Tribolet-Hardy et al. 2023, Table S1)",
             "gTOW copy-number limits (Makanae et al. 2013, supplement)", "ORF overexpression screens (Sack et al. 2018, supplement)"),
  release = c("v2", rep("NOT YET DOWNLOADED", 3))), fill = TRUE)
fwrite(man, "manifest.tsv", sep = "\t", na = "", quote = FALSE)
