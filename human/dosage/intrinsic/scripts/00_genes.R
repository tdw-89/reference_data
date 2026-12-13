# Step 0: protein-coding gene table and ID crosswalk -> genes.tsv
source("scripts/common.R")

h <- fread(raw("hgnc_complete_set.txt"), quote = "", na.strings = "", colClasses = "character")
# Protein-coding genes, plus complex-locus constituents with a protein (clustered PCDHs, UGT1As);
# drop the cluster placeholders (PCDHA@ etc.), which have no gene IDs
h <- h[status == "Approved" & (locus_group == "protein-coding gene" |
       (locus_type == "complex locus constituent" & (!is.na(uniprot_ids) | !is.na(mane_select))))]
h <- h[!grepl("@$", symbol)]
unq <- function(x) gsub('"', "", x)

mane <- fread(raw("MANE.GRCh38.summary.txt.gz"), colClasses = "character")
setnames(mane, 1, "NCBI_GeneID")
mane <- mane[MANE_status == "MANE Select", .(hgnc_id = HGNC_ID, mane_enst = Ensembl_nuc, mane_ensp = Ensembl_prot)]

# MANE protein lengths
fa <- readLines(raw("MANE.GRCh38.ensembl_protein.faa.gz"))
hdr <- grepl("^>", fa)
plen <- data.table(mane_ensp = sub("^>(\\S+).*", "\\1", fa[hdr]),
                   mane_prot_len = tapply(nchar(fa[!hdr]), cumsum(hdr)[!hdr], sum))

# Swiss-Prot canonical accessions (MobiDB reviewed proteome), used to pick one UniProt per gene
mob <- readLines(raw("mobidb_human_reviewed.jsonl.gz"))
sp <- sub('^\\{"acc":"([^"]+)".*', "\\1", mob)
sp <- sp[!grepl("-", sp)]

g <- h[, .(hgnc_id, symbol, ensg = ensembl_gene_id, entrez = entrez_id,
           uniprot_all = unq(uniprot_ids), prev_symbol = unq(prev_symbol),
           alias_symbol = unq(alias_symbol), gene_group = unq(gene_group))]
g[, uniprot := vapply(split_ids(uniprot_all), function(a) {
  a <- a[a != ""]
  if (!length(a)) NA_character_ else c(a[a %in% sp], a)[1]
}, "")]
g <- merge(g, mane, by = "hgnc_id", all.x = TRUE)
g <- merge(g, plen, by = "mane_ensp", all.x = TRUE)
setcolorder(g, c("hgnc_id", "symbol", "ensg", "entrez", "uniprot", "mane_enst", "mane_ensp",
                 "mane_prot_len", "uniprot_all", "prev_symbol", "alias_symbol", "gene_group"))
setorder(g, symbol)
fwrite(g, "genes.tsv", sep = "\t", na = "NA", quote = FALSE)
message("genes.tsv: ", nrow(g), " genes; ", sum(!is.na(g$mane_enst)), " with MANE Select; ",
        sum(!is.na(g$uniprot)), " with UniProt")
