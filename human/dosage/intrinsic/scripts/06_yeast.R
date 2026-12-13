# Yeast-ortholog overexpression toxicity and copy-number limit -> indicators/yeast.tsv
source("scripts/common.R")

g <- load_genes()
HCOP_MIN <- 3
SOPKO <- "PMID:16455487"
MAKANAE <- "PMID:23275495"
GROWTH <- c("vegetative growth: decreased", "vegetative growth: decreased rate", "inviable",
            "viability: decreased", "competitive fitness: decreased")

hc <- fread(raw("hcop_human_s.cerevisiae_fifteen_column.txt.gz"), colClasses = "character")
hc <- unique(hc[hgnc_id != "-" & s.cerevisiae_ensembl_gene != "-" &
                lengths(strsplit(support, ",")) >= HCOP_MIN,
                .(hgnc_id, orf = s.cerevisiae_ensembl_gene)])
hc[, n_y := .N, by = hgnc_id][, n_h := .N, by = orf][, n_h := max(n_h), by = hgnc_id]
hc[, type := fcase(n_y == 1 & n_h == 1, "one-to-one", n_y > 1 & n_h == 1, "one-to-many",
                   n_y == 1 & n_h > 1, "many-to-one", default = "many-to-many")]

# SGD overexpression rows with a growth or viability phenotype and no added chemical
sgd <- fread(raw("sgd_phenotype_data.tab"), header = FALSE, quote = "", sep = "\t", fill = TRUE,
             select = c(1, 5, 7, 10, 11), col.names = c("orf", "ref", "mutant", "phen", "chem"))
sgd <- sgd[mutant == "overexpression" & phen %in% GROWTH & chem == ""]
tox <- data.table(orf = unique(sgd$orf))[, `:=`(
  sopko = orf %in% sgd[grepl(SOPKO, ref), orf],
  gtow = orf %in% sgd[grepl(MAKANAE, ref), orf],
  sgd = TRUE)]

y <- merge(hc, tox, by = "orf", all.x = TRUE)
for (v in c("sopko", "gtow", "sgd")) set(y, which(is.na(y[[v]])), v, FALSE)
out <- y[, .(yeast_ortholog_type = type[1], yeast_orfs = paste(sort(orf), collapse = "|"),
             yeast_cnl = NA_real_,  # Makanae 2013 supplement not yet downloaded
             yeast_gtow_sensitive = any(gtow),
             yeast_oe_toxic_sopko = any(sopko), yeast_oe_toxic_sgd = any(sgd)), by = hgnc_id]
out <- merge(g[, .(hgnc_id)], out, by = "hgnc_id", all.x = TRUE)
write_ind(out, "yeast")
message("genes with yeast ortholog: ", sum(!is.na(out$yeast_ortholog_type)),
        "; Sopko toxic: ", sum(out$yeast_oe_toxic_sopko, na.rm = TRUE),
        "; SGD toxic: ", sum(out$yeast_oe_toxic_sgd, na.rm = TRUE),
        "; gTOW sensitive: ", sum(out$yeast_gtow_sensitive, na.rm = TRUE))
