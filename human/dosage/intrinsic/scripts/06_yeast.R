# Yeast-ortholog overexpression toxicity and copy-number limit -> indicators/yeast.tsv
source("scripts/common.R")

g <- load_genes()
HCOP_MIN <- 3
SOPKO <- "PMID:16455487"
MAKANAE <- "PMID:23275495"  # only to cross-check Table S5
GROWTH <- c("vegetative growth: decreased", "vegetative growth: decreased rate", "inviable",
            "viability: decreased", "competitive fitness: decreased")

hc <- hcop_pairs(raw("hcop_human_s.cerevisiae_fifteen_column.txt.gz"), "s.cerevisiae_ensembl_gene", HCOP_MIN)
setnames(hc, "other", "orf")
hc[, n_y := .N, by = hgnc_id][, n_h := .N, by = orf][, n_h := max(n_h), by = hgnc_id]
hc[, type := fcase(n_y == 1 & n_h == 1, "one-to-one", n_y > 1 & n_h == 1, "one-to-many",
                   n_y == 1 & n_h > 1, "many-to-one", default = "many-to-many")]

# SGD overexpression rows with a growth or viability phenotype and no added chemical
sgd <- fread(raw("sgd_phenotype_data.tab"), header = FALSE, quote = "", sep = "\t", fill = TRUE,
             select = c(1, 5, 7, 10, 11), col.names = c("orf", "ref", "mutant", "phen", "chem"))
sgd <- sgd[mutant == "overexpression" & phen %in% GROWTH & chem == ""]
tox <- data.table(orf = unique(sgd$orf))[, `:=`(sopko = orf %in% sgd[grepl(SOPKO, ref), orf], sgd = TRUE)]

# Makanae et al. 2013: copy-number limit (LU average, Table S1) and dosage-sensitive genes (Table S5)
mk_file <- raw("Makanae_Supp_Tables.xls")
cnl <- as.data.table(readxl::read_excel(mk_file, sheet = "Table S1_gTOW600data", .name_repair = "unique_quiet"))
cnl <- cnl[, .(orf = `Locus Name`, cnl = suppressWarnings(as.numeric(`LU average`)))][!is.na(cnl)]
dsg <- readxl::read_excel(mk_file, sheet = "Table S5_yeastDSGs", skip = 1)[[1]]
dsg <- grep("^Y[A-P][LR][0-9]{3}[WC]", dsg, value = TRUE)
message("gTOW genes with a copy number: ", nrow(cnl), "; dosage-sensitive (S5): ", length(dsg),
        "; S5 genes also in SGD's Makanae rows: ", sum(dsg %in% sgd[grepl(MAKANAE, ref), orf]))

y <- merge(hc, tox, by = "orf", all.x = TRUE)
for (v in c("sopko", "sgd")) set(y, which(is.na(y[[v]])), v, FALSE)
y <- merge(y, cnl, by = "orf", all.x = TRUE)
out <- y[, .(yeast_ortholog_type = type[1], yeast_orfs = paste(sort(orf), collapse = "|"),
             yeast_cnl = if (all(is.na(cnl))) NA_real_ else round(min(cnl, na.rm = TRUE), 2),
             yeast_gtow_sensitive = if (all(is.na(cnl))) NA else any(orf %in% dsg),
             yeast_oe_toxic_sopko = any(sopko), yeast_oe_toxic_sgd = any(sgd)), by = hgnc_id]
out <- merge(g[, .(hgnc_id)], out, by = "hgnc_id", all.x = TRUE)
write_ind(out, "yeast")
message("genes with yeast ortholog: ", sum(!is.na(out$yeast_ortholog_type)),
        "; Sopko toxic: ", sum(out$yeast_oe_toxic_sopko, na.rm = TRUE),
        "; SGD toxic: ", sum(out$yeast_oe_toxic_sgd, na.rm = TRUE),
        "; with a gTOW copy number: ", sum(!is.na(out$yeast_cnl)),
        "; gTOW sensitive: ", sum(out$yeast_gtow_sensitive, na.rm = TRUE))
