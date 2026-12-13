# Functional class: TFs, KZFPs, GO classes, cluster exclusions -> indicators/function.tsv
source("scripts/common.R")

g <- load_genes()
sm <- symbol_map(g)

# Lambert et al. 2018 TFs: match on Ensembl, then symbol
lam <- fread(raw("DatabaseExtract_v_1.01.csv"))[`Is TF?` == "Yes", .(ensg = `Ensembl ID`, sym = `HGNC symbol`, tf_dbd = DBD)]
lam <- merge(lam, g[, .(ensg, h1 = hgnc_id)], by = "ensg", all.x = TRUE)
lam <- merge(lam, sm[, .(sym, h2 = hgnc_id)], by = "sym", all.x = TRUE)
lam[, hgnc_id := fifelse(is.na(h1), h2, h1)]
message("Lambert TFs unmatched: ", sum(is.na(lam$hgnc_id)))
lam <- unique(lam[!is.na(hgnc_id), .(hgnc_id, tf_dbd)], by = "hgnc_id")

# KZFPs: de Tribolet-Hardy et al. 2023 Table S1, protein-coding entries only
kz <- as.data.table(readxl::read_excel(raw("Tribolet-Hardy_Supplemental_Table_S1.xlsx"), sheet = "human KZFPs"))
kz <- unique(kz[classification == "protein_coding", .(sym = assigned_gene, kzfp_cluster = cluster)])
kz <- merge(kz, sm, by = "sym", all.x = TRUE)
message("KZFPs: ", nrow(kz), ", unmatched: ", paste(kz[is.na(hgnc_id), sym], collapse = " "))
kz <- unique(kz[!is.na(hgnc_id), .(hgnc_id, kzfp_cluster)], by = "hgnc_id")

# GO: descendants through is_a and part_of
obo <- readLines(raw("go-basic.obo"))
term_start <- cumsum(grepl("^\\[", obo))
stanza <- data.table(i = term_start, line = obo)[, .(type = line[1], id = sub("^id: ", "", line[grepl("^id: ", line)][1]),
  parents = list(c(sub("^is_a: (GO:\\d+).*", "\\1", line[grepl("^is_a: ", line)]),
                   sub("^relationship: part_of (GO:\\d+).*", "\\1", line[grepl("^relationship: part_of ", line)])))),
  by = i][type == "[Term]"]
edges <- stanza[, .(parent = unlist(parents)), by = .(child = id)]
descend <- function(root) {
  seen <- root; frontier <- root
  while (length(frontier)) {
    frontier <- setdiff(edges[parent %in% frontier, child], seen)
    seen <- c(seen, frontier)
  }
  seen
}
classes <- c(is_kinase = "GO:0004672", go_cell_cycle = "GO:0007049",
             go_signalling = "GO:0007165", go_development = "GO:0032502")

gaf <- fread(cmd = paste("gzcat", raw("goa_human.gaf.gz"), "| grep -v '^!'"), header = FALSE, quote = "",
             select = c(2, 3, 4, 5), col.names = c("acc", "sym", "qual", "go"))[!grepl("NOT", qual)]
ga <- merge(gaf, uniprot_map(g), by = "acc", all.x = TRUE)
ga <- rbind(ga[!is.na(hgnc_id)], merge(ga[is.na(hgnc_id), !"hgnc_id"], g[, .(sym = symbol, hgnc_id)], by = "sym"))

out <- g[, .(hgnc_id, gene_group)]
for (cl in names(classes)) {
  hits <- unique(ga[go %in% descend(classes[[cl]]), hgnc_id])
  out[, (cl) := hgnc_id %in% hits]
  message(cl, ": ", length(hits), " genes")
}
out <- merge(out, lam, by = "hgnc_id", all.x = TRUE)
out[, is_tf := hgnc_id %in% lam$hgnc_id]
out <- merge(out, kz, by = "hgnc_id", all.x = TRUE)
out[, is_kzfp := hgnc_id %in% kz$hgnc_id]
out[, is_olfr := grepl("Olfactory receptors", gene_group)]
out[, is_pcdh := grepl("(^|\\|)Clustered protocadherins", gene_group)]
write_ind(out[, .(hgnc_id, is_tf, tf_dbd, is_kzfp, kzfp_cluster, is_kinase, go_cell_cycle,
                  go_signalling, go_development, is_olfr, is_pcdh)], "function")
message("TFs: ", sum(out$is_tf), "; olfactory receptors: ", sum(out$is_olfr), "; clustered PCDHs: ", sum(out$is_pcdh))
