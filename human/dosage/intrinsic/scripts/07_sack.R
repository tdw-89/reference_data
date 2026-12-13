# Human ORF overexpression screens (Sack et al. 2018) -> indicators/sack.tsv
source("scripts/common.R")

g <- load_genes()
write_ind(g[, .(hgnc_id, sack_l2fc_hmec = NA_real_, sack_l2fc_hpne = NA_real_, sack_l2fc_imr90 = NA_real_)], "sack")
message("Sack et al. 2018 supplement not downloaded; columns left NA")
