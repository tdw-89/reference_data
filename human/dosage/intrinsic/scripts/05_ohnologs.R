# Human 2R ohnologs and zebrafish 3R retention (OHNOLOGS v2, strict) -> indicators/ohnologs.tsv
source("scripts/common.R")

g <- load_genes()
sm <- symbol_map(g)
HCOP_MIN <- 3

# Human 2R: OHNOLOGS uses older Ensembl IDs, so fall back to symbol
h2r <- fread("../../ohnologs/hsapiens.Pairs.Strict.2R.txt")
ids <- unique(rbind(h2r[, .(ensg = Ohno1, sym = Symbol1)], h2r[, .(ensg = Ohno2, sym = Symbol2)]))
ids <- merge(ids, g[, .(ensg, h1 = hgnc_id)], by = "ensg", all.x = TRUE)
ids <- merge(ids, sm[, .(sym, h2 = hgnc_id)], by = "sym", all.x = TRUE)
ids[, hgnc_id := fifelse(is.na(h1), h2, h1)]
message("human 2R ohnologs: ", nrow(ids), " genes, ", sum(is.na(ids$hgnc_id)), " unmatched")

# Human-zebrafish orthologs supported by >= 3 HCOP resources
zf_all <- fread(raw("hcop_human_zebrafish_fifteen_column.txt.gz"), colClasses = "character")
zf <- hcop_pairs(raw("hcop_human_zebrafish_fifteen_column.txt.gz"), "zebrafish_ensembl_gene", HCOP_MIN)
setnames(zf, "other", "zf")
zf <- merge(zf, unique(zf_all[zebrafish_ensembl_gene != "-", .(zf = zebrafish_ensembl_gene, zf_sym = zebrafish_symbol)]),
            by = "zf", all.x = TRUE)

# Zebrafish 3R pairs: match on ENSDARG, else on ZFIN symbol through HCOP
z3 <- fread(raw("ohnologs_drerio.Pairs.Strict.3R.txt"))
zsym <- unique(zf[, .(zf_sym, zf)])[, if (.N == 1) .SD, by = zf_sym]
fix <- function(id, s) fifelse(id %in% zf$zf, id, zsym$zf[match(s, zsym$zf_sym)])
z3 <- z3[, .(a = fix(Ohno1, Symbol1), b = fix(Ohno2, Symbol2))][!is.na(a) & !is.na(b)]
pair_key <- function(a, b) paste(pmin(a, b), pmax(a, b))
pairs3r <- pair_key(z3$a, z3$b)
message("zebrafish 3R pairs usable: ", nrow(z3))

ret <- zf[, {
  o <- unique(zf)
  hit <- if (length(o) >= 2) any(combn(o, 2, function(p) pair_key(p[1], p[2])) %in% pairs3r) else FALSE
  .(zf_n_orthologs = length(o), zf_3r_retained = if (hit) TRUE else if (length(o) == 1) FALSE else NA)
}, by = hgnc_id]

out <- g[, .(hgnc_id, is_ohnolog_2R = hgnc_id %in% ids$hgnc_id)]
out <- merge(out, ret, by = "hgnc_id", all.x = TRUE)
out[is.na(zf_n_orthologs), zf_n_orthologs := 0L]
write_ind(out, "ohnologs")
message("2R ohnologs: ", sum(out$is_ohnolog_2R), "; zf retained: ", sum(out$zf_3r_retained, na.rm = TRUE),
        "; zf single: ", sum(!out$zf_3r_retained, na.rm = TRUE),
        "; zf multi, not a 3R pair (NA): ", sum(is.na(out$zf_3r_retained) & out$zf_n_orthologs > 1))
