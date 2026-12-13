# Disordered fraction and longest IDR from MobiDB -> indicators/disorder.tsv
source("scripts/common.R")
library(jsonlite)

g <- load_genes()
lines <- readLines(raw("mobidb_human_reviewed.jsonl.gz"))
lines <- lines[!grepl('^\\{"acc":"[^"]*-', lines)]  # canonical isoforms only

reg_stats <- function(tr, len) {
  # NA if the track is missing; a track with no regions means no disorder
  if (is.null(tr)) return(c(NA, NA))
  r <- tr$regions
  if (is.null(r) || !length(r)) return(c(0, 0))
  w <- r[, 2] - r[, 1] + 1
  covered <- unique(unlist(mapply(seq, r[, 1], r[, 2], SIMPLIFY = FALSE)))  # regions can overlap
  c(length(covered) / len, max(w))
}

rows <- lapply(lines, function(l) {
  d <- fromJSON(l, simplifyVector = TRUE)
  lite <- d[["prediction-disorder-mobidb_lite"]]
  lite <- if (is.null(lite)) list(regions = NULL) else lite
  af <- d[["prediction-disorder-alphafold"]]
  if (!is.null(af) && length(af$scores) != d$length) af <- NULL  # model of an older sequence
  c(acc = d$acc, length = d$length,
    lite = reg_stats(lite, d$length),
    th50 = reg_stats(d[["prediction-disorder-th_50"]], d$length),
    af = reg_stats(af, d$length))
})
m <- as.data.table(do.call(rbind, rows))
num <- setdiff(names(m), "acc")
m[, (num) := lapply(.SD, as.numeric), .SDcols = num]

out <- merge(g[, .(hgnc_id, uniprot, mane_prot_len)],
             m[, .(uniprot = acc, uniprot_len = length,
                   disorder_frac_consensus = round(lite1, 4),
                   longest_idr_aa = lite2,
                   disorder_frac_th50 = round(th501, 4),
                   disorder_frac_alphafold = round(af1, 4))],
             by = "uniprot", all.x = TRUE)
out[, uniprot_mane_len_mismatch := uniprot_len != mane_prot_len]
write_ind(out[, .(hgnc_id, disorder_frac_consensus, disorder_frac_th50, disorder_frac_alphafold,
                  longest_idr_aa, uniprot_len, uniprot_mane_len_mismatch)], "disorder")
