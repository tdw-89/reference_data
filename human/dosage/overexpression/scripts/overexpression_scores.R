# Run from human/dosage/overexpression after scripts/build.R.
# Use the existing study percentiles. Keep coverage explicit for single studies.
suppressPackageStartupMessages(library(data.table))
x <- fread("derived/sensitivity.tsv", na.strings = "NA")
fields <- c("pct_sack", "pct_argos", "pct_hesc")
x <- x[n_studies > 0, .(hgnc_id, symbol, n_studies, panel, pct_sack, pct_argos,
                         pct_hesc, mean_pct, n_sack, n_argos, n_hesc)]
p <- as.matrix(x[, ..fields])
stopifnot(!anyDuplicated(x$hgnc_id), all(x$n_studies == rowSums(!is.na(p))),
          all(is.finite(p[!is.na(p)])), all(p >= 0 & p <= 1, na.rm = TRUE))

# Reuse mean_pct when available to preserve its stored precision.
x[, magnitude := rowMeans(p, na.rm = TRUE)]
stopifnot(x[n_studies >= 2, all(abs(magnitude - mean_pct) < 1e-12)])
x[n_studies >= 2, magnitude := mean_pct]
x[, mean_pct := NULL]
x[, agreement := NA_real_]
x[n_studies >= 2, agreement := 1 - (pmax(pct_sack, pct_argos, pct_hesc, na.rm = TRUE) -
                                    pmin(pct_sack, pct_argos, pct_hesc, na.rm = TRUE))]
x[, rank_in_panel := frank(-magnitude, ties.method = "average"), by = panel]
setcolorder(x, c("hgnc_id","symbol","magnitude","agreement","n_studies","panel","rank_in_panel"))
setorder(x, -n_studies, panel, -magnitude, symbol)
stopifnot(all(is.na(x$agreement) == (x$n_studies == 1)),
          all(x$agreement >= 0 & x$agreement <= 1, na.rm = TRUE))

# Compare rankings on the same genes, using just the two non-held-out percentiles.
# Select the highest-scoring fraction of complete cases. The held-out threshold
# is the 90th percentile of that study's entire measured set.
common <- x[n_studies == 3][order(hgnc_id)]
checks <- rbindlist(lapply(fields, function(held) {
    other <- setdiff(fields, held)
    a <- common[[other[1]]]
    b <- common[[other[2]]]
    y <- common[[held]]
    m <- (a + b) / 2
    agree <- 1 - abs(a - b)
    candidates <- list(mean_pct = m, minimum_pct = pmin(a,b),
                       mean_times_agreement = m * agree,
                       shrink_to_middle = 0.5 + (m - 0.5) * agree)
    rbindlist(lapply(names(candidates), function(method) {
        z <- candidates[[method]]
        ordering <- order(-z, common$hgnc_id)
        rho <- cor(z, y, method = "spearman")
        rbindlist(lapply(c(0.01, 0.05, 0.10), function(fraction) {
            k <- floor(length(z) * fraction)
            hit <- y[ordering[seq_len(k)]] >= 0.9
            data.table(held_out = sub("^pct_", "", held), method, genes = length(z),
                       spearman = rho, fraction, selected = k,
                       held_out_top_decile = sum(hit), precision = mean(hit),
                       baseline = mean(y >= 0.9))
        }))
    }))
}))
fwrite(x, "derived/overexpression_scores.tsv", sep = "\t", na = "NA")
fwrite(checks, "derived/overexpression_validation.tsv", sep = "\t", na = "NA")
print(x[, .(genes = .N, median_agreement = median(agreement)), by = n_studies])
print(checks[, .(mean_precision = mean(precision)), by = .(fraction, method)])
