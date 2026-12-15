# Intrinsic dosage-sensitivity score: random forests from protein-level features to
# chromatin-independent outcomes, cross-fitted by paralog family. See README, "Intrinsic score".
source("scripts/common.R")
suppressPackageStartupMessages(library(ranger))
dir.create("score", showWarnings = FALSE)
set.seed(20261214)
K <- 5; REPEATS <- 3; TREES <- 500

d <- fread("intrinsic_indicators.tsv", na.strings = "NA")

# ---- paralog families: Ensembl paralogs + genes sharing a yeast or zebrafish ortholog ----
uf_groups <- function(a, b, nodes) {
  par <- seq_along(nodes)
  find <- function(i) { while (par[i] != i) { par[i] <<- par[par[i]]; i <- par[i] }; i }
  ia <- match(a, nodes); ib <- match(b, nodes)
  ok <- !is.na(ia) & !is.na(ib)
  for (k in which(ok)) { ra <- find(ia[k]); rb <- find(ib[k]); if (ra != rb) par[ra] <- rb }
  vapply(seq_along(nodes), find, 1L)
}
para <- fread(raw("ensembl_paralogs.tsv"), select = 1:2, col.names = c("a", "b"))[b != ""]
para[, `:=`(a = d$hgnc_id[match(a, d$ensg)], b = d$hgnc_id[match(b, d$ensg)])]
shared <- function(p) merge(p, p, by = "other", allow.cartesian = TRUE)[hgnc_id.x != hgnc_id.y, .(a = hgnc_id.x, b = hgnc_id.y)]
edges <- rbind(para[!is.na(a) & !is.na(b)],
               shared(hcop_pairs(raw("hcop_human_s.cerevisiae_fifteen_column.txt.gz"), "s.cerevisiae_ensembl_gene")),
               shared(hcop_pairs(raw("hcop_human_zebrafish_fifteen_column.txt.gz"), "zebrafish_ensembl_gene")))
root <- uf_groups(edges$a, edges$b, d$hgnc_id)
d[, family_id := sprintf("fam%05d", match(root, unique(root)))]
d[, family_size := .N, by = family_id]
message("families: ", uniqueN(d$family_id), "; largest ", max(d$family_size))

# ---- features ----
feat <- c("disorder_frac_consensus", "disorder_frac_th50", "disorder_frac_alphafold", "longest_idr_aa", "uniprot_len",
          "in_complex_curated", "n_complex_curated", "med_size_curated",
          "in_complex_humap", "n_complex_humap", "med_size_humap", "humap_best_conf",
          "huri_degree", "huri_homodimer",
          "is_tf", "is_kinase", "go_cell_cycle", "go_signalling", "go_development")
X <- d[, ..feat]
X[is.na(med_size_curated), med_size_curated := 0]
X[is.na(med_size_humap), med_size_humap := 0]
X[is.na(humap_best_conf), humap_best_conf := 7L]   # not in any hu.MAP complex
for (f in feat) set(X, j = f, value = as.numeric(X[[f]]))
scored <- !is.na(d$uniprot_len)   # 18 genes without a UniProt protein get no score

# ---- targets, oriented so that higher = more dosage-sensitive ----
targets <- list(
  yeast_cnl   = list(y = -log2(d$yeast_cnl), type = "reg"),
  yeast_toxic = list(y = d$yeast_oe_toxic_sopko, type = "class"),
  # signed -log10 p, not log2 FC: |log2 FC| grows with ORF length through noise alone. Ranked: heavy tail
  sack        = list(y = frank(pmax(abs(d$sack_slogp_hmec), abs(d$sack_slogp_hpne), na.rm = TRUE), na.last = "keep"),
                     type = "reg"),
  zf_retained = list(y = d$zf_3r_retained, type = "class"))

fit <- function(y, type, rows, imp = "none") {
  dat <- cbind(X[rows], .y = if (type == "class") factor(y[rows], levels = c(FALSE, TRUE)) else y[rows])
  ranger(.y ~ ., data = dat, num.trees = TREES, probability = type == "class", importance = imp,
         num.threads = parallel::detectCores())
}
pred <- function(m, rows) {
  p <- predict(m, X[rows])$predictions
  if (is.matrix(p)) p[, "TRUE"] else p
}

# Cross-fitting: every gene, in or out of a training set, is predicted by models that never saw its family
fams <- unique(d$family_id)
P <- sapply(names(targets), function(t) numeric(nrow(d)))
for (r in seq_len(REPEATS)) {
  fold <- sample(rep_len(seq_len(K), length(fams)))[match(d$family_id, fams)]
  for (t in names(targets)) {
    y <- targets[[t]]$y
    for (k in seq_len(K)) {
      m <- fit(y, targets[[t]]$type, which(fold != k & !is.na(y) & scored))
      P[fold == k, t] <- P[fold == k, t] + pred(m, which(fold == k)) / REPEATS
    }
  }
  message("repeat ", r, " done")
}
P[!scored, ] <- NA

# ---- metrics ----
auc <- function(s, lab) {
  ok <- !is.na(s) & !is.na(lab); s <- s[ok]; lab <- as.logical(lab[ok])
  n1 <- sum(lab); n0 <- sum(!lab)
  (sum(rank(s)[lab]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
rho <- function(a, b) cor(a, b, method = "spearman", use = "complete.obs")
metric <- function(s, y) if (is.logical(y)) auc(s, y) else rho(s, y)
# 95% interval from resampling whole families
boot_ci <- function(s, y, B = 200) {
  ok <- which(!is.na(s) & !is.na(y)); byfam <- split(ok, d$family_id[ok])
  v <- replicate(B, { i <- unlist(byfam[sample(length(byfam), replace = TRUE)], use.names = FALSE); metric(s[i], y[i]) })
  quantile(v, c(0.025, 0.975), na.rm = TRUE)
}

perf <- rbindlist(lapply(names(targets), function(t) {
  y <- targets[[t]]$y; ci <- boot_ci(P[, t], y)
  data.table(target = t, metric = if (is.logical(y)) "AUC" else "Spearman",
             n_genes = sum(!is.na(y) & scored), n_positive = if (is.logical(y)) sum(y & scored, na.rm = TRUE) else NA_integer_,
             value = metric(P[, t], y), ci_low = ci[[1]], ci_high = ci[[2]])
}))
# A target enters the combined score only if its model predicts it out of family
perf[, included := ifelse(metric == "AUC", value >= 0.55, value >= 0.10)]
fwrite(perf, "score/performance.tsv", sep = "\t", quote = FALSE)
print(perf)

pct <- function(x) { r <- frank(x, na.last = "keep", ties.method = "average"); (r - 0.5) / sum(!is.na(x)) }
use <- perf[included == TRUE, target]
if (!length(use)) stop("no target was predictable")
score_model <- rowMeans(sapply(use, function(t) pct(P[, t])))
comp <- cbind(pct(X$disorder_frac_consensus), pct(X$n_complex_curated), pct(X$huri_degree))
score_composite <- ifelse(scored, rowMeans(comp, na.rm = TRUE), NA)

# Each model's predictions against every target's observed values (diagonal = performance above)
cross <- CJ(prediction = c(names(targets), "score_model", "score_composite"), observed = names(targets), sorted = FALSE)
S <- cbind(P, score_model = score_model, score_composite = score_composite)
cross[, value := mapply(function(p, o) metric(S[, p], targets[[o]]$y), prediction, observed)]
fwrite(dcast(cross, prediction ~ observed, value.var = "value"), "score/cross_target.tsv", sep = "\t", quote = FALSE)

agree <- as.data.table(cor(S, method = "spearman", use = "pairwise.complete.obs"), keep.rownames = "score")
fwrite(agree, "score/agreement.tsv", sep = "\t", quote = FALSE)

# ---- validation on outcomes the models were not trained on ----
col <- fread("../collins_et_al/Collins_rCNV_2022.dosage_sensitivity_scores.tsv")
setnames(col, 1, "sym")
col <- merge(col, symbol_map(load_genes()), by = "sym")[, .SD[1], by = hgnc_id]
ptriplo <- col$pTriplo[match(d$hgnc_id, col$hgnc_id)]
phaplo <- col$pHaplo[match(d$hgnc_id, col$hgnc_id)]
sgd_only <- ifelse(d$yeast_oe_toxic_sopko %in% FALSE, d$yeast_oe_toxic_sgd, NA)   # toxic in the literature, not in Sopko's screen
val <- list(
  list("is_ohnolog_2R", "human 2R ohnolog (strict)", "AUC", d$is_ohnolog_2R),
  list("yeast_oe_toxic_sgd_not_sopko", "toxic in SGD literature, among Sopko non-toxic", "AUC", sgd_only),
  list("pTriplo", "Collins et al. 2022 pTriplo (realized)", "Spearman", ptriplo),
  list("pHaplo", "Collins et al. 2022 pHaplo (realized)", "Spearman", phaplo))
valid <- rbindlist(lapply(val, function(v) data.table(
  outcome = v[[1]], description = v[[2]], metric = v[[3]], n_genes = sum(!is.na(v[[4]]) & scored),
  t(sapply(colnames(S), function(s) metric(S[, s], v[[4]]))))))
fwrite(valid, "score/validation.tsv", sep = "\t", quote = FALSE)
print(valid)

# ---- permutation importance from one model per target on all its training genes ----
imp <- rbindlist(lapply(names(targets), function(t) {
  y <- targets[[t]]$y; rows <- which(!is.na(y) & scored)
  m <- fit(y, targets[[t]]$type, rows, imp = "permutation")
  data.table(target = t, feature = names(m$variable.importance), importance = m$variable.importance,
             rho_with_prediction = sapply(names(m$variable.importance), function(f) rho(X[[f]], P[, t])))
}))
imp[, importance_rel := importance / max(importance), by = target]
setorder(imp, target, -importance)
fwrite(imp, "score/importance.tsv", sep = "\t", quote = FALSE)

# ---- extrapolation: genes with a feature outside the range a model was trained on ----
no_orth <- is.na(d$yeast_ortholog_type) & (is.na(d$zf_n_orthologs) | d$zf_n_orthologs == 0)
extra <- rbindlist(lapply(names(targets), function(t) {
  tr <- which(!is.na(targets[[t]]$y) & scored)
  out <- Reduce(`|`, lapply(feat, function(f) {
    r <- range(X[[f]][tr], na.rm = TRUE); !is.na(X[[f]]) & (X[[f]] < r[1] | X[[f]] > r[2]) }))
  data.table(target = t, n_train = length(tr),
             frac_outside_all = mean(out[scored]),
             frac_outside_no_yeast_zf_ortholog = mean(out[scored & no_orth]),
             frac_in_training_no_yeast_zf_ortholog = mean(!is.na(targets[[t]]$y)[scored & no_orth]))
}))
fwrite(extra, "score/extrapolation.tsv", sep = "\t", quote = FALSE)
message("genes with neither a yeast nor a zebrafish ortholog: ", sum(no_orth & scored))

# ---- output ----
out <- data.table(d[, .(hgnc_id, symbol, ensg, entrez, family_id, family_size)],
                  pred_yeast_cnl = P[, "yeast_cnl"], pred_yeast_toxic = P[, "yeast_toxic"],
                  pred_sack = P[, "sack"], pred_zf_retained = P[, "zf_retained"],
                  score_model = score_model, score_composite = score_composite)
num <- names(out)[sapply(out, is.double)]
out[, (num) := lapply(.SD, signif, 4), .SDcols = num]
setorder(out, -score_model, na.last = TRUE)
fwrite(out, "intrinsic_score.tsv", sep = "\t", na = "NA", quote = FALSE)
message("intrinsic_score.tsv: ", nrow(out), " genes; combined from ", paste(use, collapse = ", "))
