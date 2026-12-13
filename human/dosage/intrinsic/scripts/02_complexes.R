# Complex membership (CORUM + Complex Portal curated; hu.MAP 3.0 predicted) -> indicators/complexes.tsv
source("scripts/common.R")

g <- load_genes()
um <- uniprot_map(g)
acc_re <- "[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}"

# CORUM: keep human subunits; size counts all subunits
corum <- fread(raw("corum_human.txt"), colClasses = "character")
corum <- corum[, .(acc = base_acc(strsplit(subunits_uniprot_id, ";")[[1]]),
                   org = strsplit(subunits_organism, ";")[[1]]),
               by = .(complex = paste0("CORUM:", complex_id))]
corum[, size := uniqueN(acc), by = complex]
corum <- corum[grepl("Homo sapiens", org), .(complex, acc, size)]

# Complex Portal: expanded participants; a bracketed molecule set fills one position
cp <- fread(raw("complexportal_9606.tsv"), quote = "", colClasses = "character")
setnames(cp, 1, "complex")
cp <- cp[, .(part = strsplit(`Expanded participant list`, "|", fixed = TRUE)[[1]]), by = complex]
cp[, accs := regmatches(part, gregexpr(acc_re, part))]
cp <- cp[lengths(accs) > 0]
cp[, size := .N, by = complex]
cp <- cp[, .(acc = unlist(accs)), by = .(complex, size)]

# hu.MAP 3.0: confidence 1 (highest) to 6
hm <- fread(raw("humap3_complexes.csv"), colClasses = "character")
hm <- hm[, .(acc = strsplit(Uniprot_ACCs, " ")[[1]]), by = .(complex = HuMAP3_ID, conf = as.integer(ComplexConfidence))]
hm[, size := uniqueN(acc), by = complex]

per_gene <- function(d) {
  d <- unique(merge(unique(d), um, by = "acc")[, !"acc"])
  d[, .(n = uniqueN(complex), med = as.numeric(median(size)),
        best = if ("conf" %in% names(d)) min(conf) else NA_integer_), by = hgnc_id]
}
cur <- per_gene(unique(rbind(corum, cp[, .(complex, acc, size)])))
pre <- per_gene(hm)

out <- g[, .(hgnc_id)]
out <- merge(out, cur[, .(hgnc_id, n_complex_curated = n, med_size_curated = med)], all.x = TRUE)
out <- merge(out, pre[, .(hgnc_id, n_complex_humap = n, med_size_humap = med, humap_best_conf = best)], all.x = TRUE)
out[is.na(n_complex_curated), n_complex_curated := 0L]
out[is.na(n_complex_humap), n_complex_humap := 0L]
out[, `:=`(in_complex_curated = n_complex_curated > 0, in_complex_humap = n_complex_humap > 0)]
setcolorder(out, c("hgnc_id", "in_complex_curated", "n_complex_curated", "med_size_curated",
                   "in_complex_humap", "n_complex_humap", "med_size_humap", "humap_best_conf"))
write_ind(out, "complexes")
message("curated members: ", sum(out$in_complex_curated), "; hu.MAP members: ", sum(out$in_complex_humap))
