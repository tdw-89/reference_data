library(data.table)

sources <- fread("manifest.tsv", na.strings = "NA")[track != "WGBS"]
sources[, path := file.path("raw", file)]
stopifnot(all(file.exists(sources$path)),
          all(tools::md5sum(sources$path) == sources$md5))

genes <- fread(cmd = paste(
  "tar -xOzf ../collins_et_al/Collins_rCNV_2022.gene_features_matrix.tar.gz",
  "Collins_rCNV_2022.gene_features_matrix/Collins_rCNV_2022.raw_gene_features.bed.gz",
  "| gzip -dc"
), select = 1:4)
setnames(genes, 1, "chr")
tx <- fread(cmd = paste(
  "zstd -dc ../../GRCh37.tar.zst | tar -xOf - GRCh37/gencode.v19.annotation.gtf.gz",
  "| gzip -dc | awk -F '\\t' '$3==\"transcript\" && $1 ~ /^chr[0-9]+$/ {",
  "split($9,a,/gene_name \"/); split(a[2],b,/\"/); print substr($1,4),$4-1,$5,$7,b[1]}'"
), header = FALSE, col.names = c("chr", "start", "end", "strand", "gene"))
genes <- merge(genes, unique(tx), by = c("chr", "start", "end", "gene"),
               all.x = TRUE, sort = FALSE)
stopifnot(nrow(genes) == 18641L, !anyDuplicated(genes$gene), !anyNA(genes),
          all(genes$strand %in% c("+", "-")), all(genes$end > genes$start))
genes[, `:=`(prom_start = fifelse(strand == "+", start - 500L, end - 200L),
             prom_end = fifelse(strand == "+", start + 200L, end + 500L))]
stopifnot(all(genes$prom_start >= 0L), all(genes$prom_end - genes$prom_start == 700L))

# foverlaps uses closed intervals. Keep the distributed coordinates BED0 half-open.
bodies <- genes[, .(chrom = paste0("chr", chr), lo = start, hi = end - 1L, gene)]
promoters <- genes[, .(chrom = paste0("chr", chr), lo = prom_start, hi = prom_end - 1L, gene)]
setkey(bodies, chrom, lo, hi)
setkey(promoters, chrom, lo, hi)
result <- copy(genes)
setcolorder(result, "gene")

for (i in which(sources$track %in% c("ChromHMM", "H3K9me3", "H3K27me3"))) {
  src <- sources[i]
  hmm <- src$track == "ChromHMM"
  regions <- fread(cmd = paste("gzip -dc", shQuote(src$path)), header = FALSE,
                   select = if (hmm) 1:4 else 1:3)
  setnames(regions, 1:3, c("chrom", "first", "last"))
  regions[, last := last - 1L]
  setorder(regions, chrom, first)
  stopifnot(all(bodies$chrom %in% regions$chrom), all(regions$last >= regions$first),
            !regions[, any(first <= shift(last), na.rm = TRUE), by = chrom][, any(V1)])
  if (hmm) {
    regions[, label := paste0("chromhmm_", V4)]
    stopifnot(uniqueN(regions$label) == 18L)
  } else {
    regions[, label := paste0(src$track, "_domain")]
  }
  hits <- foverlaps(regions, bodies, by.x = c("chrom", "first", "last"), nomatch = NULL)
  covered <- hits[, .(bp = sum(pmin(last, hi) - pmax(first, lo) + 1L)), by = .(gene, label)]
  totals <- covered[, .(bp = sum(bp)), by = gene]
  if (hmm) stopifnot(all(totals$bp[match(genes$gene, totals$gene)] == genes$end - genes$start))
  for (state in unique(regions$label)) {
    counts <- covered[label == state]
    bp <- counts$bp[match(genes$gene, counts$gene)]
    fraction <- fcoalesce(bp, 0L) / (genes$end - genes$start)
    stopifnot(all(fraction >= 0 & fraction <= 1))
    result[, (paste(src$accession, state, sep = "_")) := fraction]
  }
}

read_calls <- function(path, rep_id) {
  sites <- fread(cmd = paste("gzip -dc", shQuote(path)), header = FALSE, skip = 1L,
                 select = c(1, 2, 3, 6, 10, 11),
                 col.names = c("chrom", "pos", "end", "strand", "depth", "pct"))
  stopifnot(all(sites$end == sites$pos + 1L), all(sites$strand %in% c("+", "-")),
            all(sites$depth > 0), all(sites$pct >= 0 & sites$pct <= 100))
  # Anchor both strands at the plus-strand C, but apply UCSC's 10x cutoff per call.
  calls <- sites[depth >= 10, .(chrom, pos = pos - (strand == "-"), depth, pct)]
  calls[, last := pos]
  hits <- foverlaps(calls, promoters, by.x = c("chrom", "pos", "last"), nomatch = NULL)
  hits[, .(gene, pos, depth, pct, replicate = rep_id)]
}

rrbs <- sources[track == "RRBS"]
for (line in unique(rrbs$biosample)) {
  pair <- rrbs[biosample == line][order(replicate)]
  stopifnot(identical(pair$replicate, 1:2))
  calls <- rbindlist(Map(read_calls, pair$path, pair$replicate))
  shared <- unique(calls[, .(gene, pos, replicate)])[, .N, by = .(gene, pos)][N == 2L, .N, by = gene]
  prefix <- gsub("-", "_", line, fixed = TRUE)
  result[, (paste0(prefix, "_shared_cpg")) := fcoalesce(shared$N[match(gene, shared$gene)], 0L)]
  for (r in 0:2) {
    subset <- if (r == 0L) calls else calls[replicate == r]
    stats <- subset[, .(meth = sum(depth * as.numeric(pct)) / (100 * sum(depth)),
                        cpg = uniqueN(pos), depth = sum(depth)), by = gene]
    stopifnot(all(stats$meth >= 0 & stats$meth <= 1))
    key <- if (r == 0L) prefix else paste0(prefix, "_rep", r)
    idx <- match(genes$gene, stats$gene)
    result[, (paste0(key, "_meth")) := stats$meth[idx]]
    for (field in c("cpg", "depth")) {
      result[, (paste(key, field, sep = "_")) := fcoalesce(stats[[field]][idx], 0L)]
    }
  }
}
fwrite(result, "gene_context.tsv", sep = "\t", na = "NA")
