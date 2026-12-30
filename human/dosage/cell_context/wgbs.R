library(data.table)

sources <- fread("manifest.tsv", na.strings = "NA")[track == "WGBS"]
sources[, path := file.path("raw", file)]
stopifnot(nrow(sources) == 3L, all(file.exists(sources$path)),
          all(tools::md5sum(sources$path) == sources$md5))
ids <- fread("raw/WGBS_samples.tsv", header = FALSE)$V1
promoters <- fread("gene_context.tsv", select = c("gene", "chr", "prom_start", "prom_end"))
stopifnot(length(ids) == 37L, !anyDuplicated(ids), !anyDuplicated(promoters$gene),
          setequal(promoters$chr, 1:22))

# Roadmap gives one-based C and G rows. Use only the C, even if the G differs.
promoter_rows <- function(path, windows) {
  pos <- fread(path, header = FALSE, select = 1L)$V1
  stopifnot(length(pos) %% 2 == 0, !is.unsorted(pos, strictly = TRUE))
  cytosines <- seq.int(1L, length(pos), by = 2L)
  stopifnot(all(pos[cytosines + 1L] == pos[cytosines] + 1L))
  sites <- data.table(pos = pos[cytosines] - 1L, row = cytosines)
  sites[, last := pos]
  hits <- foverlaps(sites, windows, by.x = c("pos", "last"), nomatch = NULL)
  values <- fread(path, header = FALSE, col.names = c("pos", ids))
  values[hits$row, .SD, .SDcols = ids][, `:=`(gene = hits$gene, pos = hits$pos)]
}

summarize_chromosome <- function(chrom, directory) {
  windows <- promoters[chr == chrom, .(gene, lo = prom_start, hi = prom_end - 1L)]
  setkey(windows, lo, hi)
  fm <- promoter_rows(file.path(directory, "FractionalMethylation_Removed_E027_E064_Fixed_E012",
                                paste0("chr", chrom, ".fm")), windows)
  rc <- promoter_rows(file.path(directory, "ReadCoverage_Removed_E027_E064",
                                paste0("chr", chrom, ".rc")), windows)
  stopifnot(identical(fm$gene, rc$gene), identical(fm$pos, rc$pos))
  # The corrected E012 fractions and older depth release have different missing sites.
  for (id in ids) {
    f <- fm[[id]]
    d <- rc[[id]]
    stopifnot(all(f == -1 | (f >= 0 & f <= 1)), all(d >= -1))
    set(fm, which(f == -1 | d <= 3), id, NA_real_)
  }
  meth <- fm[, lapply(.SD, mean, na.rm = TRUE), by = gene, .SDcols = ids]
  counts <- fm[, lapply(.SD, function(x) sum(!is.na(x))), by = gene, .SDcols = ids]
  setnames(meth, ids, paste0(ids, "_wgbs"))
  setnames(counts, ids, paste0(ids, "_wgbs_cpg"))
  merge(meth, counts, by = "gene")
}

build_wgbs <- function() {
  directory <- tempfile("roadmap-")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  for (archive in sources[endsWith(file, ".tar.gz"), path]) {
    stopifnot(untar(archive, exdir = directory) == 0L)
  }
  samples <- rbindlist(lapply(1:22, summarize_chromosome, directory = directory))
  result <- merge(promoters[, .(gene)], samples, by = "gene", all.x = TRUE, sort = FALSE)
  for (key in paste0(ids, "_wgbs_cpg")) {
    set(result, which(is.na(result[[key]])), key, 0L)
  }
  # Roadmap flags E003 and E017 as outliers. Keep their individual values for comparison.
  panel <- setdiff(ids, c("E003", "E017"))
  fractions <- as.matrix(result[, paste0(panel, "_wgbs"), with = FALSE])
  result[, `:=`(wgbs_mean = rowMeans(fractions, na.rm = TRUE),
                wgbs_n = rowSums(!is.na(fractions)),
                wgbs_sd = apply(fractions, 1, sd, na.rm = TRUE),
                wgbs_mean_all = rowMeans(.SD, na.rm = TRUE)), .SDcols = paste0(ids, "_wgbs")]
  setcolorder(result, c("gene", "wgbs_mean", "wgbs_n", "wgbs_sd", "wgbs_mean_all"))
  stopifnot(identical(result$gene, promoters$gene), all(result$wgbs_n <= 35))
  fwrite(result, "wgbs_promoters.tsv", sep = "\t", na = "NA")
}

build_wgbs()
