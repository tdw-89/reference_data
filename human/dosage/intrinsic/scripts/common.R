# Shared paths and ID mapping. Run scripts from the intrinsic/ folder.
suppressPackageStartupMessages(library(data.table))
if (!dir.exists("raw")) stop("run from human/dosage/intrinsic")
dir.create("indicators", showWarnings = FALSE)

raw <- function(f) file.path("raw", f)
write_ind <- function(dt, name) {
  fwrite(dt, file.path("indicators", paste0(name, ".tsv")), sep = "\t", na = "NA", quote = FALSE)
  message(name, ": ", nrow(dt), " rows")
}
split_ids <- function(x, sep = "|") lapply(strsplit(ifelse(is.na(x), "", x), sep, fixed = TRUE), trimws)

load_genes <- function() fread("genes.tsv", na.strings = "NA")

# One row per (key, hgnc_id); keys can map to several genes.
uniprot_map <- function(g) g[, .(acc = unlist(split_ids(uniprot_all))), by = hgnc_id][acc != ""]

# Current symbol first, then unambiguous previous symbol, then unambiguous alias.
symbol_map <- function(g) {
  cur <- g[, .(sym = symbol, hgnc_id)]
  prev <- g[, .(sym = unlist(split_ids(prev_symbol))), by = hgnc_id][sym != ""]
  alias <- g[, .(sym = unlist(split_ids(alias_symbol))), by = hgnc_id][sym != ""]
  uniq <- function(d) d[!sym %in% cur$sym][, if (.N == 1) .SD, by = sym]
  prev <- uniq(prev)
  alias <- uniq(alias)[!sym %in% prev$sym]
  rbind(cur, prev, alias)
}

base_acc <- function(x) sub("-.*$", "", x)
