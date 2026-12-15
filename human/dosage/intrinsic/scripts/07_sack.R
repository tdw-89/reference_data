# Human ORF overexpression screens (Sack et al. 2018, Tables S2B and S2C) -> indicators/sack.tsv
source("scripts/common.R")

g <- load_genes()
sm <- symbol_map(g)
f <- raw("Sack-supplement-Table_S2.xlsx")
num <- function(x) suppressWarnings(as.numeric(x))

# Per-ORF log2 fold change and signed -log10 p; library 2 has no IMR90 screen
l1 <- as.data.table(suppressWarnings(readxl::read_excel(f, sheet = "S2B", skip = 2)))
l2 <- as.data.table(suppressWarnings(readxl::read_excel(f, sheet = "S2C", skip = 3)))
orf <- rbind(
  l1[, .(orf = ORF.Clone.ID, sym = GeneSymbol, entrez = as.character(`Entrez GeneID`),
         hmec = num(HMEC.Log2), hpne = num(HPNE.Log2), imr90 = num(IMR90.Log2),
         p_hmec = num(HMEC.Signed.Neg.Log.pval), p_hpne = num(HPNE.Signed.Neg.Log.pval),
         p_imr90 = num(IMR90.Signed.Neg.Log.pval))],
  l2[, .(orf = `ORF Clone ID`, sym = `Gene Symbol`, entrez = as.character(`Entrez Gene ID`),
         hmec = num(HMEC.Log2), hpne = num(HPNE.Log2), imr90 = NA_real_,
         p_hmec = num(HMEC.Signed.Neg.Log.pval), p_hpne = num(HPNE.Signed.Neg.Log.pval), p_imr90 = NA_real_)])

# Rows with the symbol "NA" carry a stray Entrez ID (PDE7A, SOX10) in the supplement: drop them
message("ORF rows with symbol 'NA' dropped: ", orf[sym == "NA", .N])
orf <- orf[sym != "NA"]

# Excel turned SEPT/MARCH/DEC symbols into date serials (41888 = 8 Sep 2014 = SEPT8)
dt <- grepl("^[0-9]{5}$", orf$sym)
d <- as.Date(as.numeric(orf$sym[dt]), origin = "1899-12-30")
orf$sym[dt] <- paste0(c(Mar = "MARCH", Sep = "SEPT", Dec = "DEC")[format(d, "%b")], as.integer(format(d, "%d")))
message("date-mangled symbols restored: ", sum(dt))

# Match on Entrez ID, then symbol
orf[, hgnc_id := g$hgnc_id[match(entrez, as.character(g$entrez), incomparables = NA)]]
orf[is.na(hgnc_id), hgnc_id := sm$hgnc_id[match(sym, sm$sym)]]
message("ORF clones: ", nrow(orf), ", unmatched: ", sum(is.na(orf$hgnc_id)))

med <- function(x) if (all(is.na(x))) NA_real_ else round(median(x, na.rm = TRUE), 3)
s <- orf[!is.na(hgnc_id), .(sack_l2fc_hmec = med(hmec), sack_l2fc_hpne = med(hpne),
                            sack_l2fc_imr90 = med(imr90),
                            sack_slogp_hmec = med(p_hmec), sack_slogp_hpne = med(p_hpne),
                            sack_slogp_imr90 = med(p_imr90), sack_n_orfs = .N), by = hgnc_id]
out <- merge(g[, .(hgnc_id)], s, by = "hgnc_id", all.x = TRUE)
write_ind(out, "sack")
message("genes screened: ", sum(!is.na(out$sack_n_orfs)), " (IMR90: ", sum(!is.na(out$sack_l2fc_imr90)), ")")
