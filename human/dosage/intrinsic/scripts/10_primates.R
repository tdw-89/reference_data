# Map human intrinsic triplosensitivity scores onto human T2T-CHM13v2.0 and the five
# non-human primate RefSeq T2T assemblies (chimp, bonobo, gorilla, pongo_abelii, macaque).
# Two-tier mapping: (1) official orthology / IDs (NCBI gene_orthologs, VGNC, symbol),
# (2) RefSeq CDS sequence homology via minimap2 for multi-copy and LOC... duplicates.
source("scripts/common.R")
dir.create("primates", showWarnings = FALSE)

args <- commandArgs(trailingOnly = TRUE)
if (!("--reuse-prep" %in% args) || !file.exists("raw/primate_prep/macaque_cds_hits.tsv")) {
  rc <- system2("python3", c("-I", "scripts/prep_primate_homologs.py"))
  if (rc != 0) stop("prep_primate_homologs.py failed with status ", rc)
}

# ---- load human scores, indicators, and reference CDS exon counts ----
g <- load_genes()[, entrez := as.character(entrez)]
sc <- fread("intrinsic_score.tsv", na.strings = "NA")[, entrez := as.character(entrez)]
ind <- fread("intrinsic_indicators.tsv", na.strings = "NA",
             select = c("hgnc_id", "n_pubs", "is_ohnolog_2R", "is_tf", "is_kzfp", "is_olfr", "is_pcdh"))
h_cds <- fread("raw/primate_prep/human_cds_meta.tsv", na.strings = "NA")

href <- merge(sc, ind, by = "hgnc_id", all.x = TRUE, sort = FALSE)
href <- merge(href, h_cds[, .(hgnc_id, human_n_cds_exons = n_cds_exons)], by = "hgnc_id", all.x = TRUE, sort = FALSE)
href[is.na(n_pubs), n_pubs := 0L]
href[, scored := !is.na(score_model)]

# ---- human >=90%-identity paralog neighborhoods (Ensembl bidirectional + self-CDS) ----
ep <- fread(raw("ensembl_paralogs.tsv"), col.names = c("e1", "e2", "id1", "id2", "clade"))[e2 != ""]
ep <- ep[pmax(id1, id2) >= 90 & pmin(id1, id2) >= 70]
ep[, `:=`(h1 = href$hgnc_id[match(e1, href$ensg, incomparables = NA)],
          h2 = href$hgnc_id[match(e2, href$ensg, incomparables = NA)])]
ep <- ep[!is.na(h1) & !is.na(h2) & h1 != h2, .(h1, h2)]

sp90 <- fread("raw/primate_prep/human_self_paralog90.tsv", colClasses = list(character = 1:2))
sp90 <- sp90[cds_ident >= 0.90 & pmax(cds_qcov, cds_tcov) >= 0.90 & pmin(cds_qcov, cds_tcov) >= 0.70 &
             hgnc_id_1 %in% href$hgnc_id & hgnc_id_2 %in% href$hgnc_id & hgnc_id_1 != hgnc_id_2,
             .(h1 = hgnc_id_1, h2 = hgnc_id_2)]

p90_edges <- unique(rbind(
  href[, .(h1 = hgnc_id, h2 = hgnc_id)],
  ep, ep[, .(h1 = h2, h2 = h1)],
  sp90, sp90[, .(h1 = h2, h2 = h1)]
))

# ---- shared lookups: symbols, human Entrez->HGNC, NCBI gene_orthologs, VGNC ----
cur_exact <- g[, .(sym = symbol, hgnc_id, is_current = TRUE)]
# RefSeq names mitochondrial genes ND1..ND6, COX1..COX3, CYTB, ATP6, ATP8 (without MT-)
mt_map <- data.table(
  sym = c("ATP6", "ATP8", "COX1", "COX2", "COX3", "CYTB", "ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6"),
  human_sym = c("MT-ATP6", "MT-ATP8", "MT-CO1", "MT-CO2", "MT-CO3", "MT-CYB", "MT-ND1", "MT-ND2", "MT-ND3", "MT-ND4", "MT-ND4L", "MT-ND5", "MT-ND6")
)
mt_map <- merge(mt_map, g[, .(human_sym = symbol, hgnc_id)], by = "human_sym")[, .(sym, hgnc_id, is_current = TRUE)]
cur_exact <- unique(rbind(cur_exact, mt_map), by = "sym")
cur_upper <- copy(cur_exact)[, sym_up := toupper(sym)][, if (uniqueN(hgnc_id) == 1L) .(hgnc_id = hgnc_id[1], is_current = TRUE), by = sym_up]

sm_all <- symbol_map(g)
alt_exact <- sm_all[!sym %in% cur_exact$sym, .(sym, hgnc_id, is_current = FALSE)]
alt_upper <- copy(alt_exact)[, sym_up := toupper(sym)][!sym_up %in% cur_upper$sym_up][, if (uniqueN(hgnc_id) == 1L) .(hgnc_id = hgnc_id[1], is_current = FALSE), by = sym_up]

t2t_raw <- fread("raw/primate_prep/human_genes.tsv", na.strings = "NA", colClasses = "character")
h_gid_map <- unique(rbind(
  href[!is.na(entrez) & entrez != "", .(human_gid = entrez, hgnc_id)],
  t2t_raw[!is.na(ncbi_gene_id) & hgnc_dbxref %in% href$hgnc_id, .(human_gid = ncbi_gene_id, hgnc_id = hgnc_dbxref)]
))

PRIMATE_TAX <- c(chimp = "9598", bonobo = "9597", gorilla = "9595", pongo_abelii = "9601", macaque = "9544")
go_raw <- fread(cmd = paste("gzcat", raw("gene_orthologs.gz")), colClasses = "character",
                col.names = c("tax1", "gid1", "rel", "tax2", "gid2"))
ncbi_orth <- unique(rbind(
  go_raw[tax1 == "9606" & tax2 %in% PRIMATE_TAX, .(taxid = tax2, ncbi_gene_id = gid2, human_gid = gid1)],
  go_raw[tax2 == "9606" & tax1 %in% PRIMATE_TAX, .(taxid = tax1, ncbi_gene_id = gid1, human_gid = gid2)]
))
ncbi_orth <- unique(merge(ncbi_orth, h_gid_map, by = "human_gid", allow.cartesian = TRUE)[, .(taxid, ncbi_gene_id, hgnc_id)])

vg_raw <- fread(cmd = paste("gzcat", raw("all_vgnc_gene_set_All.tsv.gz")), quote = "", colClasses = "character",
                select = c("taxon_id", "vgnc_id", "ncbi_id", "hgnc_orthologs"))
vg_raw <- vg_raw[taxon_id %in% PRIMATE_TAX & !is.na(hgnc_orthologs) & hgnc_orthologs != ""]
vg_exp <- vg_raw[, .(hgnc_id = unlist(strsplit(hgnc_orthologs, "[|,]"))), by = .(taxid = taxon_id, vgnc_id, ncbi_id)]
vg_exp <- unique(vg_exp[hgnc_id %in% href$hgnc_id])

# Connected components helper on bipartite (species GeneID <-> human HGNC)
uf_components <- function(a, b, all_nodes) {
  par <- seq_along(all_nodes)
  find <- function(i) { while (par[i] != i) { par[i] <<- par[par[i]]; i <- par[i] }; i }
  ia <- match(a, all_nodes); ib <- match(b, all_nodes)
  ok <- !is.na(ia) & !is.na(ib)
  for (k in which(ok)) { ra <- find(ia[k]); rb <- find(ib[k]); if (ra != rb) par[ra] <- rb }
  vapply(seq_along(all_nodes), find, 1L)
}

# ---- map one assembly (human T2T or a non-human primate) ----
map_assembly <- function(sp, taxid) {
  sg <- fread(file.path("raw/primate_prep", paste0(sp, "_genes.tsv")), na.strings = "NA",
              colClasses = list(character = c(1:7, 10:12), integer = c(8, 9, 13, 14)))
  sg[, row_idx := .I]
  sg[, n_gff_loci := .N, by = ncbi_gene_id]

  hits <- fread(file.path("raw/primate_prep", paste0(sp, "_cds_hits.tsv")),
                colClasses = list(character = 1:2, integer = 3:4, numeric = 5:7))
  hits <- hits[hgnc_id %in% href$hgnc_id]

  # Build candidate table per row_idx across ordered tiers
  tiers <- if (sp == "human") c("hgnc_id", "entrez_id", "symbol", "cds_homology") else
                              c("ncbi_orthologs", "vgnc", "symbol", "cds_homology")

  cand_list <- list()
  if (sp == "human") {
    t1 <- sg[!is.na(hgnc_dbxref) & hgnc_dbxref %in% href$hgnc_id, .(row_idx, hgnc_id = hgnc_dbxref, rank = 1L)]
    t2 <- sg[!is.na(ncbi_gene_id), .(row_idx, ncbi_gene_id)]
    t2 <- merge(t2, href[!is.na(entrez), .(ncbi_gene_id = entrez, hgnc_id)], by = "ncbi_gene_id")[, .(row_idx, hgnc_id, rank = 2L)]

    non_loc <- sg[!is.na(symbol) & !grepl("^LOC[0-9]+$", symbol), .(row_idx, ncbi_gene_id, symbol, sym_up = toupper(symbol))]
    s_cur <- rbind(
      merge(non_loc, cur_exact, by.x = "symbol", by.y = "sym")[, .(row_idx, ncbi_gene_id, hgnc_id, is_current)],
      merge(non_loc[!symbol %in% cur_exact$sym], cur_upper, by = "sym_up")[, .(row_idx, ncbi_gene_id, hgnc_id, is_current)]
    )
    rem <- non_loc[!row_idx %in% s_cur$row_idx]
    s_alt <- rbind(
      merge(rem, alt_exact, by.x = "symbol", by.y = "sym")[, .(row_idx, ncbi_gene_id, hgnc_id, is_current)],
      merge(rem[!symbol %in% alt_exact$sym], alt_upper, by = "sym_up")[, .(row_idx, ncbi_gene_id, hgnc_id, is_current)]
    )
    syn_dt <- sg[!is.na(gene_synonym) & !row_idx %in% c(s_cur$row_idx, s_alt$row_idx),
                 .(sym = trimws(unlist(strsplit(gene_synonym, ",")))), by = .(row_idx, ncbi_gene_id)][sym != ""]
    syn_hit <- merge(syn_dt, href[, .(sym = symbol, hgnc_id)], by = "sym")[, if (uniqueN(hgnc_id) == 1L) .(hgnc_id = hgnc_id[1], is_current = FALSE), by = .(row_idx, ncbi_gene_id)]
    s_alt <- rbind(s_alt, syn_hit)
    # Require sequence homology confirmation (>=60% CDS identity) for previous/alias/synonym matches
    if (nrow(s_alt)) {
      s_alt <- merge(s_alt, hits[cds_ident >= 0.60, .(ncbi_gene_id, hgnc_id)], by = c("ncbi_gene_id", "hgnc_id"))
    }
    t3 <- unique(rbind(s_cur[, .(row_idx, hgnc_id)], s_alt[, .(row_idx, hgnc_id)]))[, rank := 3L]
    cand_list <- list(t1, t2, t3)
  } else {
    t1 <- merge(sg[!is.na(ncbi_gene_id), .(row_idx, ncbi_gene_id)],
                ncbi_orth[taxid == PRIMATE_TAX[[sp]], .(ncbi_gene_id, hgnc_id)],
                by = "ncbi_gene_id")[, .(row_idx, hgnc_id, rank = 1L)]

    v_by_id <- merge(sg[!is.na(vgnc_dbxref), .(row_idx, vgnc_id = vgnc_dbxref)],
                     vg_exp[taxid == PRIMATE_TAX[[sp]] & vgnc_id != "", .(vgnc_id, hgnc_id)],
                     by = "vgnc_id")[, .(row_idx, hgnc_id)]
    v_by_gid <- merge(sg[!is.na(ncbi_gene_id), .(row_idx, ncbi_id = ncbi_gene_id)],
                      vg_exp[taxid == PRIMATE_TAX[[sp]] & ncbi_id != "", .(ncbi_id, hgnc_id)],
                      by = "ncbi_id")[, .(row_idx, hgnc_id)]
    t2 <- unique(rbind(v_by_id, v_by_gid))[, rank := 2L]

    non_loc <- sg[!is.na(symbol) & !grepl("^LOC[0-9]+$", symbol), .(row_idx, ncbi_gene_id, symbol, sym_up = toupper(symbol))]
    s_cur <- rbind(
      merge(non_loc, cur_exact, by.x = "symbol", by.y = "sym")[, .(row_idx, ncbi_gene_id, hgnc_id, is_current)],
      merge(non_loc[!symbol %in% cur_exact$sym], cur_upper, by = "sym_up")[, .(row_idx, ncbi_gene_id, hgnc_id, is_current)]
    )
    rem <- non_loc[!row_idx %in% s_cur$row_idx]
    s_alt <- rbind(
      merge(rem, alt_exact, by.x = "symbol", by.y = "sym")[, .(row_idx, ncbi_gene_id, hgnc_id, is_current)],
      merge(rem[!symbol %in% alt_exact$sym], alt_upper, by = "sym_up")[, .(row_idx, ncbi_gene_id, hgnc_id, is_current)]
    )
    if (nrow(s_alt)) {
      s_alt <- merge(s_alt, hits[cds_ident >= 0.60, .(ncbi_gene_id, hgnc_id)], by = c("ncbi_gene_id", "hgnc_id"))
    }
    t3 <- unique(rbind(s_cur[, .(row_idx, hgnc_id)], s_alt[, .(row_idx, hgnc_id)]))[, rank := 3L]
    cand_list <- list(t1, t2, t3)
  }

  # Tier 4: CDS sequence homology (>=70% nucleotide identity, >=50% coverage of shorter & >=25% of longer)
  q_hits <- hits[cds_ident >= 0.70 & pmax(cds_qcov, cds_tcov) >= 0.50 & pmin(cds_qcov, cds_tcov) >= 0.25]
  if (nrow(q_hits)) {
    q_hits[, max_nm := max(nmatch), by = ncbi_gene_id]
    q_top <- q_hits[nmatch >= 0.98 * max_nm, .(ncbi_gene_id, hgnc_id)]
    t4 <- merge(sg[!is.na(ncbi_gene_id), .(row_idx, ncbi_gene_id)], q_top, by = "ncbi_gene_id",
                allow.cartesian = TRUE)[, .(row_idx, hgnc_id, rank = 4L)]
    cand_list[[4]] <- unique(t4)
  }

  all_cands <- rbindlist(cand_list, use.names = TRUE)
  # Keep only the highest-priority (lowest rank) tier that matched per row_idx
  all_cands[, best_rank := min(rank), by = row_idx]
  win_cands <- unique(all_cands[rank == best_rank, .(row_idx, hgnc_id, rank)])

  # Attach alignment & human metadata to break ties deterministically
  win_cands <- merge(win_cands, sg[, .(row_idx, g_sym = symbol, g_syn = gene_synonym, ncbi_gene_id)], by = "row_idx")
  win_cands <- merge(win_cands, hits[, .(ncbi_gene_id, hgnc_id, nmatch, cds_ident)],
                     by = c("ncbi_gene_id", "hgnc_id"), all.x = TRUE)
  win_cands <- merge(win_cands, href[, .(hgnc_id, h_sym = symbol, scored, n_pubs)], by = "hgnc_id")
  win_cands[, sym_match := (!is.na(g_sym) & toupper(g_sym) == toupper(h_sym)) |
                           (!is.na(g_syn) & mapply(function(sy, hs) toupper(hs) %in% toupper(trimws(strsplit(sy, ",")[[1]])), g_syn, h_sym))]
  win_cands[is.na(nmatch), nmatch := 0L]
  win_cands[is.na(cds_ident), cds_ident := 0]
  setorder(win_cands, row_idx, -sym_match, -nmatch, -cds_ident, -scored, -n_pubs, hgnc_id)

  primary <- win_cands[, .(human_hgnc_id = hgnc_id[1], method = tiers[rank[1]]), by = row_idx]

  # Expand each mapped row's candidate set H0 through human >=90%-identity paralog neighborhoods
  c_expanded <- unique(merge(win_cands[, .(row_idx, ncbi_gene_id, h1 = hgnc_id)],
                             p90_edges, by = "h1", allow.cartesian = TRUE)[, .(row_idx, ncbi_gene_id, hgnc_id = h2)])
  c_expanded <- merge(c_expanded, href[, .(hgnc_id, h_sym = symbol, score_model, score_composite)], by = "hgnc_id")
  p90_sum <- c_expanded[, .(
    n_human_paralog90 = .N,
    human_paralog90_symbols = paste(sort(unique(h_sym)), collapse = ";"),
    score_model_paralog90_mean = if (all(is.na(score_model))) NA_real_ else mean(score_model, na.rm = TRUE),
    score_model_paralog90_max  = if (all(is.na(score_model))) NA_real_ else max(score_model, na.rm = TRUE),
    score_composite_paralog90_mean = if (all(is.na(score_composite))) NA_real_ else mean(score_composite, na.rm = TRUE),
    score_composite_paralog90_max  = if (all(is.na(score_composite))) NA_real_ else max(score_composite, na.rm = TRUE)
  ), by = row_idx]

  # Orthology cardinality from connected components of distinct species GeneIDs <-> human paralog90 sets
  sp_edges <- unique(c_expanded[!is.na(ncbi_gene_id), .(s_node = paste0("S:", ncbi_gene_id), h_node = paste0("H:", hgnc_id))])
  if (nrow(sp_edges)) {
    nodes <- unique(c(sp_edges$s_node, sp_edges$h_node))
    comp_id <- uf_components(sp_edges$s_node, sp_edges$h_node, nodes)
    node_dt <- data.table(node = nodes, comp = comp_id, is_h = startsWith(nodes, "H:"))
    comp_stats <- node_dt[, .(n_h_comp = sum(is_h), n_s_comp = sum(!is_h)), by = comp]
    comp_stats[, ortholog_rel := fcase(
      n_h_comp == 1L & n_s_comp == 1L, "one-to-one",
      n_h_comp == 1L & n_s_comp >  1L, "one-to-many",
      n_h_comp >  1L & n_s_comp == 1L, "many-to-one",
      default = "many-to-many"
    )]
    gid_comp <- merge(node_dt[is_h == FALSE, .(ncbi_gene_id = sub("^S:", "", node), comp)],
                      comp_stats[, .(comp, ortholog_rel, n_species_in_human_paralog90 = n_s_comp)], by = "comp")[, !"comp"]
  } else {
    gid_comp <- data.table(ncbi_gene_id = character(), ortholog_rel = character(), n_species_in_human_paralog90 = integer())
  }

  # Assemble output table (one row per protein-coding GFF gene locus)
  out <- merge(sg, primary, by = "row_idx", all.x = TRUE, sort = FALSE)
  out <- merge(out, p90_sum, by = "row_idx", all.x = TRUE, sort = FALSE)
  out <- merge(out, hits[, .(ncbi_gene_id, human_hgnc_id = hgnc_id,
                             cds_ident = round(cds_ident, 4), cds_qcov = round(cds_qcov, 4), cds_tcov = round(cds_tcov, 4))],
               by = c("ncbi_gene_id", "human_hgnc_id"), all.x = TRUE, sort = FALSE)
  out <- merge(out, href[, .(
    human_hgnc_id = hgnc_id, human_symbol = symbol, human_entrez = entrez, human_n_cds_exons,
    human_family_id = family_id, human_family_size = family_size,
    human_is_ohnolog_2R = is_ohnolog_2R, human_is_tf = is_tf, human_is_kzfp = is_kzfp,
    human_is_olfr = is_olfr, human_is_pcdh = is_pcdh,
    pred_yeast_cnl, pred_yeast_toxic, pred_sack, pred_zf_retained, score_model, score_composite
  )], by = "human_hgnc_id", all.x = TRUE, sort = FALSE)
  out <- merge(out, gid_comp, by = "ncbi_gene_id", all.x = TRUE, sort = FALSE)

  out[, status := fifelse(!is.na(human_hgnc_id), "mapped", "unmapped")]
  out[!is.na(human_hgnc_id), n_species_co_orthologs := uniqueN(ncbi_gene_id), by = human_hgnc_id]
  out[!is.na(human_family_id), n_species_in_human_family := uniqueN(ncbi_gene_id), by = human_family_id]
  out[, putative_retrocopy := fifelse(!is.na(n_cds_exons) & !is.na(human_n_cds_exons),
                                      n_cds_exons == 1L & human_n_cds_exons >= 3L, NA)]
  out[, species := sp]

  p90_num <- c("score_model_paralog90_mean", "score_model_paralog90_max",
               "score_composite_paralog90_mean", "score_composite_paralog90_max")
  out[, (p90_num) := lapply(.SD, signif, 4), .SDcols = p90_num]

  setorder(out, row_idx)
  cols <- c(
    "species", "gff_id", "symbol", "ncbi_gene_id", "seqid", "start", "end", "strand",
    "cds_len_bp", "n_cds_exons", "n_gff_loci",
    "status", "method", "cds_ident", "cds_qcov", "cds_tcov",
    "ortholog_rel", "n_species_co_orthologs", "n_species_in_human_paralog90", "n_species_in_human_family",
    "putative_retrocopy",
    "human_hgnc_id", "human_symbol", "human_entrez", "human_n_cds_exons",
    "human_family_id", "human_family_size",
    "human_is_ohnolog_2R", "human_is_tf", "human_is_kzfp", "human_is_olfr", "human_is_pcdh",
    "pred_yeast_cnl", "pred_yeast_toxic", "pred_sack", "pred_zf_retained",
    "score_model", "score_composite",
    "n_human_paralog90", "human_paralog90_symbols",
    "score_model_paralog90_mean", "score_model_paralog90_max",
    "score_composite_paralog90_mean", "score_composite_paralog90_max"
  )
  out <- out[, ..cols]

  dest <- if (sp == "human") "intrinsic_score.T2T.tsv" else file.path("primates", paste0(sp, ".tsv"))
  fwrite(out, dest, sep = "\t", na = "NA", quote = FALSE)
  message(sprintf("%-12s -> %-28s | %5d PC loci | %5d mapped (%.1f%%) | %5d scored (%.1f%%)",
                  sp, dest, nrow(out), sum(out$status == "mapped"), 100 * mean(out$status == "mapped"),
                  sum(!is.na(out$score_model)), 100 * mean(!is.na(out$score_model))))
  out
}

all_sp <- c(human = "9606", PRIMATE_TAX)
res <- lapply(names(all_sp), function(sp) map_assembly(sp, all_sp[[sp]]))
names(res) <- names(all_sp)

# ---- diagnostic summary across all six T2T assemblies ----
# Deduplicate by ncbi_gene_id within each species so X/Y PAR loci are counted once per gene
summ <- rbindlist(lapply(names(res), function(sp) {
  d <- res[[sp]]
  u <- unique(d, by = "ncbi_gene_id")
  is_loc <- grepl("^LOC[0-9]+$", u$symbol)
  data.table(
    species = sp,
    n_gff_loci = nrow(d),
    n_distinct_genes = nrow(u),
    n_mapped = sum(u$status == "mapped"),
    pct_mapped = round(100 * mean(u$status == "mapped"), 2),
    n_scored = sum(!is.na(u$score_model)),
    pct_scored = round(100 * mean(!is.na(u$score_model)), 2),
    n_tier1_official = sum(u$method %in% c("hgnc_id", "entrez_id", "ncbi_orthologs", "vgnc"), na.rm = TRUE),
    n_tier1_symbol = sum(u$method == "symbol", na.rm = TRUE),
    n_tier2_cds_homology = sum(u$method == "cds_homology", na.rm = TRUE),
    n_unmapped = sum(u$status == "unmapped"),
    n_loc_genes = sum(is_loc),
    n_loc_mapped = sum(is_loc & u$status == "mapped"),
    pct_loc_mapped = round(100 * mean(u$status[is_loc] == "mapped"), 2),
    n_one_to_one = sum(u$ortholog_rel == "one-to-one", na.rm = TRUE),
    n_one_to_many = sum(u$ortholog_rel == "one-to-many", na.rm = TRUE),
    n_many_to_one = sum(u$ortholog_rel == "many-to-one", na.rm = TRUE),
    n_many_to_many = sum(u$ortholog_rel == "many-to-many", na.rm = TRUE),
    n_putative_retrocopy = sum(u$putative_retrocopy %in% TRUE),
    med_score_1to1 = round(median(u[ortholog_rel == "one-to-one", score_model], na.rm = TRUE), 4),
    med_score_dup_non_retro = round(median(u[ortholog_rel %in% c("one-to-many", "many-to-many") & !(putative_retrocopy %in% TRUE), score_model], na.rm = TRUE), 4),
    med_score_putative_retro = round(median(u[putative_retrocopy %in% TRUE, score_model], na.rm = TRUE), 4),
    med_score_ohnolog = round(median(u[human_is_ohnolog_2R %in% TRUE, score_model], na.rm = TRUE), 4)
  )
}))
fwrite(summ, "primates/summary.tsv", sep = "\t", na = "NA", quote = FALSE)
print(summ)
