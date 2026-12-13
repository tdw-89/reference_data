# Interaction degree (HuRI, STRING experiments) and publication counts -> indicators/interactions.tsv
source("scripts/common.R")

g <- load_genes()
STRING_MIN <- 400  # STRING "medium confidence" on the experimental channel

# HuRI: genes outside the screened space (Space III) get NA
huri <- fread(raw("HuRI.tsv"), header = FALSE, col.names = c("a", "b"))
huri <- rbind(huri, huri[, .(a = b, b = a)])
space <- fread(raw("HuRI_paper_SuppTable1_space.txt"))[in_space_3 == 1, Ensembl_gene_id]
hd <- huri[, .(huri_degree = uniqueN(b[b != a]), huri_homodimer = any(b == a)), by = .(ensg = a)]
hu <- g[, .(hgnc_id, ensg, huri_screened = ensg %in% space)]
hu <- merge(hu, hd, by = "ensg", all.x = TRUE)
hu[huri_screened & is.na(huri_degree), `:=`(huri_degree = 0L, huri_homodimer = FALSE)]
hu[huri_screened == FALSE, `:=`(huri_degree = NA, huri_homodimer = NA)]
message("HuRI genes with partners but outside the space (set to NA): ",
        sum(hd$ensg %in% g$ensg & !hd$ensg %in% space))

# STRING v12: ENSP -> HGNC through STRING's own alias table; NA if the gene has no STRING protein
al <- fread(cmd = paste("gzcat", raw("string_9606.protein.aliases.v12.0.txt.gz")),
            col.names = c("p", "alias", "source"))[source == "Ensembl_HGNC_hgnc_id", .(p, hgnc_id = alias)]
st <- fread(cmd = paste("gzcat", raw("string_9606.protein.links.detailed.v12.0.txt.gz")),
            select = c("protein1", "protein2", "experimental"))[experimental >= STRING_MIN]
st <- merge(st, al, by.x = "protein1", by.y = "p")
st <- merge(st, al[, .(protein2 = p, hgnc2 = hgnc_id)], by = "protein2")
sd <- st[hgnc_id != hgnc2, .(string_exp_degree = uniqueN(hgnc2)), by = hgnc_id]
sd <- merge(data.table(hgnc_id = unique(al$hgnc_id)), sd, all.x = TRUE)
sd[is.na(string_exp_degree), string_exp_degree := 0L]

# gene2pubmed: distinct PubMed IDs per Entrez gene
gp <- fread(cmd = paste("gzcat", raw("gene2pubmed.gz")), col.names = c("tax", "entrez", "pmid"))[tax == 9606]
np <- gp[, .(n_pubs = uniqueN(pmid)), by = entrez]

out <- merge(hu[, .(hgnc_id, huri_degree, huri_homodimer, huri_screened)], sd, by = "hgnc_id", all.x = TRUE)
out <- merge(out, merge(g[, .(hgnc_id, entrez)], np, by = "entrez", all.x = TRUE)[, .(hgnc_id, n_pubs)],
             by = "hgnc_id", all.x = TRUE)
out[is.na(n_pubs), n_pubs := 0L]
write_ind(out, "interactions")
