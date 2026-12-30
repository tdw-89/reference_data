# Run from overexpression/. Inputs are the snapshots listed in manifest.tsv.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
write_tab <- function(x, path) fwrite(x, path, sep="\t", na="NA", quote="auto")
sheet <- function(file, id, ...) {
    path <- Sys.glob(file)
    stopifnot(length(path)==1)
    as.data.table(suppressMessages(readxl::read_excel(path, sheet=id, guess_max=50000, ...)))
}
genes <- fread("derived/genes.tsv", na.strings="NA")
stopifnot(!anyDuplicated(genes$hgnc_id), !anyDuplicated(genes$symbol))
lookup <- function(field, priority) {
    pairs <- unique(genes[, .(key=trimws(unlist(strsplit(get(field),"|",fixed=TRUE)))), by=hgnc_id])
    pairs[!is.na(key) & nzchar(key), .(hgnc_id=if(.N==1) hgnc_id else NA_character_, priority), by=key]
}
keys <- unique(rbindlist(Map(lookup, c("symbol","prev_symbol","alias_symbol"),1:3)), by="key")
# Excel serials in these two source sheets are all March or September.
resolve <- function(x) {
    key <- trimws(x)
    change <- grepl("^[0-9]{5}$",key)
    if(any(change)) {
        date <- as.Date(as.integer(key[change]),origin="1899-12-30")
        stopifnot(all(format(date,"%m") %in% c("03","09")))
        key[change] <- paste0(ifelse(format(date,"%m")=="03","MARCH","SEPT"),as.integer(format(date,"%d")))
    }
    idx <- match(key,keys$key)
    z <- keys[idx]
    stopifnot(nrow(z)==length(x),all(z$key[!is.na(idx)]==key[!is.na(idx)]))
    data.table(source_symbol=x, lookup_symbol=key, hgnc_id=z$hgnc_id,
               method=fifelse(is.na(z$hgnc_id),"unresolved",c("current","previous","alias")[z$priority]))
}
# Keep the input measurement signed. Positive percentile means depletion.
percent <- function(x) (frank(-x,ties.method="average",na.last="keep")-0.5)/sum(!is.na(x))
measure <- function(dt, study, fields) {
    stopifnot(!anyDuplicated(dt$hgnc_id))
    z <- melt(dt[!is.na(hgnc_id)],id.vars="hgnc_id", measure.vars=fields,
              variable.name="cell",value.name="effect",variable.factor=FALSE,na.rm=TRUE)
    stopifnot(all(is.finite(z$effect)))
    z[,study:=study][,depletion_pct:=percent(effect),by=cell]
    z
}
# ARGOS Supplementary Data 4. Inspect column labels and paired early/late values.
argfile <- "argos_2025/*MOESM7_ESM.xlsx"
a <- sheet(argfile,2)
qc <- sheet(argfile,3)
stopifnot(identical(a[[1]],qc[[1]]),identical(a[[2]],qc[[2]]), !anyDuplicated(a[[2]]))
early <- c(seq(5,19,2),seq(22,38,2))
cells <- sub("[- ]ETP$","",names(a)[early])
stopifnot(length(cells)==17,all(grepl("DMSO",names(a)[early+1])),all(grepl("LFC",names(a)[40:55])),
          identical(cells,c("H2077","BE2C","NB69","LAN-1","Meljuso","OVCAR4","OVSAHO","Kura","BT474","D283","D458","T47D","SKBr3","LnCAP","TC32","SKNEP1","WM266-4")))
lfc <- as.matrix(a[,early+1,with=FALSE])-as.matrix(a[,..early])
stopifnot(max(abs(lfc[,1:16]-as.matrix(a[,40:55])))<0.011)
lfc <- round(lfc,10)  # remove binary subtraction noise before assigning ties
colnames(lfc) <- cells
am <- cbind(data.table(construct=a[[2]],best_match=a[[4]],warning=qc$WARNINGS),resolve(a[[3]]))
am[,best_hgnc:=resolve(best_match)$hgnc_id]
am[,use:=!is.na(hgnc_id) & !is.na(best_hgnc) & hgnc_id==best_hgnc &
             !grepl("PREMATURE_STOP|FRAMESHIFT|MUTATED_RECOMB",warning)]
write_tab(am,"argos_2025/construct_mapping.tsv")
ax <- cbind(am,as.data.table(lfc))
ag <- ax[use==TRUE,c(list(n_constructs=.N),lapply(.SD,median)),by=hgnc_id,.SDcols=cells]
write_tab(ag,"argos_2025/gene_log2fc.tsv")
# HUES64. Average log2FC and the authors' Direction statistic are distinct.
h <- sheet("naxerova_2021/*xlsx","ORF Proliferation edgeR")
stopifnot(names(h)[6]=="PD13vsPD0_log2FC")
hm <- cbind(resolve(h$Genes),h[,2:6])
write_tab(hm,"naxerova_2021/proliferation.tsv")
hg <- hm[!is.na(hgnc_id),.(HUES64=median(PD13vsPD0_log2FC)),by=hgnc_id]
# Gilbert activation growth only. Keep outside the ORF estimates.
g <- sheet("gilbert_2014/*xlsx",1,skip=2,col_names=FALSE,col_types=c("text","skip","skip","numeric","skip"))
gm <- cbind(resolve(g[[1]]),data.table(gamma=g[[2]]))
write_tab(gm,"gilbert_2014/activation.tsv")
gg <- gm[!is.na(hgnc_id) & is.finite(gamma),.(K562=median(gamma)),by=hgnc_id]
s <- fread("sack_2018/sack.tsv",na.strings="NA")
ss <- s[,.(hgnc_id,HMEC=sack_l2fc_hmec,HPNE=sack_l2fc_hpne,IMR90=sack_l2fc_imr90)]
obs <- rbindlist(list(measure(ss,"sack",names(ss)[-1]), measure(ag,"argos",cells),
                     measure(hg,"hesc","HUES64"),measure(gg,"gilbert","K562")))
stopifnot(!anyDuplicated(obs,by=c("hgnc_id","study","cell")),all(obs$hgnc_id %in% genes$hgnc_id))
setorder(obs,study,cell,hgnc_id)
write_tab(obs,"derived/screens.tsv")
write_tab(obs[,.(genes=.N,median_effect=median(effect),negative=sum(effect<0)),by=.(study,cell)],"derived/coverage.tsv")
# Average available within-cell percentiles, then re-rank within each study.
# A study has one vote. Missing screens aren't zeroes.
st <- obs[,.(n=.N,avg=mean(depletion_pct)),by=.(hgnc_id,study)]
st[,pct:=percent(-avg),by=study]
out <- merge(genes[,.(hgnc_id,symbol)],dcast(st,hgnc_id~study,value.var=c("pct","n")),by="hgnc_id",all.x=TRUE)
orf <- c("pct_sack","pct_argos","pct_hesc")
mat <- as.matrix(out[,..orf])
out[,n_studies:=rowSums(!is.na(mat))]
out[,mean_pct:=fifelse(n_studies>=2,rowMeans(mat,na.rm=TRUE),NA_real_)]
out[,panel:=apply(!is.na(mat),1,function(x)paste(sub("pct_","",orf[x]),collapse="+"))]
out[,rank_in_panel:=frank(-mean_pct,na.last="keep",ties.method="average"),by=panel]
out[,worst_pct:=fifelse(n_studies==3,pmin(pct_sack,pct_argos,pct_hesc),NA_real_)]
out[,all_top_decile:=worst_pct>=0.9]
setorder(out,-n_studies,panel,-mean_pct,symbol,na.last=TRUE)
write_tab(out,"derived/sensitivity.tsv")
write_tab(out[all_top_decile==TRUE],"derived/consistent_hits.tsv")
write_tab(out[,.(genes=.N),by=.(panel,n_studies)],"derived/panels.tsv")
# Compare screens on common genes and quantify top-decile agreement.
pairs <- combn(c(orf,"pct_gilbert"),2,simplify=FALSE)
check <- rbindlist(lapply(pairs,function(pair){
    data <- na.omit(out[,..pair])
    u <- data[[1]]; v <- data[[2]]
    data.table(a=pair[1],b=pair[2],genes=length(u),rho=cor(u,v,method="spearman"),
               both_top10=sum(u>=.9 & v>=.9),expected_if_independent=sum(u>=.9)*sum(v>=.9)/length(u))
}))
write_tab(check,"derived/agreement.tsv")
print(check);print(out[, .N,by=.(n_studies,panel)])
print(out[all_top_decile==TRUE,.N]);print(out[1:10,.(symbol,pct_sack,pct_argos,pct_hesc,mean_pct)])
print(am[, .N,by=use]);print(hm[, .N,by=method]);print(gm[, .N,by=method])
print(obs[,.(genes=uniqueN(hgnc_id),cells=uniqueN(cell)),by=study])
print(out[symbol %in% c("PROP1","RNPS1","KIAA2013","ANXA2R","ELAVL1","MAGEA9","MAGEA9B","RBM14"),.(symbol,pct_sack,pct_argos,pct_hesc,pct_gilbert)])
# Out-of-study checks. Compare on a fixed set of genes with all three ORF studies.
common <- out[n_studies==3]
held <- rbindlist(lapply(c(orf,"pct_gilbert"),function(target) {
    cols <- setdiff(orf,target)
    v <- common[!is.na(get(target))]
    score <- rowMeans(as.matrix(v[,..cols]))
    test <- v[[target]]
    top <- frank(-score,ties.method="average") <= nrow(v)*.1
    data.table(held_out=target,genes=nrow(v),rho=cor(score,test,method="spearman"),
               top_n=sum(top),also_high=sum(top & test>=.9),fraction=mean(test[top]>=.9),baseline=mean(test>=.9))
}))
print(held)
write_tab(held,"derived/held_out.tsv")
# Revisit the prior two-cell threshold without including Sack in the follow-up.
prior <- s[!is.na(sack_l2fc_hmec) & !is.na(sack_l2fc_hpne) &
           pmax(sack_l2fc_hmec,sack_l2fc_hpne)<= -1 & pmax(sack_slogp_hmec,sack_slogp_hpne)<= -3]
prior <- merge(prior,out,by="hgnc_id")
prior[,both_new_high:=fifelse(is.na(pct_argos)|is.na(pct_hesc),NA,pct_argos>=.9 & pct_hesc>=.9)]
write_tab(prior,"derived/sack_followup.tsv")
# Independent audit of score direction, key matching and raw-to-output row counts.
stopifnot(nrow(am)==nrow(a),nrow(hm)==nrow(h),nrow(gm)==nrow(g),
    nrow(out)==nrow(genes),!anyDuplicated(out$hgnc_id),
    all(is.na(out$mean_pct)==(out$n_studies<2)),
    all(obs[,.(ok=all(diff(depletion_pct[order(effect)])<=0)),by=.(study,cell)]$ok),
    all(out[!is.na(mean_pct),mean_pct>=0 & mean_pct<=1]),
    all(out[n_studies==3,abs(mean_pct-(pct_argos+pct_hesc+pct_sack)/3)<1e-12]),
    all(genes$hgnc_id==resolve(genes$symbol)$hgnc_id))
print(prior[, .N,by=both_new_high])
print(packageVersion('readxl'))
