#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
default_results_root <- getwd()
results_root <- Sys.getenv(
  "PHENET_RESULTS_DIR",
  unset = default_results_root
)
base <- file.path(results_root, "network_sensitivity")
manifest_path <- file.path(base, "pvalue_manifest.tsv")
m <- fread(manifest_path)
if(any(!file.exists(m$output))) {
  stop("Missing p-value outputs: ",sum(!file.exists(m$output)))
}
safe_cor <- function(x,y,method="pearson") {
  ok <- is.finite(x)&is.finite(y)
  if(sum(ok)<3L || sd(x[ok])==0 || sd(y[ok])==0) {
    return(NA_real_)
  }
  cor(x[ok],y[ok],method=method)
}
one_pair <- function(id) {
  z <- m[pair_task_id==id][order(task_id)]
  if(nrow(z)!=2L) {
    stop("Pair does not have two conditions: ",id)
  }
  a <- fread(z$output[1])
  b <- fread(z$output[2])
  x <- merge(a[,.(pheno1,pheno2,p1=p_edge,wc1=weight_carrier,wr1=weight_reference)],
             b[,.(pheno1,pheno2,p2=p_edge,wc2=weight_carrier,wr2=weight_reference)],
             by=c("pheno1","pheno2"),all=TRUE)
  x[,`:=`(logp1=-log10(p1),logp2=-log10(p2))]
  union_retained <- x$wc1>0 | x$wc2>0
  sig1 <- x$p1<.05
  sig2 <- x$p2<.05
  nominal_jaccard <- if (sum(sig1 | sig2)) {
    sum(sig1 & sig2) / sum(sig1 | sig2)
  } else {
    NA_real_
  }
  data.table(pair_task_id=id,rank=z$rank[1],gene=z$gene[1],annotation=z$annotation[1],
    covariate=z$covariate[1],condition_1=z$condition[1],condition_2=z$condition[2],
    n_edges=nrow(x),n_carrier_1=unique(a$n_carrier_test),n_carrier_2=unique(b$n_carrier_test),
    logp_pearson_all=safe_cor(x$logp1,x$logp2),
    logp_spearman_all=safe_cor(x$logp1,x$logp2,"spearman"),
    logp_pearson_retained_union=safe_cor(x$logp1[union_retained],x$logp2[union_retained]),
    logp_spearman_retained_union=safe_cor(x$logp1[union_retained],x$logp2[union_retained],"spearman"),
    nominal_edges_1=sum(sig1),nominal_edges_2=sum(sig2),nominal_intersection=sum(sig1&sig2),
    nominal_union=sum(sig1|sig2),nominal_jaccard=nominal_jaccard)
}
pair_ids <- unique(m$pair_task_id)
pair_ids <- sort(pair_ids)
pair_tables <- lapply(pair_ids, one_pair)
out <- rbindlist(pair_tables, fill = TRUE)
setorder(out,rank,covariate)
summary_path <- file.path(
  base,
  "network_log10p_stability_summary.tsv"
)
fwrite(out, summary_path, sep = "\t")
bycov <- out[,.(n_groups=.N,n_correlations=sum(!is.na(logp_pearson_all)),
  median_logp_pearson=median(logp_pearson_all,na.rm=TRUE),
  median_logp_spearman=median(logp_spearman_all,na.rm=TRUE),
  median_logp_pearson_retained_union=median(logp_pearson_retained_union,na.rm=TRUE),
  total_nominal_1=sum(nominal_edges_1),total_nominal_2=sum(nominal_edges_2),
  total_nominal_intersection=sum(nominal_intersection),total_nominal_union=sum(nominal_union),
  pooled_nominal_jaccard=if (sum(nominal_union)) {
    sum(nominal_intersection) / sum(nominal_union)
  } else {
    NA_real_
  }),by=covariate]
covariate_path <- file.path(
  base,
  "network_log10p_stability_by_covariate.tsv"
)
fwrite(bycov, covariate_path, sep = "\t")
