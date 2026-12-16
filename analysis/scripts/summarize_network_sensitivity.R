#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
default_results_root <- getwd()
results_root <- Sys.getenv(
  "PHENET_RESULTS_DIR",
  unset = default_results_root
)
base <- file.path(results_root, "network_sensitivity")
manifest_path <- file.path(base, "manifest.tsv")
m <- fread(manifest_path)
if(any(!file.exists(m$output))) {
  stop("Missing outputs")
}
safe_cor <- function(x,y,method="pearson") {
  ok <- is.finite(x)&is.finite(y)
  if(sum(ok)<3L || sd(x[ok])==0 || sd(y[ok])==0) {
    return(NA_real_)
  }
  cor(x[ok],y[ok],method=method)
}
one <- function(f) {
  x <- fread(f)
  cu <- x$retained_carrier_1 | x$retained_carrier_2
  cc <- x$retained_carrier_1 & x$retained_carrier_2
  ru <- x$retained_reference_1 | x$retained_reference_2
  rc <- x$retained_reference_1 & x$retained_reference_2
  carrier_edge_jaccard <- if (sum(cu)) {
    sum(cc) / sum(cu)
  } else {
    NA_real_
  }
  reference_edge_jaccard <- if (sum(ru)) {
    sum(rc) / sum(ru)
  } else {
    NA_real_
  }
  data.table(
    rank=x$rank[1],gene=x$gene[1],annotation=x$annotation[1],covariate=x$covariate[1],
    condition_1=x$condition_1[1],condition_2=x$condition_2[1],
    n_sample_1=x$n_sample_1[1],n_sample_2=x$n_sample_2[1],
    n_carrier_1=x$n_carrier_1[1],n_carrier_2=x$n_carrier_2[1],n_nodes=x$n_nodes_1[1],n_edges=nrow(x),
    carrier_pearson_all=safe_cor(x$weight_carrier_1,x$weight_carrier_2),
    carrier_spearman_all=safe_cor(x$weight_carrier_1,x$weight_carrier_2,"spearman"),
    carrier_edges_1=sum(x$retained_carrier_1),carrier_edges_2=sum(x$retained_carrier_2),
    carrier_edge_intersection=sum(cc),carrier_edge_union=sum(cu),
    carrier_edge_jaccard=carrier_edge_jaccard,
    carrier_pearson_union=safe_cor(x$weight_carrier_1[cu],x$weight_carrier_2[cu]),
    carrier_spearman_union=safe_cor(x$weight_carrier_1[cu],x$weight_carrier_2[cu],"spearman"),
    carrier_pearson_common=safe_cor(x$weight_carrier_1[cc],x$weight_carrier_2[cc]),
    carrier_spearman_common=safe_cor(x$weight_carrier_1[cc],x$weight_carrier_2[cc],"spearman"),
    reference_pearson_all=safe_cor(x$weight_reference_1,x$weight_reference_2),
    reference_spearman_all=safe_cor(x$weight_reference_1,x$weight_reference_2,"spearman"),
    reference_edge_jaccard=reference_edge_jaccard,
    reference_pearson_union=safe_cor(x$weight_reference_1[ru],x$weight_reference_2[ru]),
    delta_pearson_all=safe_cor(x$delta_weight_1,x$delta_weight_2),
    delta_spearman_all=safe_cor(x$delta_weight_1,x$delta_weight_2,"spearman"))
}
result_tables <- lapply(m$output, one)
z <- rbindlist(result_tables, fill = TRUE)
setorder(z,rank,covariate)
summary_path <- file.path(
  base,
  "network_edge_stability_summary.tsv"
)
fwrite(z, summary_path, sep = "\t")
overall <- z[,.(n_groups=.N,
  median_carrier_pearson_all=median(carrier_pearson_all,na.rm=TRUE),
  median_carrier_spearman_all=median(carrier_spearman_all,na.rm=TRUE),
  median_carrier_edge_jaccard=median(carrier_edge_jaccard,na.rm=TRUE),
  median_carrier_pearson_union=median(carrier_pearson_union,na.rm=TRUE),
  median_reference_pearson_all=median(reference_pearson_all,na.rm=TRUE),
  median_reference_edge_jaccard=median(reference_edge_jaccard,na.rm=TRUE),
  median_delta_pearson_all=median(delta_pearson_all,na.rm=TRUE)),by=covariate]
covariate_path <- file.path(
  base,
  "network_edge_stability_by_covariate.tsv"
)
fwrite(overall, covariate_path, sep = "\t")
