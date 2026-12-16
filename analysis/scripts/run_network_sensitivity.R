#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(vegan)
})
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L) {
  stop("Usage: task_id")
}
requested <- as.integer(args[[1]])
data_dir <- Sys.getenv("PHENET_DATA_DIR")
default_results_root <- getwd()
results_root <- Sys.getenv(
  "PHENET_RESULTS_DIR",
  unset = default_results_root
)
release_dir <- Sys.getenv("PHENET_RELEASE_DIR")
if (!all(nzchar(c(data_dir, release_dir)))) {
  stop("Set PHENET_DATA_DIR and PHENET_RELEASE_DIR")
}
base <- file.path(results_root, "network_sensitivity")
manifest_path <- file.path(base, "manifest.tsv")
mm <- fread(manifest_path)
m <- mm[mm[["task_id"]]==requested]
if(nrow(m)!=1L) {
  stop("Invalid task")
}
function_path <- file.path(
  release_dir,
  "network",
  "network_functions.R"
)
source(function_path)
phenotype_path <- file.path(data_dir, "phenotype_list.RData")
loaded <- load(phenotype_path)
phenotype_object <- loaded[[1]]
pheno_list <- get(phenotype_object)
sel <- fread(m$skat_output)
sel <- sel[!is.na(p_skato)]
selection_threshold <- 0.05 / nrow(sel)
nodes <- sel[p_skato < selection_threshold, pheno]
nodes <- unique(nodes)
if(length(nodes)!=m$n_selected_nodes) {
  stop("Selected-node count mismatch")
}
carrier_name <- sprintf(
  "Carrier_chr%s_%s_%s.txt",
  m$chr,
  m$annotation,
  m$gene
)
carrier_file <- file.path(data_dir, "carriers", carrier_name)
carrier_types <- list(character = "eid")
carrier_data <- fread(
  carrier_file,
  colClasses = carrier_types
)
carriers <- carrier_data[geno > 0, eid]
carriers <- unique(carriers)
one <- function(cohort_file, label) {
  cohort_types <- list(character = "sample_id")
  cohort <- fread(
    cohort_file,
    colClasses = cohort_types
  )
  phenotype_ids <- names(pheno_list)
  ids <- intersect(cohort$sample_id, phenotype_ids)
  carrier_ids <- intersect(carriers, ids)
  mat <- make_binary_phenotype(pheno_list, ids, nodes)
  carrier_mat <- mat[carrier_ids, , drop = FALSE]
  wc <- network_weight(carrier_mat, k = 15, mu = .4)
  wr <- network_weight(mat, k = 15, mu = .4)
  upper_triangle <- upper.tri(wr)
  ij <- which(upper_triangle, arr.ind = TRUE)
  pheno1 <- rownames(wr)[ij[, 1]]
  pheno2 <- colnames(wr)[ij[, 2]]
  weight_carrier <- wc[ij]
  weight_reference <- wr[ij]
  delta_weight <- weight_carrier - weight_reference
  retained_carrier <- weight_carrier > 0
  retained_reference <- weight_reference > 0
  n_sample <- length(ids)
  n_carrier <- length(carrier_ids)
  n_nodes <- length(nodes)
  data.table(
    condition = label,
    pheno1 = pheno1,
    pheno2 = pheno2,
    weight_carrier = weight_carrier,
    weight_reference = weight_reference,
    delta_weight = delta_weight,
    retained_carrier = retained_carrier,
    retained_reference = retained_reference,
    n_sample = n_sample,
    n_carrier = n_carrier,
    n_nodes = n_nodes
  )
}
a <- one(m$cohort_1,m$condition_1)
b <- one(m$cohort_2,m$condition_2)
merge_columns <- c("pheno1", "pheno2")
suffixes <- c("_1", "_2")
out <- merge(
  a,
  b,
  by = merge_columns,
  suffixes = suffixes,
  all = TRUE
)
out[,`:=`(rank=m$rank,chr=m$chr,gene=m$gene,annotation=m$annotation,covariate=m$covariate,
          condition_1=m$condition_1,condition_2=m$condition_2)]
leading_columns <- c(
  "rank",
  "chr",
  "gene",
  "annotation",
  "covariate",
  "condition_1",
  "condition_2",
  "pheno1",
  "pheno2"
)
remaining_columns <- setdiff(names(out), leading_columns)
column_order <- c(leading_columns, remaining_columns)
setcolorder(out, column_order)
fwrite(out,m$output,sep="\t")
