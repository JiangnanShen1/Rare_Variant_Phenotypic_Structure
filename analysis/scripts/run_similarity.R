#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ontologyIndex)
  library(ontologySimilarity)
  library(parallel)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: task_id")
}
requested_task_id <- as.integer(args[[1]])

data_dir <- Sys.getenv("PHENET_DATA_DIR")
default_results_root <- getwd()
results_root <- Sys.getenv(
  "PHENET_RESULTS_DIR",
  unset = default_results_root
)
if (!nzchar(data_dir)) {
  stop("Set PHENET_DATA_DIR")
}
run_dir <- file.path(results_root, "stratified_similarity")
manifest_path <- file.path(run_dir, "manifest.tsv")
manifest <- fread(manifest_path)
m <- manifest[manifest[["task_id"]] == requested_task_id]
if (nrow(m) != 1L) {
  stop("Invalid task id")
}

strata_path <- file.path(run_dir, "participant_strata.tsv")
strata_types <- list(character = "sample_id")
strata <- fread(strata_path, colClasses = strata_types)
phenotype_path <- file.path(data_dir, "phenotype_list.RData")
loaded <- load(phenotype_path)
phenotype_object <- loaded[[1L]]
pheno_list <- get(phenotype_object)
pheno_list <- pheno_list[strata$sample_id]
ontology_path <- file.path(data_dir, "icd_ontology.RData")
ontology_object <- load(ontology_path)
ontology_name <- ontology_object[[1L]]
ontology <- get(ontology_name)
information_path <- file.path(data_dir, "information_content.RData")
ic_object <- load(information_path)
information_name <- ic_object[[1L]]
information_content <- get(information_name)

carrier_dir <- file.path(data_dir, "carriers")
read_one <- function(a) {
  carrier_name <- sprintf(
    "Carrier_chr%s_%s_%s.txt",
    m$chr,
    a,
    m$gene
  )
  carrier_path <- file.path(carrier_dir, carrier_name)
  carrier_types <- list(character = "eid")
  z <- fread(carrier_path, colClasses = carrier_types)
  carrier_ids <- z[geno > 0, eid]
  unique(carrier_ids)
}
if (m$annotation == "LoFDmis") {
  lof_carriers <- read_one("LoF")
  dmis_carriers <- read_one("Dmis")
  carrier_ids <- union(lof_carriers, dmis_carriers)
} else {
  carrier_ids <- read_one(m$annotation)
}

col <- c(sex = "sex_stratum", age = "age_stratum",
         diagnosis_records = "diagnosis_stratum",
         hospital_episodes = "episode_stratum")[[m$stratification]]
eligible <- strata[get(col) == m$stratum, sample_id]
carrier_ids <- intersect(carrier_ids, eligible)
noncarrier_ids <- setdiff(eligible, carrier_ids)
n_draw <- m$sample_size_per_group
if (length(carrier_ids) < n_draw || length(noncarrier_ids) < n_draw) {
  stop("Insufficient stratum participants")
}

median_off_diagonal <- function(ids) {
  sets <- pheno_list[ids]
  set_indices <- seq_along(sets)
  set_names <- sprintf("person_%03d", set_indices)
  names(sets) <- set_names
  sim <- get_sim_grid(ontology, information_content = information_content,
                      term_sim_method = "lin", term_sets = sets)
  upper_triangle <- upper.tri(sim)
  similarity_values <- sim[upper_triangle]
  median(similarity_values, na.rm = TRUE)
}

one_iteration <- function(b) {
  set.seed(m$seed + b)
  carrier_sample <- sample(
    carrier_ids,
    n_draw,
    replace = FALSE
  )
  noncarrier_sample <- sample(
    noncarrier_ids,
    n_draw,
    replace = FALSE
  )
  cm <- median_off_diagonal(carrier_sample)
  nm <- median_off_diagonal(noncarrier_sample)
  c(carrier = cm, noncarrier = nm, difference = cm - nm)
}

core_value <- Sys.getenv("SLURM_CPUS_PER_TASK", "1")
core_value <- as.integer(core_value)
n_cores <- max(1L, core_value)
iteration_indices <- seq_len(m$iterations)
if (.Platform$OS.type == "unix" && n_cores > 1L) {
  res <- mclapply(
    iteration_indices,
    one_iteration,
    mc.cores = min(n_cores, m$iterations),
    mc.preschedule = TRUE
  )
} else {
  res <- lapply(iteration_indices, one_iteration)
}
res <- do.call(rbind, res)

manifest_names <- names(m)
manifest_columns <- setdiff(manifest_names, "output")
manifest_values <- m[, manifest_columns, with = FALSE]
lower_quantile <- quantile(
  res[, "difference"],
  .025,
  type = 8
)
upper_quantile <- quantile(
  res[, "difference"],
  .975,
  type = 8
)
summary_values <- data.table(
  n_carrier_actual = length(carrier_ids),
  n_noncarrier_actual = length(noncarrier_ids),
  carrier_median_similarity = mean(res[, "carrier"]),
  noncarrier_median_similarity = mean(res[, "noncarrier"]),
  similarity_difference = mean(res[, "difference"]),
  resampling_ci_lower = unname(lower_quantile),
  resampling_ci_upper = unname(upper_quantile)
)
ans <- cbind(manifest_values, summary_values)
fwrite(ans, m$output, sep = "\t")
