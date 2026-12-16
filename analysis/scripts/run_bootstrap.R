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
requested_task_id <- as.integer(args[[1L]])

data_dir <- Sys.getenv("PHENET_DATA_DIR")
default_results_root <- getwd()
results_root <- Sys.getenv(
  "PHENET_RESULTS_DIR",
  unset = default_results_root
)
if (!nzchar(data_dir)) {
  stop("Set PHENET_DATA_DIR")
}
base <- file.path(results_root, "participant_bootstrap")
source_base <- file.path(results_root, "stratified_similarity")
manifest_path <- file.path(base, "chunk_manifest.tsv")
m_all <- fread(manifest_path)
m <- m_all[m_all[["task_id"]] == requested_task_id]
if (nrow(m) != 1L) {
  stop("Invalid task id")
}

strata_path <- file.path(source_base, "participant_strata.tsv")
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
  carrier_all <- union(lof_carriers, dmis_carriers)
} else {
  carrier_all <- read_one(m$annotation)
}
phenotype_ids <- names(pheno_list)
carrier_all <- intersect(carrier_all, phenotype_ids)

stratum_col <- c(sex = "sex_stratum", age = "age_stratum",
  diagnosis_records = "diagnosis_stratum", hospital_episodes = "episode_stratum")[[m$stratification]]
make_pools <- function(level) {
  eligible <- strata[get(stratum_col) == level, sample_id]
  list(carrier = intersect(carrier_all, eligible),
       noncarrier = setdiff(eligible, carrier_all))
}
p1 <- make_pools(m$level_1)
p2 <- make_pools(m$level_2)
n_draw <- m$common_draw_n
stopifnot(length(p1$carrier) >= n_draw, length(p2$carrier) >= n_draw)

median_similarity <- function(ids, prefix) {
  sets <- pheno_list[ids]
  set_indices <- seq_along(sets)
  set_names <- sprintf("%s_%03d", prefix, set_indices)
  names(sets) <- set_names
  sim <- get_sim_grid(ontology, information_content = information_content,
    term_sim_method = "lin", term_sets = sets)
  upper_triangle <- upper.tri(sim)
  similarity_values <- sim[upper_triangle]
  median(similarity_values, na.rm = TRUE)
}
valid_seed <- function(global_outer, offset = 0) {
  base_seed <- as.double(m$seed)
  outer_value <- as.double(global_outer)
  offset_value <- as.double(offset)
  raw <- base_seed + outer_value * 1000003 + offset_value
  as.integer(raw %% 2147483646) + 1L
}
stratum_delta <- function(pool, global_outer, offset) {
  outer_seed <- valid_seed(global_outer, offset)
  set.seed(outer_seed)
  carrier_count <- length(pool$carrier)
  noncarrier_count <- length(pool$noncarrier)
  cp <- sample(pool$carrier, carrier_count, replace = TRUE)
  np <- sample(pool$noncarrier, noncarrier_count, replace = TRUE)
  cd <- numeric(m$inner_draws)
  nd <- numeric(m$inner_draws)
  for (j in seq_len(m$inner_draws)) {
    carrier_offset <- offset + j * 2L - 1L
    carrier_seed <- valid_seed(global_outer, carrier_offset)
    set.seed(carrier_seed)
    carrier_sample <- sample(cp, n_draw, replace = FALSE)
    cd[j] <- median_similarity(carrier_sample, "carrier")
    noncarrier_offset <- offset + j * 2L
    noncarrier_seed <- valid_seed(global_outer, noncarrier_offset)
    set.seed(noncarrier_seed)
    noncarrier_sample <- sample(np, n_draw, replace = FALSE)
    nd[j] <- median_similarity(noncarrier_sample, "noncarrier")
  }
  c(carrier = mean(cd), noncarrier = mean(nd), delta = mean(cd) - mean(nd))
}
one_outer <- function(b) {
  a <- stratum_delta(p1, b, 10000L)
  d <- stratum_delta(p2, b, 20000L)
  c(carrier_1 = unname(a["carrier"]), noncarrier_1 = unname(a["noncarrier"]),
    delta_1 = unname(a["delta"]), carrier_2 = unname(d["carrier"]),
    noncarrier_2 = unname(d["noncarrier"]), delta_2 = unname(d["delta"]),
    contrast_2_minus_1 = unname(d["delta"] - a["delta"]))
}
outer <- seq.int(m$outer_start, length.out = m$outer_count)
core_value <- Sys.getenv("SLURM_CPUS_PER_TASK", "1")
core_value <- as.integer(core_value)
cores <- max(1L, core_value)
if (.Platform$OS.type == "unix" && cores > 1L) {
  res <- mclapply(
    outer,
    one_outer,
    mc.cores = cores,
    mc.preschedule = TRUE
  )
} else {
  res <- lapply(outer, one_outer)
}
res <- do.call(rbind, res)
res <- as.data.table(res)
res[, `:=`(pair_id = m$pair_id, rank = m$rank, chr = m$chr, gene = m$gene,
  annotation = m$annotation, stratification = m$stratification,
  level_1 = m$level_1, level_2 = m$level_2, n_carrier_1 = length(p1$carrier),
  n_carrier_2 = length(p2$carrier), sample_size = n_draw,
  inner_draws = m$inner_draws, outer_index = outer)]
setcolorder(res, c("pair_id","rank","chr","gene","annotation","stratification",
  "level_1","level_2","n_carrier_1","n_carrier_2","sample_size","inner_draws",
  "outer_index", setdiff(names(res), c("pair_id","rank","chr","gene","annotation",
  "stratification","level_1","level_2","n_carrier_1","n_carrier_2","sample_size",
  "inner_draws","outer_index"))))
fwrite(res, m$output, sep = "\t")
