#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

data_dir <- Sys.getenv("PHENET_DATA_DIR")
default_results_root <- getwd()
results_root <- Sys.getenv(
  "PHENET_RESULTS_DIR",
  unset = default_results_root
)
out_dir <- file.path(results_root, "covariate_balance")
carrier_dir <- file.path(data_dir, "carriers")
if (!nzchar(data_dir)) {
  stop("Set PHENET_DATA_DIR")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

count_path <- file.path(data_dir, "carrier_counts.tsv")
counts <- fread(count_path)
stopifnot(nrow(counts) == 359L)

targets <- rbindlist(list(
  counts[n_LoF >= 50, .(chr, gene, annotation = "LoF", expected_n = n_LoF)],
  counts[n_Dmis >= 50, .(chr, gene, annotation = "Dmis", expected_n = n_Dmis)],
  counts[n_LoFDmis >= 50, .(chr, gene, annotation = "LoFDmis",
                              expected_n = n_LoFDmis)]
))
stopifnot(
  targets[annotation == "LoF", .N] == 311L,
  targets[annotation == "Dmis", .N] == 319L,
  targets[annotation == "LoFDmis", .N] == 355L,
  nrow(targets) == 985L
)

cohort_path <- file.path(data_dir, "cohort.tsv")
cohort_types <- list(character = "sample_id")
cohort <- fread(cohort_path, colClasses = cohort_types)
cohort[, sex_numeric := fifelse(sex == "Male", 1,
                                fifelse(sex == "Female", 0, NA_real_))]

phenotype_path <- file.path(data_dir, "phenotype_list.RData")
loaded <- load(phenotype_path)
phenotype_object <- loaded[[1]]
pheno_list <- get(phenotype_object)
phenotype_counts <- lengths(pheno_list)
phenotype_counts <- phenotype_counts[cohort$sample_id]
cohort[, n_distinct_icd := as.numeric(phenotype_counts)]
rm(pheno_list)
gc()

diag_file <- file.path(data_dir, "diagnosis_records.tsv")
diag <- fread(diag_file, select = c("eid", "ins_index", "diag_icd10"),
              colClasses = list(character = c("eid", "ins_index", "diag_icd10")),
              na.strings = c("", "NA"))
diag <- diag[eid %chin% cohort$sample_id & !is.na(diag_icd10)]
diag_summary <- diag[, .(
  n_diagnosis_records = .N,
  n_hes_episodes_from_diag = uniqueN(ins_index, na.rm = TRUE)
), by = eid]
cohort[, `:=`(n_diagnosis_records = 0,
              n_hes_episodes = 0)]
cohort[diag_summary, on = .(sample_id = eid), `:=`(
  n_diagnosis_records = i.n_diagnosis_records,
  n_hes_episodes = i.n_hes_episodes_from_diag
)]
rm(diag, diag_summary)
gc()

smd_cont <- function(x1, x0) {
  v <- sqrt((var(x1, na.rm = TRUE) + var(x0, na.rm = TRUE)) / 2)
  if (!is.finite(v) || v == 0) {
    return(NA_real_)
  }
  (mean(x1, na.rm = TRUE) - mean(x0, na.rm = TRUE)) / v
}
smd_binary <- function(x1, x0) {
  p1 <- mean(x1, na.rm = TRUE)
  p0 <- mean(x0, na.rm = TRUE)
  v <- sqrt((p1 * (1 - p1) + p0 * (1 - p0)) / 2)
  if (!is.finite(v) || v == 0) {
    return(NA_real_)
  }
  (p1 - p0) / v
}
continuous_vars <- c("age", paste0("PC", 1:10), "n_distinct_icd",
                     "n_diagnosis_records", "n_hes_episodes")
result <- vector("list", nrow(targets))

for (ii in seq_len(nrow(targets))) {
  z <- targets[ii]
  f <- file.path(carrier_dir,
    sprintf("Carrier_chr%s_%s_%s.txt", z$chr, z$annotation, z$gene))
  if (file.exists(f)) {
    carrier_types <- list(character = "eid")
    carrier_data <- fread(f, colClasses = carrier_types)
    carrier_ids <- carrier_data[geno > 0, eid]
    carrier_ids <- unique(carrier_ids)
  } else if (z$annotation == "LoFDmis") {
    component_files <- file.path(carrier_dir, sprintf(
      "Carrier_chr%s_%s_%s.txt", z$chr, c("LoF", "Dmis"), z$gene
    ))
    if (!all(file.exists(component_files))) {
      stop("Missing combined-group component file for ", z$gene)
    }
    carrier_lists <- lapply(component_files, function(ff) {
      carrier_types <- list(character = "eid")
      q <- fread(ff, colClasses = carrier_types)
      q[geno > 0, eid]
    })
    carrier_ids <- unlist(carrier_lists, use.names = FALSE)
    carrier_ids <- unique(carrier_ids)
  } else {
    stop("Missing carrier file: ", f)
  }
  carrier <- cohort$sample_id %chin% carrier_ids

  smds <- vapply(continuous_vars, function(v)
    smd_cont(cohort[[v]][carrier], cohort[[v]][!carrier]), numeric(1))
  result[[ii]] <- data.table(
    gene = z$gene,
    chr = z$chr,
    annotation = z$annotation,
    n_carrier = sum(carrier),
    n_noncarrier = sum(!carrier),
    age_smd = smds[["age"]],
    sex_smd = smd_binary(cohort$sex_numeric[carrier], cohort$sex_numeric[!carrier]),
    pc_max_abs_smd = max(abs(smds[paste0("PC", 1:10)]), na.rm = TRUE),
    pc_mean_abs_smd = mean(abs(smds[paste0("PC", 1:10)]), na.rm = TRUE),
    distinct_icd_smd = smds[["n_distinct_icd"]],
    diagnosis_records_smd = smds[["n_diagnosis_records"]],
    hes_episodes_smd = smds[["n_hes_episodes"]]
  )
}

ans <- rbindlist(result)
balance_path <- file.path(
  out_dir,
  "all_985_carrier_group_covariate_balance.tsv"
)
fwrite(ans, balance_path, sep = "\t")

smd_vars <- c("age_smd", "sex_smd", "pc_max_abs_smd", "distinct_icd_smd",
              "diagnosis_records_smd", "hes_episodes_smd")
summary <- rbindlist(lapply(smd_vars, function(v) {
  a <- abs(ans[[v]])
  data.table(
    variable = v,
    n_groups = sum(!is.na(a)),
    median_abs = median(a, na.rm = TRUE),
    q90_abs = quantile(a, .90, na.rm = TRUE),
    q95_abs = quantile(a, .95, na.rm = TRUE),
    max_abs = max(a, na.rm = TRUE),
    n_abs_ge_0_1 = sum(a >= .1, na.rm = TRUE),
    pct_abs_lt_0_1 = 100 * mean(a < .1, na.rm = TRUE),
    n_abs_ge_0_2 = sum(a >= .2, na.rm = TRUE),
    pct_abs_lt_0_2 = 100 * mean(a < .2, na.rm = TRUE)
  )
}))
summary_path <- file.path(
  out_dir,
  "all_985_carrier_group_balance_summary.tsv"
)
fwrite(summary, summary_path, sep = "\t")

by_annotation <- rbindlist(lapply(smd_vars, function(v) {
  ans[, {
    a <- abs(get(v))
    .(n_groups = sum(!is.na(a)), median_abs = median(a, na.rm = TRUE),
      q95_abs = quantile(a, .95, na.rm = TRUE),
      pct_abs_lt_0_1 = 100 * mean(a < .1, na.rm = TRUE))
  }, by = annotation][, variable := v]
}), use.names = TRUE, fill = TRUE)
setcolorder(by_annotation, c("variable", "annotation", "n_groups", "median_abs",
                             "q95_abs", "pct_abs_lt_0_1"))
annotation_path <- file.path(
  out_dir,
  "all_985_carrier_group_balance_by_annotation.tsv"
)
fwrite(by_annotation, annotation_path, sep = "\t")
