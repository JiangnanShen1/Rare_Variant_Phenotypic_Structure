#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

data_dir <- Sys.getenv("PHENET_DATA_DIR")
default_results_root <- getwd()
results_root <- Sys.getenv(
  "PHENET_RESULTS_DIR",
  unset = default_results_root
)
if (!nzchar(data_dir)) {
  stop("Set PHENET_DATA_DIR")
}
out <- file.path(results_root, "stratified_similarity")
result_dir <- file.path(out, "results")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

similarity_path <- file.path(data_dir, "similarity_results.tsv")
similarity <- fread(similarity_path)
top10 <- similarity[order(-cohen_d_descriptive)][1:10,
  .(rank = .I, chr, gene, annotation, n_carrier,
    overall_similarity_difference = carrier_minus_noncarrier_difference,
    overall_ci_lower = participant_bootstrap_ci_lower,
    overall_ci_upper = participant_bootstrap_ci_upper,
    overall_cohen_d = cohen_d_descriptive)]
top10_path <- file.path(out, "selected_gene_groups.tsv")
fwrite(top10, top10_path, sep = "\t")

cohort_path <- file.path(data_dir, "cohort.tsv")
cohort_types <- list(character = "sample_id")
cohort <- fread(cohort_path, colClasses = cohort_types)
cohort <- cohort[, .(sample_id, age, sex)]

diagnosis_path <- file.path(data_dir, "diagnosis_records.tsv")
diagnosis_columns <- c("eid", "ins_index", "diag_icd10")
diagnosis_types <- list(character = diagnosis_columns)
diag <- fread(
  diagnosis_path,
  select = c("eid", "ins_index", "diag_icd10"),
  colClasses = diagnosis_types,
  na.strings = c("", "NA"))
diag <- diag[eid %chin% cohort$sample_id & !is.na(diag_icd10)]
burden <- diag[, .(
  diagnosis_records = .N,
  hospital_episodes = uniqueN(ins_index, na.rm = TRUE)
), by = eid]
cohort[, `:=`(diagnosis_records = 0L, hospital_episodes = 0L)]
cohort[burden, on = .(sample_id = eid), `:=`(
  diagnosis_records = i.diagnosis_records,
  hospital_episodes = i.hospital_episodes
)]
rm(diag, burden)
gc()

age_median <- median(cohort$age, na.rm = TRUE)
diagnosis_median <- median(cohort$diagnosis_records, na.rm = TRUE)
episode_median <- median(cohort$hospital_episodes, na.rm = TRUE)

cohort[, sex_stratum := fifelse(sex == "Male", "Male",
                         fifelse(sex == "Female", "Female", NA_character_))]
cohort[, age_stratum := fifelse(age <= age_median,
                                "At_or_below_median", "Above_median")]
cohort[, diagnosis_stratum := fifelse(diagnosis_records <= diagnosis_median,
                                      "At_or_below_median", "Above_median")]
cohort[, episode_stratum := fifelse(hospital_episodes <= episode_median,
                                    "At_or_below_median", "Above_median")]

strata_path <- file.path(out, "participant_strata.tsv")
fwrite(cohort, strata_path, sep = "\t")
median_table <- data.table(
  variable = c("age", "diagnosis_records", "hospital_episodes"),
  cohort_median = c(age_median, diagnosis_median, episode_median)
)
median_path <- file.path(out, "cohort_medians.tsv")
fwrite(median_table, median_path, sep = "\t")

carrier_dir <- file.path(data_dir, "carriers")
read_carriers <- function(chr, gene, annotation) {
  read_one <- function(a) {
    carrier_name <- sprintf(
      "Carrier_chr%s_%s_%s.txt",
      chr,
      a,
      gene
    )
    carrier_path <- file.path(carrier_dir, carrier_name)
    carrier_types <- list(character = "eid")
    z <- fread(carrier_path, colClasses = carrier_types)
    carrier_ids <- z[geno > 0, eid]
    unique(carrier_ids)
  }
  if (annotation == "LoFDmis") {
    lof_carriers <- read_one("LoF")
    dmis_carriers <- read_one("Dmis")
    union(lof_carriers, dmis_carriers)
  } else {
    read_one(annotation)
  }
}

definitions <- list(
  sex = c("Female", "Male"),
  age = c("At_or_below_median", "Above_median"),
  diagnosis_records = c("At_or_below_median", "Above_median"),
  hospital_episodes = c("At_or_below_median", "Above_median")
)
stratum_col <- c(
  sex = "sex_stratum", age = "age_stratum",
  diagnosis_records = "diagnosis_stratum",
  hospital_episodes = "episode_stratum"
)

manifest <- list()
counts <- list()
task <- 0L
for (i in seq_len(nrow(top10))) {
  z <- top10[i]
  carrier_ids <- read_carriers(z$chr, z$gene, z$annotation)
  carrier_ids <- intersect(carrier_ids, cohort$sample_id)
  carrier <- cohort$sample_id %chin% carrier_ids
  for (v in names(definitions)) {
    levs <- definitions[[v]]
    cc <- vapply(levs, function(l)
      sum(carrier & cohort[[stratum_col[[v]]]] == l, na.rm = TRUE), integer(1))
    nc <- vapply(levs, function(l)
      sum(!carrier & cohort[[stratum_col[[v]]]] == l, na.rm = TRUE), integer(1))
    draw_n <- min(50L, cc)
    for (j in seq_along(levs)) {
      task <- task + 1L
      level <- levs[[j]]
      result_name <- sprintf(
        "%02d_%s_%s_%s_%s.tsv",
        z$rank,
        z$gene,
        z$annotation,
        v,
        level
      )
      result <- file.path(result_dir, result_name)
      manifest[[task]] <- data.table(
        task_id = task, rank = z$rank, chr = z$chr, gene = z$gene,
        annotation = z$annotation, stratification = v,
        stratum = level, n_carrier_stratum = cc[[j]],
        n_noncarrier_stratum = nc[[j]], sample_size_per_group = draw_n,
        iterations = 5000L,
        seed = 20261103L + task * 1000L,
        output = result
      )
    }
    count_index <- length(counts) + 1L
    counts[[count_index]] <- data.table(
      rank = z$rank, gene = z$gene, annotation = z$annotation,
      stratification = v, level_1 = levs[[1]], carrier_1 = cc[[1]],
      level_2 = levs[[2]], carrier_2 = cc[[2]], common_draw_n = draw_n
    )
  }
}

manifest <- rbindlist(manifest)
if (any(manifest$sample_size_per_group < 3L)) {
  stop("At least one stratification has fewer than three carriers")
}
manifest_path <- file.path(out, "manifest.tsv")
fwrite(manifest, manifest_path, sep = "\t")
count_table <- rbindlist(counts)
count_path <- file.path(out, "carrier_counts_by_stratum.tsv")
fwrite(count_table, count_path, sep = "\t")
