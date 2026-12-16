#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

default_results_root <- getwd()
results_root <- Sys.getenv(
  "PHENET_RESULTS_DIR",
  unset = default_results_root
)
base <- file.path(results_root, "stratified_similarity")
manifest_path <- file.path(base, "manifest.tsv")
manifest <- fread(manifest_path)
if (!all(file.exists(manifest$output))) {
  stop("Missing outputs: ", sum(!file.exists(manifest$output)))
}

result_tables <- lapply(manifest$output, fread)
results <- rbindlist(result_tables, fill = TRUE)
top10_path <- file.path(base, "selected_gene_groups.tsv")
top10 <- fread(top10_path)
results <- merge(results, top10[, .(
  rank, gene, annotation, overall_similarity_difference,
  overall_ci_lower, overall_ci_upper, overall_cohen_d
)], by = c("rank", "gene", "annotation"), all.x = TRUE)
results[, gene_group := sprintf("%d. %s %s", rank, gene,
  fifelse(annotation == "LoFDmis", "LoF+Dmis", annotation))]
results[, stratum_label := fcase(
  stratification == "sex" & stratum == "Female", "Female",
  stratification == "sex" & stratum == "Male", "Male",
  stratification == "age" & stratum == "At_or_below_median", "Age ≤59",
  stratification == "age" & stratum == "Above_median", "Age >59",
  stratification == "diagnosis_records" & stratum == "At_or_below_median", "Diagnosis records ≤14",
  stratification == "diagnosis_records" & stratum == "Above_median", "Diagnosis records >14",
  stratification == "hospital_episodes" & stratum == "At_or_below_median", "Hospital episodes ≤5",
  stratification == "hospital_episodes" & stratum == "Above_median", "Hospital episodes >5"
)]
setorder(results, rank, stratification, stratum)
result_path <- file.path(
  base,
  "top10_stratified_similarity_results.tsv"
)
fwrite(results, result_path, sep = "\t")

pair_summary <- results[, .(
  n_strata = .N,
  n_positive = sum(similarity_difference > 0),
  min_difference = min(similarity_difference),
  max_difference = max(similarity_difference),
  weighted_mean_difference = weighted.mean(similarity_difference,
                                             n_carrier_actual),
  max_abs_deviation_from_overall = max(abs(
    similarity_difference - overall_similarity_difference))
), by = .(rank, gene, annotation, stratification,
          overall_similarity_difference)]
pair_summary_path <- file.path(
  base,
  "top10_stratified_similarity_pair_summary.tsv"
)
fwrite(pair_summary, pair_summary_path, sep = "\t")

overall_summary <- pair_summary[, .(
  gene_groups = uniqueN(paste(gene, annotation)),
  stratified_comparisons = .N,
  comparisons_both_positive = sum(n_positive == 2L),
  comparisons_any_nonpositive = sum(n_positive < 2L),
  correlation_weighted_stratified_vs_overall = cor(
    weighted_mean_difference, overall_similarity_difference,
    method = "pearson")
)]
overall_summary_path <- file.path(
  base,
  "top10_stratified_similarity_overall_summary.tsv"
)
fwrite(overall_summary, overall_summary_path, sep = "\t")
