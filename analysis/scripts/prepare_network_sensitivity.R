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
source_base <- file.path(results_root, "stratified_similarity")
base <- file.path(results_root, "network_sensitivity")
cohort_dir <- file.path(base, "cohorts")
result_dir <- file.path(base, "results")
log_dir <- file.path(base, "logs")
dir.create(cohort_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

cohort_path <- file.path(source_base, "participant_strata.tsv")
cohort_types <- list(character = "sample_id")
cohort <- fread(cohort_path, colClasses = cohort_types)
cohort_count <- nrow(cohort)
n_drop <- floor(.20 * cohort_count)
write_ids <- function(ids, label) {
  file_name <- paste0(label, ".tsv")
  f <- file.path(cohort_dir, file_name)
  id_table <- data.table(sample_id = ids)
  fwrite(id_table, f, sep = "\t")
  f
}
cohorts <- list()
for (v in c("age", "diagnosis_records", "hospital_episodes")) {
  o <- order(cohort[[v]], cohort$sample_id, na.last = NA)
  bottom <- o[seq_len(n_drop)]
  top <- tail(o, n_drop)
  top_label <- paste0(v, "__drop_top20")
  bottom_label <- paste0(v, "__drop_bottom20")
  top_ids <- cohort$sample_id[-top]
  bottom_ids <- cohort$sample_id[-bottom]
  cohorts[[top_label]] <- write_ids(top_ids, top_label)
  cohorts[[bottom_label]] <- write_ids(bottom_ids, bottom_label)
}
cohorts[["sex__female_only"]] <- write_ids(cohort[sex == "Female", sample_id], "sex__female_only")
cohorts[["sex__male_only"]] <- write_ids(cohort[sex == "Male", sample_id], "sex__male_only")

top_path <- file.path(source_base, "selected_gene_groups.tsv")
top <- fread(top_path)
top <- top[annotation != "LoFDmis"]
selection_file <- file.path(data_dir, "network_selection_summary.tsv")
selection <- fread(selection_file)
groups <- merge(top[,.(rank,chr,gene,annotation)],
                selection[,.(gene,annotation,n_selected_nodes,n_edge_tests,skat_output)],
                by=c("gene","annotation"), all.x=TRUE)
if (anyNA(groups$n_selected_nodes)) {
  stop("Missing network selection information")
}
setorder(groups, rank)
group_path <- file.path(base, "network_groups.tsv")
fwrite(groups, group_path, sep="\t")

defs <- data.table(
  covariate=c("sex","age","diagnosis_records","hospital_episodes"),
  condition_1=c("female_only","drop_bottom20","drop_bottom20","drop_bottom20"),
  condition_2=c("male_only","drop_top20","drop_top20","drop_top20"))
manifest <- groups[, .(covariate=defs$covariate,
  condition_1=defs$condition_1, condition_2=defs$condition_2),
  by=.(rank,chr,gene,annotation,n_selected_nodes,n_edge_tests,skat_output)]
manifest[, task_id := .I]
manifest[, cohort_1 := unlist(cohorts[paste(covariate,condition_1,sep="__")])]
manifest[, cohort_2 := unlist(cohorts[paste(covariate,condition_2,sep="__")])]
manifest[, output_name := sprintf(
  "%02d_%s_%s_%s.tsv",
  rank,
  gene,
  annotation,
  covariate
)]
manifest[, output := file.path(result_dir, output_name)]
manifest[, output_name := NULL]
manifest_path <- file.path(base, "manifest.tsv")
fwrite(manifest, manifest_path, sep = "\t")
