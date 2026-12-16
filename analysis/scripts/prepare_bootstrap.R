#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

default_results_root <- getwd()
results_root <- Sys.getenv(
  "PHENET_RESULTS_DIR",
  unset = default_results_root
)
base <- file.path(results_root, "participant_bootstrap")
source_base <- file.path(results_root, "stratified_similarity")
chunk_dir <- file.path(base, "chunks")
log_dir <- file.path(base, "logs")
dir.create(chunk_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

top10_path <- file.path(source_base, "selected_gene_groups.tsv")
top10 <- fread(top10_path)
counts_path <- file.path(source_base, "carrier_counts_by_stratum.tsv")
counts <- fread(counts_path)
merge_columns <- c("rank", "gene", "annotation")
pairs <- merge(
  top10,
  counts,
  by = merge_columns,
  all = FALSE
)
setorder(pairs, rank, stratification)
pairs[, pair_id := .I]
pairs[, `:=`(outer_bootstrap_iterations = 5000L, inner_draws = 50L,
             seed = 20261103L + pair_id * 100000L)]
pair_manifest_path <- file.path(base, "pair_manifest.tsv")
fwrite(pairs, pair_manifest_path, sep = "\t")

chunks <- pairs[, .(chunk = 1:10, outer_start = seq(1L, 4501L, 500L)),
                by = .(pair_id, rank, chr, gene, annotation, stratification,
                       level_1, carrier_1, level_2, carrier_2, common_draw_n,
                       inner_draws, seed)]
chunks[, outer_count := 500L]
chunks[, task_id := .I]
chunks[, output_name := sprintf(
  "%03d_%02d_%s_%s_%s_chunk%02d.tsv",
  pair_id,
  rank,
  gene,
  annotation,
  stratification,
  chunk
)]
chunks[, output := file.path(chunk_dir, output_name)]
chunks[, output_name := NULL]
chunk_manifest_path <- file.path(base, "chunk_manifest.tsv")
fwrite(chunks, chunk_manifest_path, sep = "\t")
