#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

default_results_root <- getwd()
results_root <- Sys.getenv(
  "PHENET_RESULTS_DIR",
  unset = default_results_root
)
base <- file.path(results_root, "participant_bootstrap")
manifest_path <- file.path(base, "chunk_manifest.tsv")
manifest <- fread(manifest_path)
missing <- manifest[!file.exists(output)]
if (nrow(missing)) {
  stop("Missing chunks: ", nrow(missing))
}
chunk_tables <- lapply(manifest$output, fread)
x <- rbindlist(chunk_tables, use.names = TRUE)

check <- x[, .(n_outer = .N, unique_outer = uniqueN(outer_index),
               min_outer = min(outer_index), max_outer = max(outer_index)),
           by = .(pair_id, gene, annotation, stratification)]
if (nrow(check) != 40L || any(check$n_outer != 5000L) ||
    any(check$unique_outer != 5000L) || any(check$min_outer != 1L) ||
    any(check$max_outer != 5000L)) stop("Completeness check failed")

boot_p <- function(v) {
  estimate <- mean(v)
  null <- v - estimate
  c(one_sided = (1 + sum(null >= estimate)) / (length(v) + 1),
    two_sided = (1 + sum(abs(null) >= abs(estimate))) / (length(v) + 1))
}
qci <- function(v) {
  unname(quantile(v, c(.025, .975), type = 8))
}

stratum_1 <- x[
  ,
  {
    ci <- qci(delta_1)
    p <- boot_p(delta_1)
    list(
      stratum = first(level_1), n_carrier = first(n_carrier_1),
      sample_size = first(sample_size), carrier_similarity = mean(carrier_1),
      noncarrier_similarity = mean(noncarrier_1), similarity_difference = mean(delta_1),
      ci_lower = ci[1], ci_upper = ci[2], p_one_sided = p[1], p_two_sided = p[2]
    )
  },
  by = .(pair_id, rank, chr, gene, annotation, stratification)
]
stratum_2 <- x[
  ,
  {
    ci <- qci(delta_2)
    p <- boot_p(delta_2)
    list(
      stratum = first(level_2), n_carrier = first(n_carrier_2),
      sample_size = first(sample_size), carrier_similarity = mean(carrier_2),
      noncarrier_similarity = mean(noncarrier_2), similarity_difference = mean(delta_2),
      ci_lower = ci[1], ci_upper = ci[2], p_one_sided = p[1], p_two_sided = p[2]
    )
  },
  by = .(pair_id, rank, chr, gene, annotation, stratification)
]
strata <- rbindlist(
  list(stratum_1, stratum_2),
  use.names = TRUE
)
strata[, ci_above_zero := ci_lower > 0]
setorder(strata, rank, stratification, stratum)

contrast <- x[
  ,
  {
    ci <- qci(contrast_2_minus_1)
    p <- boot_p(contrast_2_minus_1)
    list(
      level_1 = first(level_1), level_2 = first(level_2),
      n_carrier_1 = first(n_carrier_1), n_carrier_2 = first(n_carrier_2),
      sample_size = first(sample_size),
      difference_level_1 = mean(delta_1), difference_level_2 = mean(delta_2),
      contrast_level_2_minus_1 = mean(contrast_2_minus_1),
      contrast_ci_lower = ci[1], contrast_ci_upper = ci[2],
      contrast_p_one_sided = p[1], contrast_p_two_sided = p[2]
    )
  },
  by = .(pair_id, rank, chr, gene, annotation, stratification)
]
contrast[, contrast_p_fdr_bh := p.adjust(contrast_p_two_sided, method = "BH")]
contrast[, contrast_ci_excludes_zero := contrast_ci_lower > 0 | contrast_ci_upper < 0]
setorder(contrast, rank, stratification)

check_path <- file.path(base, "bootstrap_completeness.tsv")
strata_path <- file.path(
  base,
  "stratum_specific_similarity_difference.tsv"
)
contrast_path <- file.path(
  base,
  "strata_difference_of_differences.tsv"
)
fwrite(check, check_path, sep = "\t")
fwrite(strata, strata_path, sep = "\t")
fwrite(contrast, contrast_path, sep = "\t")
