#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(CorBin)
  library(data.table)
})

parse_args <- function(x) {
  x <- sub("^--", "", x)
  z <- strsplit(x, "=", fixed = TRUE)
  values <- lapply(z, function(v) {
    paste(v[-1], collapse = "=")
  })
  keys <- vapply(z, `[[`, character(1), 1)
  setNames(values, keys)
}

argument_or_default <- function(value, default) {
  if (is.null(value)) {
    return(default)
  }
  value
}

command_arguments <- commandArgs(trailingOnly = TRUE)
a <- parse_args(command_arguments)
experiment <- argument_or_default(a$experiment, "original")
if (!experiment %in% c("original", "strict_null", "marginal_only", "correlation_only")) {
  stop("experiment must be original, strict_null, marginal_only, or correlation_only")
}
n_value <- argument_or_default(a$n, 10000)
n <- as.integer(n_value)
maf_value <- argument_or_default(a$maf, 0.01)
maf <- as.numeric(maf_value)
beta_value <- argument_or_default(a$beta, 0.5)
beta <- as.numeric(beta_value)
reference_p_value <- argument_or_default(a$reference_p, 0.05)
reference_p <- as.numeric(reference_p_value)
rho_carrier_value <- argument_or_default(a$rho_carrier, 0.4)
rho_carrier <- as.numeric(rho_carrier_value)
rho_noncarrier_value <- argument_or_default(a$rho_noncarrier, 0)
rho_noncarrier <- as.numeric(rho_noncarrier_value)
carrier_p_value <- argument_or_default(a$carrier_p, 0.10)
carrier_p <- as.numeric(carrier_p_value)
seed_value <- argument_or_default(a$seed, 20261027)
seed <- as.integer(seed_value)
output <- argument_or_default(a$output, "simulated_data.rds")
set.seed(seed, kind = "L'Ecuyer-CMRG")

generate_block <- function(nn, p, rho) {
  if (!nn) {
    empty_values <- integer()
    empty_matrix <- matrix(empty_values, 0, 20)
    return(empty_matrix)
  }
  probabilities <- rep(p, 20)
  x <- CorBin::cBern(
    nn,
    probabilities,
    rho,
    type = "exchange"
  )
  storage.mode(x) <- "integer"
  x
}
generate_two_blocks <- function(nn, p, rho) {
  first_block <- generate_block(nn, p, rho)
  second_block <- generate_block(nn, p, rho)
  x <- cbind(first_block, second_block)
  phenotype_numbers <- seq_len(40)
  phenotype_names <- paste0("phenotype_", phenotype_numbers)
  colnames(x) <- phenotype_names
  x
}

g <- rbinom(n, 2, maf)
is_carrier <- g > 0
sample_numbers <- seq_len(n)
sample_names <- sprintf("sim_%06d", sample_numbers)
phenotype_names <- paste0("phenotype_", 1:40)
matrix_names <- list(sample_names, phenotype_names)
x <- matrix(
  0L,
  n,
  40,
  dimnames = matrix_names
)
if (experiment == "original") {
  risk <- beta*g
  baseline_log_odds <- qlogis(reference_p)
  average_risk <- mean(risk)
  alpha <- baseline_log_odds - average_risk
  p <- plogis(alpha + risk)
  for (dose in 0:2) {
    ii <- which(g == dose)
    if (!length(ii)) {
      next
    }
    dose_count <- length(ii)
    dose_probability <- p[ii[1]]
    if (dose == 0) {
      dose_correlation <- rho_noncarrier
    } else {
      dose_correlation <- rho_carrier
    }
    x[ii, ] <- generate_two_blocks(
      dose_count,
      dose_probability,
      dose_correlation
    )
  }
} else if (experiment == "strict_null") {
  noncarrier_count <- sum(!is_carrier)
  carrier_count <- sum(is_carrier)
  x[!is_carrier, ] <- generate_two_blocks(
    noncarrier_count,
    reference_p,
    rho_noncarrier
  )
  x[is_carrier, ] <- generate_two_blocks(
    carrier_count,
    reference_p,
    rho_noncarrier
  )
} else if (experiment == "marginal_only") {
  noncarrier_count <- sum(!is_carrier)
  carrier_count <- sum(is_carrier)
  x[!is_carrier, ] <- generate_two_blocks(
    noncarrier_count,
    reference_p,
    0
  )
  x[is_carrier, ] <- generate_two_blocks(
    carrier_count,
    carrier_p,
    0
  )
} else {
  noncarrier_count <- sum(!is_carrier)
  carrier_count <- sum(is_carrier)
  x[!is_carrier, ] <- generate_two_blocks(
    noncarrier_count,
    reference_p,
    rho_noncarrier
  )
  x[is_carrier, ] <- generate_two_blocks(
    carrier_count,
    reference_p,
    rho_carrier
  )
}
carrier_count <- sum(is_carrier)
metadata <- list(
  experiment = experiment,
  n = n,
  maf = maf,
  beta = beta,
  reference_p = reference_p,
  carrier_p = carrier_p,
  rho_carrier = rho_carrier,
  rho_noncarrier = rho_noncarrier,
  seed = seed,
  n_carrier = carrier_count
)
output_dir <- dirname(output)
dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)
simulation_data <- list(
  genotype = g,
  carrier = is_carrier,
  phenotype = x,
  metadata = metadata
)
saveRDS(
  simulation_data,
  output,
  compress = "xz"
)
cat(
  "Saved",
  experiment,
  "simulation with",
  carrier_count,
  "carriers to",
  output,
  "\n"
)
