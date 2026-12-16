#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(vegan)
})

parse_args <- function(arguments) {
  arguments <- sub("^--", "", arguments)
  split_arguments <- strsplit(arguments, "=", fixed = TRUE)
  values <- lapply(split_arguments, function(value) {
    paste(value[-1], collapse = "=")
  })
  keys <- vapply(
    split_arguments,
    `[[`,
    character(1),
    1
  )
  setNames(values, keys)
}

parse_bool <- function(value, name, default = FALSE) {
  if (is.null(value)) {
    return(default)
  }
  value <- trimws(value)
  value <- tolower(value)
  valid_values <- c("true", "false")
  if (length(value) != 1L || !value %in% valid_values) {
    stop("--", name, " must be TRUE or FALSE")
  }
  identical(value, "true")
}

argument_or_default <- function(value, default) {
  if (is.null(value)) {
    return(default)
  }
  value
}

command_arguments <- commandArgs(trailingOnly = TRUE)
arguments <- parse_args(command_arguments)
required_arguments <- c(
  "carrier",
  "phenotype",
  "selected",
  "output"
)
missing_arguments <- setdiff(
  required_arguments,
  names(arguments)
)
if (length(missing_arguments)) {
  missing_text <- paste(missing_arguments, collapse = ", ")
  stop("Missing: ", missing_text)
}

k_value <- argument_or_default(arguments$k, 15)
k <- as.integer(k_value)
iteration_value <- argument_or_default(arguments$iterations, 1000)
iterations <- as.integer(iteration_value)
seed_value <- argument_or_default(arguments$seed, 20261006)
seed <- as.integer(seed_value)
mu_value <- argument_or_default(arguments$mu, 0.4)
mu <- as.numeric(mu_value)
exclu <- parse_bool(arguments$exclu, "exclu")

full_command_arguments <- commandArgs()
script_argument <- grep(
  "^--file=",
  full_command_arguments,
  value = TRUE
)
script_path <- sub(
  "^--file=",
  "",
  script_argument[1]
)
script_path <- normalizePath(script_path)
script_dir <- dirname(script_path)
function_path <- file.path(
  script_dir,
  "network_functions.R"
)
source(function_path)

phenotype_columns <- c("sample_id", "phenotype")
phenotype_column_types <- list(character = phenotype_columns)

carrier <- fread(
  arguments$carrier,
  colClasses = phenotype_column_types
)
carrier <- unique(carrier)

phenotype <- fread(
  arguments$phenotype,
  colClasses = phenotype_column_types
)

selected_table <- fread(
  arguments$selected,
  header = FALSE
)
selected_phenotypes <- selected_table[[1]]

sample_ids <- c(
  carrier$sample_id,
  phenotype$sample_id
)
sample_ids <- unique(sample_ids)

phenotype <- phenotype[
  phenotype %in% selected_phenotypes,
  .(sample_id, phenotype)
]
phenotype <- unique(phenotype)
phenotype[, value := 1L]

phenotype_wide <- dcast(
  phenotype,
  sample_id ~ phenotype,
  value.var = "value",
  fill = 0L
)
sample_table <- data.table(sample_id = sample_ids)
phenotype_wide <- merge(
  sample_table,
  phenotype_wide,
  by = "sample_id",
  all.x = TRUE
)

phenotype_names <- setdiff(
  names(phenotype_wide),
  "sample_id"
)
for (phenotype_name in phenotype_names) {
  missing_rows <- which(
    is.na(phenotype_wide[[phenotype_name]])
  )
  set(
    phenotype_wide,
    missing_rows,
    phenotype_name,
    0L
  )
}

phenotype_values <- phenotype_wide[, -"sample_id"]
phenotype_matrix <- as.matrix(phenotype_values)
rownames(phenotype_matrix) <- phenotype_wide$sample_id

carrier_ids <- unique(carrier$sample_id)
carrier_ids <- intersect(
  carrier_ids,
  rownames(phenotype_matrix)
)
carrier_matrix <- phenotype_matrix[
  carrier_ids,
  ,
  drop = FALSE
]

phenotype_count <- ncol(phenotype_matrix)
carrier_count <- nrow(carrier_matrix)
if (phenotype_count < 2L || carrier_count < 3L) {
  stop("Need >=2 phenotypes and >=3 carriers")
}

reference_weight <- network_weight(
  phenotype_matrix,
  k = k,
  mu = mu,
  exclu = exclu
)
carrier_weight <- network_weight(
  carrier_matrix,
  k = k,
  mu = mu,
  exclu = exclu
)

upper_triangle <- upper.tri(reference_weight)
edge_indices <- which(
  upper_triangle,
  arr.ind = TRUE
)
edge_count <- nrow(edge_indices)
bootstrap_counts <- integer(edge_count)

set.seed(seed)
for (iteration in seq_len(iterations)) {
  sampled_rows <- sample.int(
    carrier_count,
    carrier_count,
    replace = TRUE
  )
  sampled_carriers <- carrier_matrix[
    sampled_rows,
    ,
    drop = FALSE
  ]
  bootstrap_weight <- network_weight(
    sampled_carriers,
    k = k,
    mu = mu,
    exclu = exclu
  )
  bootstrap_comparison <- bootstrap_weight[edge_indices] <=
    reference_weight[edge_indices]
  bootstrap_counts <- bootstrap_counts +
    as.integer(bootstrap_comparison)
}

pheno1 <- rownames(reference_weight)[edge_indices[, 1]]
pheno2 <- colnames(reference_weight)[edge_indices[, 2]]
weight_carrier <- carrier_weight[edge_indices]
weight_reference <- reference_weight[edge_indices]
delta_weight <- weight_carrier - weight_reference
p_edge <- (bootstrap_counts + 1) / (iterations + 1)

output <- data.table(
  pheno1 = pheno1,
  pheno2 = pheno2,
  weight_carrier = weight_carrier,
  weight_reference = weight_reference,
  delta_weight = delta_weight,
  p_edge = p_edge,
  k = k,
  iterations = iterations,
  seed = seed
)
setorder(output, p_edge, -delta_weight)

output_dir <- dirname(arguments$output)
dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)
fwrite(
  output,
  arguments$output,
  sep = "\t"
)
