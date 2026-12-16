#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

parse_args <- function(x) {
  x <- sub("^--", "", x)
  z <- strsplit(x, "=", fixed = TRUE)
  values <- lapply(z, function(v) {
    paste(v[-1], collapse = "=")
  })
  keys <- vapply(z, `[[`, character(1), 1)
  setNames(values, keys)
}

command_arguments <- commandArgs(trailingOnly = TRUE)
a <- parse_args(command_arguments)
req <- c("carrier", "phenotype", "mapping", "output")
argument_names <- names(a)
miss <- setdiff(req, argument_names)

if (length(miss)) {
  missing_text <- paste(miss, collapse = ", ")
  stop("Missing: ", missing_text)
}

carrier_types <- list(character = "sample_id")
carrier <- fread(
  a$carrier,
  colClasses = carrier_types
)
phenotype_columns <- c("sample_id", "phenotype")
phenotype_types <- list(character = phenotype_columns)
phen <- fread(
  a$phenotype,
  colClasses = phenotype_types
)
phen <- unique(phen)
mapping_columns <- c("leaf", "node")
mapping_types <- list(character = mapping_columns)
map <- fread(
  a$mapping,
  colClasses = mapping_types
)

ids <- c(carrier$sample_id, phen$sample_id)
ids <- unique(ids)
N <- length(ids)
carrier_ids <- unique(carrier$sample_id)
n <- length(carrier_ids)

expanded <- merge(
  phen,
  map,
  by.x = "phenotype",
  by.y = "leaf",
  allow.cartesian = TRUE
)
expanded <- expanded[, .(sample_id, node)]
expanded <- unique(expanded)

all_counts <- expanded[
  ,
  .(population_count = uniqueN(sample_id)),
  by = node
]
car_counts <- expanded[
  sample_id %in% carrier_ids,
  .(carrier_count = uniqueN(sample_id)),
  by = node
]

z <- merge(all_counts, car_counts, by = "node", all.x = TRUE)
z[is.na(carrier_count), carrier_count := 0L]

fisher_p_value <- function(m, r) {
  contingency_values <- c(
    r,
    n - r,
    m - r,
    (N - n) - (m - r)
  )
  contingency_table <- matrix(
    contingency_values,
    2
  )
  fisher.test(
    contingency_table,
    alternative = "greater"
  )$p.value
}

z[
  ,
  p_value := mapply(
    fisher_p_value,
    population_count,
    carrier_count
  )
]
bonferroni_p <- p.adjust(z$p_value, "bonferroni")
bh_q <- p.adjust(z$p_value, "BH")
z[, cohort_n := N]
z[, n_carrier := n]
z[, p_bonf := bonferroni_p]
z[, q_bh := bh_q]

setorder(z, p_value)
output_dir <- dirname(a$output)
dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)
fwrite(z, a$output, sep = "\t")
