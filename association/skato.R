skato_phenotype_screen <- function(
  genotype,
  phenotype,
  covariates,
  min_carrier_cases = 3L
) {
  genotype[, dosage := as.numeric(dosage)]
  genotype <- genotype[dosage > 0]
  genotype <- genotype[
    ,
    .(dosage = sum(dosage)),
    by = .(sample_id, variant)
  ]
  phenotype <- unique(phenotype)
  covariates <- unique(
    covariates,
    by = "sample_id"
  )
  covariate_names <- c(
    "age",
    "sex",
    paste0("PC", 1:10)
  )
  complete_rows <- complete.cases(
    covariates[, ..covariate_names]
  )
  covariates <- covariates[complete_rows]
  sample_ids <- covariates$sample_id
  genotype <- genotype[sample_id %in% sample_ids]
  phenotype <- phenotype[sample_id %in% sample_ids]
  carrier_ids <- unique(genotype$sample_id)
  carrier_phenotypes <- phenotype[
    sample_id %in% carrier_ids
  ]
  candidate_phenotypes <- carrier_phenotypes[
    ,
    .(carrier_cases = data.table::uniqueN(sample_id)),
    by = phenotype
  ]
  candidate_phenotypes <- candidate_phenotypes[
    carrier_cases >= min_carrier_cases
  ]
  genotype_wide <- data.table::dcast(
    genotype,
    sample_id ~ variant,
    value.var = "dosage",
    fill = 0,
    fun.aggregate = sum
  )
  genotype_sample_ids <- genotype_wide$sample_id
  genotype_values <- genotype_wide[
    ,
    -"sample_id"
  ]
  carrier_matrix <- as.matrix(genotype_values)
  rownames(carrier_matrix) <- genotype_sample_ids
  storage.mode(carrier_matrix) <- "numeric"
  genotype_matrix <- matrix(
    0,
    nrow = length(sample_ids),
    ncol = ncol(carrier_matrix),
    dimnames = list(
      sample_ids,
      colnames(carrier_matrix)
    )
  )
  genotype_matrix[genotype_sample_ids, ] <-
    carrier_matrix
  covariate_frame <- as.data.frame(
    covariates[, ..covariate_names]
  )
  results <- vector(
    "list",
    nrow(candidate_phenotypes)
  )
  for (phenotype_index in seq_len(nrow(candidate_phenotypes))) {
    phenotype_code <- candidate_phenotypes$phenotype[
      phenotype_index
    ]
    case_ids <- phenotype[
      phenotype == phenotype_code,
      sample_id
    ]
    outcome <- as.integer(
      sample_ids %in% case_ids
    )
    null_model <- SKAT::SKAT_Null_Model(
      outcome ~ .,
      data = covariate_frame,
      out_type = "D"
    )
    test_result <- SKAT::SKATBinary_Robust(
      genotype_matrix,
      null_model,
      method = "SKATO"
    )
    results[[phenotype_index]] <- data.frame(
      phenotype = phenotype_code,
      p_skato = test_result$p.value,
      carrier_cases = candidate_phenotypes$carrier_cases[
        phenotype_index
      ],
      total_cases = sum(outcome)
    )
  }
  results <- data.table::rbindlist(results)
  results <- results[!is.na(p_skato)]
  bonferroni_cutoff <- 0.05 / nrow(results)
  results[, selected_for_network :=
    p_skato < bonferroni_cutoff]
  results[, bonferroni_cutoff :=
    bonferroni_cutoff]
  data.table::setorder(
    results,
    p_skato
  )
  results
}
