median_phenotypic_similarity <- function(
  sample_ids,
  phenotype_sets,
  ontology,
  information_content,
  method = "lin"
) {
  selected_sets <- phenotype_sets[sample_ids]
  names(selected_sets) <- sprintf(
    "participant_%05d",
    seq_along(selected_sets)
  )
  similarity <- ontologySimilarity::get_sim_grid(
    ontology,
    information_content = information_content,
    term_sim_method = method,
    term_sets = selected_sets
  )
  upper_triangle <- upper.tri(similarity)
  similarity_values <- similarity[upper_triangle]
  median(
    similarity_values,
    na.rm = TRUE
  )
}

similarity_point_estimate <- function(
  carrier_ids,
  noncarrier_ids,
  phenotype_sets,
  ontology,
  information_content,
  iterations = 5000L,
  sample_size = 50L,
  method = "lin",
  seed = 20261006L
) {
  carrier_similarity <- numeric(iterations)
  noncarrier_similarity <- numeric(iterations)
  for (iteration in seq_len(iterations)) {
    set.seed(seed + iteration)
    sampled_carriers <- sample(
      carrier_ids,
      sample_size,
      replace = FALSE
    )
    sampled_noncarriers <- sample(
      noncarrier_ids,
      sample_size,
      replace = FALSE
    )
    carrier_similarity[iteration] <- median_phenotypic_similarity(
      sampled_carriers,
      phenotype_sets,
      ontology,
      information_content,
      method
    )
    noncarrier_similarity[iteration] <- median_phenotypic_similarity(
      sampled_noncarriers,
      phenotype_sets,
      ontology,
      information_content,
      method
    )
  }
  carrier_mean <- mean(carrier_similarity)
  noncarrier_mean <- mean(noncarrier_similarity)
  similarity_difference <- carrier_mean - noncarrier_mean
  carrier_variance <- var(carrier_similarity)
  noncarrier_variance <- var(noncarrier_similarity)
  pooled_variance <- (iterations - 1L) * carrier_variance
  pooled_variance <- pooled_variance +
    (iterations - 1L) * noncarrier_variance
  pooled_variance <- pooled_variance /
    (2L * iterations - 2L)
  pooled_standard_deviation <- sqrt(pooled_variance)
  cohen_d <- similarity_difference /
    pooled_standard_deviation
  data.frame(
    carrier_median_similarity = carrier_mean,
    noncarrier_median_similarity = noncarrier_mean,
    carrier_minus_noncarrier_difference = similarity_difference,
    cohen_d_descriptive = cohen_d
  )
}

participant_bootstrap <- function(
  carrier_ids,
  noncarrier_ids,
  phenotype_sets,
  ontology,
  information_content,
  bootstrap_iterations = 5000L,
  inner_draws = 50L,
  sample_size = 50L,
  method = "lin",
  seed = 20261006L
) {
  bootstrap_difference <- numeric(bootstrap_iterations)
  bootstrap_carrier <- numeric(bootstrap_iterations)
  bootstrap_noncarrier <- numeric(bootstrap_iterations)
  for (bootstrap_index in seq_len(bootstrap_iterations)) {
    bootstrap_seed <- as.double(seed)
    bootstrap_seed <- bootstrap_seed +
      as.double(bootstrap_index) * 1000003
    bootstrap_seed <- bootstrap_seed %% 2147483646
    set.seed(as.integer(bootstrap_seed) + 1L)
    carrier_pool <- sample(
      carrier_ids,
      length(carrier_ids),
      replace = TRUE
    )
    noncarrier_pool <- sample(
      noncarrier_ids,
      length(noncarrier_ids),
      replace = TRUE
    )
    carrier_inner <- numeric(inner_draws)
    noncarrier_inner <- numeric(inner_draws)
    for (inner_index in seq_len(inner_draws)) {
      carrier_inner_seed <- bootstrap_seed +
        inner_index * 2L - 1L
      carrier_inner_seed <- carrier_inner_seed %%
        2147483646
      set.seed(as.integer(carrier_inner_seed) + 1L)
      sampled_carriers <- sample(
        carrier_pool,
        sample_size,
        replace = FALSE
      )
      carrier_inner[inner_index] <- median_phenotypic_similarity(
        sampled_carriers,
        phenotype_sets,
        ontology,
        information_content,
        method
      )
      noncarrier_inner_seed <- bootstrap_seed +
        inner_index * 2L
      noncarrier_inner_seed <- noncarrier_inner_seed %%
        2147483646
      set.seed(as.integer(noncarrier_inner_seed) + 1L)
      sampled_noncarriers <- sample(
        noncarrier_pool,
        sample_size,
        replace = FALSE
      )
      noncarrier_inner[inner_index] <- median_phenotypic_similarity(
        sampled_noncarriers,
        phenotype_sets,
        ontology,
        information_content,
        method
      )
    }
    bootstrap_carrier[bootstrap_index] <- mean(carrier_inner)
    bootstrap_noncarrier[bootstrap_index] <- mean(noncarrier_inner)
    bootstrap_difference[bootstrap_index] <-
      bootstrap_carrier[bootstrap_index] -
      bootstrap_noncarrier[bootstrap_index]
  }
  observed_difference <- mean(bootstrap_difference)
  centered_difference <- bootstrap_difference -
    observed_difference
  confidence_interval <- quantile(
    bootstrap_difference,
    c(0.025, 0.975),
    type = 8
  )
  p_one_sided <- (
    1 + sum(centered_difference >= observed_difference)
  ) / (bootstrap_iterations + 1)
  p_two_sided <- (
    1 + sum(
      abs(centered_difference) >=
        abs(observed_difference)
    )
  ) / (bootstrap_iterations + 1)
  data.frame(
    bootstrap_carrier_similarity = mean(bootstrap_carrier),
    bootstrap_noncarrier_similarity = mean(bootstrap_noncarrier),
    bootstrap_similarity_difference = observed_difference,
    participant_bootstrap_ci_lower = unname(confidence_interval[1]),
    participant_bootstrap_ci_upper = unname(confidence_interval[2]),
    participant_bootstrap_p_one_sided = p_one_sided,
    participant_bootstrap_p_two_sided = p_two_sided
  )
}

phenotypic_similarity <- function(
  carrier_ids,
  phenotype_sets,
  ontology,
  information_content,
  iterations = 5000L,
  sample_size = 50L,
  bootstrap_iterations = 5000L,
  inner_draws = 50L,
  method = "lin",
  seed = 20261006L
) {
  carrier_ids <- intersect(
    carrier_ids,
    names(phenotype_sets)
  )
  noncarrier_ids <- setdiff(
    names(phenotype_sets),
    carrier_ids
  )
  if (length(carrier_ids) < sample_size) {
    stop("Fewer carriers than sample_size")
  }
  if (length(noncarrier_ids) < sample_size) {
    stop("Fewer noncarriers than sample_size")
  }
  point_estimate <- similarity_point_estimate(
    carrier_ids,
    noncarrier_ids,
    phenotype_sets,
    ontology,
    information_content,
    iterations,
    sample_size,
    method,
    seed
  )
  bootstrap_estimate <- participant_bootstrap(
    carrier_ids,
    noncarrier_ids,
    phenotype_sets,
    ontology,
    information_content,
    bootstrap_iterations,
    inner_draws,
    sample_size,
    method,
    seed
  )
  cbind(
    point_estimate,
    bootstrap_estimate
  )
}
