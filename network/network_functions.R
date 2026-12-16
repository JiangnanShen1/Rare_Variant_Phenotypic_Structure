pairwise_jaccard_distance <- function(individual_by_phenotype) {
  x <- as.matrix(individual_by_phenotype)
  x <- t(x)
  d <- suppressWarnings(
    vegan::vegdist(
      x,
      method = "jaccard",
      binary = TRUE
    )
  )
  d <- as.matrix(d)
  d[is.na(d)] <- 1
  d
}

mutual_knn_edges <- function(distance_matrix, k) {
  n <- nrow(distance_matrix)
  if (n < 2L) {
    empty_values <- integer()
    empty_edges <- matrix(empty_values, ncol = 2L)
    return(empty_edges)
  }
  k <- as.integer(k)
  k <- min(k, n - 1L)
  phenotype_indices <- seq_len(n)
  neighbors <- lapply(phenotype_indices, function(i) {
    candidates <- setdiff(phenotype_indices, i)
    ranked <- candidates[order(distance_matrix[i, candidates], na.last = NA)]
    head(ranked, k)
  })
  edges <- list()
  for (i in seq_len(n)) {
    for (j in neighbors[[i]]) {
      if (i < j && i %in% neighbors[[j]] && distance_matrix[i, j] < 1) {
        edge_index <- length(edges) + 1L
        edges[[edge_index]] <- c(i, j)
      }
    }
  }
  if (!length(edges)) {
    empty_values <- integer()
    empty_edges <- matrix(empty_values, ncol = 2L)
    return(empty_edges)
  }
  do.call(rbind, edges)
}

network_weight <- function(
  individual_by_phenotype,
  k,
  mu = 0.4,
  exclu = FALSE
) {
  if (!is.logical(exclu) || length(exclu) != 1L || is.na(exclu)) {
    stop("exclu must be TRUE or FALSE")
  }

  distance_matrix <- pairwise_jaccard_distance(individual_by_phenotype)
  phenotype_names <- colnames(individual_by_phenotype)
  edges <- mutual_knn_edges(distance_matrix, k)
  weight <- matrix(
    0,
    nrow = length(phenotype_names),
    ncol = length(phenotype_names),
    dimnames = list(phenotype_names, phenotype_names)
  )
  diag(weight) <- 1
  if (!nrow(edges)) {
    return(weight)
  }

  retained <- matrix(Inf, nrow(distance_matrix), ncol(distance_matrix))
  retained[edges] <- distance_matrix[edges]
  reverse_edges <- cbind(edges[, 2], edges[, 1])
  retained[reverse_edges] <- distance_matrix[reverse_edges]
  diag(retained) <- 0

  local_entries <- is.finite(retained)
  if (exclu) {
    diag(local_entries) <- FALSE
  }
  retained_rows <- nrow(retained)
  retained_indices <- seq_len(retained_rows)
  local_mean <- vapply(retained_indices, function(i) {
    values <- retained[i, local_entries[i, ]]
    if (length(values)) {
      mean(values)
    } else {
      0
    }
  }, numeric(1L))
  scale_matrix <- outer(local_mean, local_mean, function(x, y) {
    (x + y) / 3
  }) +
    retained / 3 + .Machine$double.eps
  finite <- is.finite(retained)
  weight[finite] <- exp(
    -(retained[finite]^2) /
      (2 * (mu * scale_matrix[finite])^2)
  )
  diag(weight) <- 1
  weight
}

make_binary_phenotype <- function(pheno_list, sample_ids, phenotype_names) {
  result <- matrix(
    0L,
    nrow = length(sample_ids),
    ncol = length(phenotype_names),
    dimnames = list(sample_ids, phenotype_names)
  )
  sample_pheno <- pheno_list[sample_ids]
  for (j in seq_along(phenotype_names)) {
    phenotype_present <- vapply(
      sample_pheno,
      function(x) {
        phenotype_names[[j]] %in% x
      },
      logical(1)
    )
    result[, j] <- as.integer(phenotype_present)
  }
  result
}
