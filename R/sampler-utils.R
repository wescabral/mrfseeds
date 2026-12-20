# Internal helpers shared by the Bayesian samplers `seedBayesian` and
# `seedBayesianCont`. None of these functions is exported.

# 0-based (row, column) coordinates of every pixel of an image with dimensions
# `dim`, in column-major order.
pixel_coords <- function(dim) {
  nrows <- dim[1]
  n     <- nrows * dim[2]
  list(x = (seq_len(n) - 1L) %% nrows,
       y = (seq_len(n) - 1L) %/% nrows)
}

# Euclidean distance from every pixel to a seed at 1-based position (sx, sy).
seed_dist_col <- function(pos_x, pos_y, sx, sy) {
  sqrt((pos_x - (sx - 1L))^2 + (pos_y - (sy - 1L))^2)
}

# Pixel-by-seed matrix of distances for the seed positions in `seed_pos`.
seed_dist_matrix <- function(seed_pos, pos_x, pos_y) {
  distMatrix <- matrix(0.0, nrow = length(pos_x), ncol = nrow(seed_pos))
  for (s in seq_len(nrow(seed_pos))) {
    distMatrix[, s] <- seed_dist_col(pos_x, pos_y, seed_pos[s, 1L], seed_pos[s, 2L])
  }
  distMatrix
}

# Integer matrix (one row per seed) with the positions of a list of seeds.
seed_position_matrix <- function(seeds) {
  matrix(
    as.integer(do.call(rbind, lapply(seeds, function(s) s$position))),
    nrow = length(seeds), ncol = 2L
  )
}

# Initial seed positions: for each entry of `seeds_info`, the k-means centroids
# (or the mean, for a single seed) of the pixels of matrix `z` with that color.
kmeans_seed_positions <- function(z, seeds_info) {
  all_seeds <- list()

  for (config in seeds_info) {
    color <- config$color
    n_seeds <- config$n_seeds

    color_coords <- which(z == color, arr.ind = TRUE)

    if (nrow(color_coords) < n_seeds) {
      stop(sprintf("Not enough color %d pixels (%d) for %d seeds. Need at least %d pixels.",
                   color, nrow(color_coords), n_seeds, n_seeds))
    }

    # Média pro caso de uma seed, kmeans pra mais de uma
    if (n_seeds == 1) {
      centroid <- colMeans(color_coords)
      centroids <- matrix(round(centroid, 0), nrow = 1)
    } else {
      kmeans_result <- kmeans(color_coords, centers = n_seeds, iter.max = 100)
      centroids <- round(kmeans_result$centers, 0)

      # Ordena as seeds
      distances_from_origin <- rowSums(centroids^2)
      centroid_order <- order(distances_from_origin)
      centroids <- centroids[centroid_order, ]
    }

    for (i in seq_len(n_seeds)) {
      all_seeds <- c(all_seeds, list(list(
        position = as.integer(centroids[i, ]),
        color = as.integer(color)
      )))
    }
  }

  return(all_seeds)
}

# Log prior densities of (alpha, beta, deltas): a vector with the alpha term,
# the beta term and the sum of the delta terms.
log_prior_terms <- function(par, nseeds, priors) {
  p <- priors
  c(dgamma(par[1], p$shape_alpha, p$rate_alpha, log = TRUE),
    dgamma(par[2], p$shape_beta,  p$rate_beta,  log = TRUE),
    sum(dgamma(par[seq(3L, 2L + nseeds)], p$shape_delta, p$rate_delta, log = TRUE)))
}

# Log pseudo-posterior of par = (alpha, beta, deltas) given the discrete field `z`.
seed_log_posterior <- function(par, z, ncolors, distMatrix, seedColors, priors) {
  nseeds <- ncol(distMatrix)

  lpl <- computeLogPL(
    z          = z,
    alpha      = par[1],
    beta       = par[2],
    ncolors    = ncolors,
    distMatrix = distMatrix,
    seedColors = seedColors,
    seedDeltas = par[seq(3L, 2L + nseeds)]
  )

  lp <- log_prior_terms(par, nseeds, priors)
  lpl + lp[1] + lp[2] + lp[3]
}

# Initial value of par = (alpha, beta, deltas): `init` if given, otherwise the
# maximum pseudo-likelihood estimate on `image`.
initial_seed_params <- function(init, image, seeds_info, ncolors, nseeds) {
  if (is.null(init)) {
    message("Initializing from maximum pseudo-likelihood estimate...")
    fitter <- seedModelFitter$new(
      image      = image,
      seeds_info = seeds_info,
      ncolors    = ncolors
    )
    est <- fitter$fit()$estimates
    est <- est[names(est) != "seeds"]
    c(est[["alpha"]],
      est[["beta"]],
      est[paste0("delta", seq_len(nseeds))])
  } else {
    c(init$alpha, init$beta, init$deltas)
  }
}

# One random-walk Metropolis-Hastings step for par = (alpha, beta, deltas).
# `log_post_fn(par)` evaluates the log posterior at the current seed positions.
mh_update_params <- function(par, log_post, step_size, log_post_fn) {
  par_prop <- par + rnorm(length(par), 0, step_size)
  lp_prop  <- log_post_fn(par_prop)

  if (log(runif(1L)) < lp_prop - log_post) {
    par      <- par_prop
    log_post <- lp_prop
  }
  list(par = par, log_post = log_post)
}

# One Metropolis-Hastings sweep over the seed positions (one random-walk
# proposal on the pixel grid per seed). Proposals outside the image or at
# distance <= min_dist from another seed have prior probability zero and are
# rejected. `log_post_fn(distMatrix)` evaluates the log posterior at the
# current parameter values.
mh_update_positions <- function(seed_pos, distMatrix, log_post, dim, min_dist,
                                pos_x, pos_y, log_post_fn) {
  nrows <- dim[1]
  ncols <- dim[2]

  for (s in seq_len(nrow(seed_pos))) {
    z        <- rnorm(2L)
    step     <- as.integer(sign(z) * ceiling(abs(z)))
    pos_prop <- seed_pos[s, ] + step

    # rejeitar propostas fora dos limites (prior uniforme sobre pixels)
    if (pos_prop[1L] < 1L || pos_prop[1L] > nrows ||
        pos_prop[2L] < 1L || pos_prop[2L] > ncols) next

    # rejeitar propostas a distância <= min_dist de outra seed
    # (prior uniforme restrita a configurações com seeds separadas)
    if (seed_too_close(pos_prop, seed_pos, s, min_dist)) next

    dist_col_prop        <- seed_dist_col(pos_x, pos_y, pos_prop[1L], pos_prop[2L])
    distMatrix_prop      <- distMatrix
    distMatrix_prop[, s] <- dist_col_prop
    lp_prop              <- log_post_fn(distMatrix_prop)

    if (log(runif(1L)) < lp_prop - log_post) {
      seed_pos[s, ]   <- pos_prop
      distMatrix[, s] <- dist_col_prop
      log_post        <- lp_prop
    }
  }
  list(seed_pos = seed_pos, distMatrix = distMatrix, log_post = log_post)
}

# Column names of the chain matrix. `ncolors` adds the noise parameters
# (mu1, ..., muK, sigma2) of the continuous sampler.
seed_chain_colnames <- function(nseeds, ncolors = NULL) {
  c(
    "alpha", "beta", paste0("delta", seq_len(nseeds)),
    as.vector(rbind(paste0("x_", seq_len(nseeds)),
                    paste0("y_", seq_len(nseeds)))),
    if (!is.null(ncolors)) c(paste0("mu", seq_len(ncolors)), "sigma2"),
    "log_pl"
  )
}

# Prints the configuration shared by both samplers. `extra_priors` are
# additional prior lines printed before the prior on the positions.
print_seed_sampler <- function(class_name, image, ncolors, seeds, priors,
                               extra_priors = character()) {
  nseeds <- length(seeds)
  dim    <- image$dim
  p      <- priors
  cat(sprintf("<%s>\n", class_name))
  cat(sprintf("  image   : %d x %d  (%d colors)\n", dim[1], dim[2], ncolors))
  cat(sprintf("  seeds   : %d  (posições são amostradas)\n", nseeds))
  for (i in seq_len(nseeds)) {
    s <- seeds[[i]]
    cat(sprintf("    [%d] posição inicial = (%d, %d),  color = %d\n",
                i, s$position[1], s$position[2], s$color))
  }
  cat("  priors  :\n")
  cat(sprintf("    alpha ~ Gamma(%.2f, %.2f)\n", p$shape_alpha, p$rate_alpha))
  cat(sprintf("    beta  ~ Gamma(%.2f, %.2f)\n", p$shape_beta,  p$rate_beta))
  cat(sprintf("    delta ~ Gamma(%.2f, %.2f)\n", p$shape_delta, p$rate_delta))
  for (line in extra_priors) cat(line, "\n", sep = "")
  if (is.null(p$min_dist)) {
    cat("    positions  ~ Uniform\n")
  } else {
    cat(sprintf("    positions  ~ Uniform, restricted to pairwise distances > %g\n",
                p$min_dist))
  }
}
