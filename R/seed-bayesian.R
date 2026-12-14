#' Bayesian Inference for Seed Models via Metropolis-Hastings
#'
#' An R6 class implementing Metropolis-Hastings MCMC sampling for Bayesian inference
#' on discrete image seed models. Samples both model parameters and seed positions.
#'
#' @details
#' The `seedBayesian` class implements:
#' - Metropolis-Hastings MCMC with alternating parameter and position updates
#' - K-means initialization of seed positions
#' - Prior specification for model parameters (alpha, beta, deltas)
#' - Efficiency through distance matrix pre-computation
#'
#' @examples
#' \dontrun{
#' # Define priors
#' priors <- list(
#'   shape_alpha = 2, rate_alpha = 2,
#'   shape_beta  = 2, rate_beta  = 2,
#'   shape_delta = 2, rate_delta = 2,
#'   min_dist = 5  # optional: seeds must be more than 5 pixels apart
#' )
#'
#' # Create Bayesian sampler
#' bayes <- seedBayesian$new(
#'   image = img,
#'   seeds_info = list(list(color = 1, n_seeds = 2)),
#'   ncolors = 2,
#'   priors = priors
#' )
#'
#' # Run MCMC
#' result <- bayes$run(n_iter = 5000, step_size = 0.1)
#' print(result)
#' }
#'
#' @export
seedBayesian <- R6Class(
  "seedBayesian",
  public = list(

    #' @description
    #' Initialize a Bayesian inference sampler for discrete images
    #'
    #' @param image An `imageData` object with discrete pixel values
    #' @param seeds_info A list of seed configuration objects with `color` and `n_seeds`
    #' @param ncolors Integer. The number of color categories
    #' @param priors A list with prior hyperparameters:
    #'   - `shape_alpha`, `rate_alpha`: Gamma priors for alpha
    #'   - `shape_beta`, `rate_beta`: Gamma priors for beta
    #'   - `shape_delta`, `rate_delta`: Gamma priors for deltas
    #'   - `min_dist`: optional. Minimum separation between seeds. The prior on
    #'     seed positions is uniform over the configurations in which every pair of
    #'     seeds is at Euclidean distance (in pixels) strictly greater than
    #'     `min_dist`; configurations with two seeds at distance `<= min_dist` have
    #'     prior probability zero. `NULL` (default) means no restriction.
    #'
    #' @return A seedBayesian object
    initialize = function(image, seeds_info, ncolors, priors) {
      private$.image      <- image
      private$.seeds_info <- seeds_info
      private$.seeds      <- self$seeds_kmeans(seeds_info)
      private$.ncolors    <- ncolors
      private$.priors     <- priors
      validate_min_dist(priors$min_dist)
      private$.seedColors <- as.integer(sapply(private$.seeds, function(s) s$color))

      coords           <- pixel_coords(image$dim)
      private$.pos_x   <- coords$x
      private$.pos_y   <- coords$y
      private$.zMatrix <- matrix(as.integer(image$matrix),
                                 nrow = image$dim[1], ncol = image$dim[2])
    },

    #' @description
    #' Initialize seed positions using k-means clustering
    #'
    #' @param seeds_info A list of seed configuration objects with `color` and `n_seeds`
    #'
    #' @return A list of initialized seed positions
    seeds_kmeans = function(seeds_info) {
      kmeans_seed_positions(private$.image$matrix, seeds_info)
    },

    #' @description
    #' Run MCMC sampling with alternating parameter and position updates
    #'
    #' @details
    #' Alternates between:
    #' - Metropolis-Hastings step for model parameters (alpha, beta, deltas)
    #' - Position updates for each seed (random walk on discrete grid)
    #'
    #' @param n_iter Integer. Number of MCMC iterations
    #' @param step_size Numeric. Standard deviation for parameter proposal distribution
    #' @param init A list with initial values: `alpha`, `beta`, `deltas`.
    #'   If NULL, initializes from maximum pseudo-likelihood estimate
    #'
    #' @return A `seedBayesianResult` object
    run = function(n_iter, step_size = 0.1, init = NULL) {
      nseeds     <- length(private$.seeds)
      n_par_cont <- 2L + nseeds
      n_pos_end  <- n_par_cont + 2L * nseeds
      n_total    <- n_pos_end + 1L  # +1 para a coluna log_pl
      p          <- private$.priors
      dim        <- private$.image$dim

      # inicializar parâmetros contínuos
      par <- initial_seed_params(init, private$.image, private$.seeds_info,
                                 private$.ncolors, nseeds)

      seed_pos <- seed_position_matrix(private$.seeds)
      min_dist <- p$min_dist
      check_seed_min_dist(seed_pos, min_dist)
      distMatrix <- seed_dist_matrix(seed_pos, private$.pos_x, private$.pos_y)

      log_post        <- private$log_posterior(par, distMatrix)
      kept            <- matrix(NA_real_, nrow = n_iter, ncol = n_total)
      update_interval <- max(1L, n_iter %/% 200L)
      pb              <- txtProgressBar(min = 0, max = n_iter, style = 3)

      for (i in seq_len(n_iter)) {

        # Passo A: parâmetros contínuos
        upd <- mh_update_params(par, log_post, step_size,
                                function(pr) private$log_posterior(pr, distMatrix))
        par      <- upd$par
        log_post <- upd$log_post

        # Passo B: posições das seeds
        upd <- mh_update_positions(seed_pos, distMatrix, log_post, dim, min_dist,
                                   private$.pos_x, private$.pos_y,
                                   function(dm) private$log_posterior(par, dm))
        seed_pos   <- upd$seed_pos
        distMatrix <- upd$distMatrix
        log_post   <- upd$log_post

        # registrar estado
        lp <- log_prior_terms(par, nseeds, p)
        kept[i, seq_len(n_par_cont)]             <- c(par[1L],
                                                      par[2L],
                                                      par[seq(3L, 2L + nseeds)])
        kept[i, seq(n_par_cont + 1L, n_pos_end)]  <- as.numeric(t(seed_pos))
        kept[i, n_total] <- log_post - (lp[1] + lp[2] + lp[3])

        if (i %% update_interval == 0L) setTxtProgressBar(pb, i)
      }
      close(pb)

      colnames(kept) <- seed_chain_colnames(nseeds)

      seedBayesianResult$new(
        chain = kept,
        seeds = private$.seeds,
        image = private$.image
      )
    },

    #' @description
    #' Print a summary of the sampler configuration
    #'
    #' @param ... Additional arguments (unused)
    #'
    #' @return Invisibly returns `self`
    print = function(...) {
      print_seed_sampler("seedBayesian", private$.image, private$.ncolors,
                         private$.seeds, private$.priors)
      invisible(self)
    }
  ),
  private = list(
    log_posterior = function(par, distMatrix) {
      seed_log_posterior(par, private$.zMatrix, private$.ncolors, distMatrix,
                         private$.seedColors, private$.priors)
    },
    .image      = NULL,
    .seeds_info = NULL,
    .seeds      = NULL,
    .ncolors    = NULL,
    .priors     = NULL,
    .zMatrix    = NULL,
    .seedColors = NULL,
    .pos_x      = NULL,
    .pos_y      = NULL
  )
)
