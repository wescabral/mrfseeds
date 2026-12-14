#' Bayesian Inference for Continuous Image Seed Models
#'
#' An R6 class implementing Metropolis-Hastings MCMC for Bayesian inference
#' on continuous image seed models with latent discrete segmentation.
#'
#' @details
#' The `seedBayesianCont` class extends the discrete model to handle:
#' - Continuous observed image data
#' - Latent discrete segmentation (Z)
#' - Noise parameters (mus and sigma2) for each class
#' - Gibbs updates for the latent segmentation
#'
#' @examples
#' \dontrun{
#' # Define priors
#' priors <- list(
#'   shape_alpha = 2, rate_alpha = 2,
#'   shape_beta  = 2, rate_beta  = 2,
#'   shape_delta = 2, rate_delta = 2,
#'   min_dist = 5,       # optional: seeds must be more than 5 pixels apart
#'   m = 0, tau = 0.01,  # Normal priors for mus
#'   a = 1, b = 1        # Inverse-Gamma priors for sigma2
#' )
#'
#' # Create Bayesian sampler for continuous image
#' bayes <- seedBayesianCont$new(
#'   image = img_cont,
#'   seeds_info = list(list(color = 1, n_seeds = 2)),
#'   ncolors = 2,
#'   priors = priors
#' )
#'
#' # Run MCMC
#' result <- bayes$run(n_iter = 5000, step_size = 0.1)
#' }
#'
#' @export
seedBayesianCont <- R6Class(
  "seedBayesianCont",
  public = list(

    #' @description
    #' Initialize a Bayesian inference sampler for continuous images
    #'
    #' @param image An `imageData` object with continuous pixel values
    #' @param seeds_info A list of seed configuration objects with `color` and `n_seeds`
    #' @param ncolors Integer. The number of color/class categories
    #' @param priors A list with prior hyperparameters:
    #'   - `shape_alpha`, `rate_alpha`: Gamma priors for alpha
    #'   - `shape_beta`, `rate_beta`: Gamma priors for beta
    #'   - `shape_delta`, `rate_delta`: Gamma priors for deltas
    #'   - `m`, `tau`: Normal prior for the class means
    #'   - `a`, `b`: Inverse-Gamma prior for the class variances
    #'   - `min_dist`: optional. Minimum separation between seeds. The prior on
    #'     seed positions is uniform over the configurations in which every pair of
    #'     seeds is at Euclidean distance (in pixels) strictly greater than
    #'     `min_dist`; configurations with two seeds at distance `<= min_dist` have
    #'     prior probability zero. `NULL` (default) means no restriction.
    #'
    #' @return A seedBayesianCont object
    initialize = function(image, seeds_info, ncolors, priors) {
      private$.image      <- image
      private$.seeds_info  <- seeds_info
      private$.seeds       <- NULL
      private$.ncolors    <- ncolors
      private$.priors     <- priors
      validate_min_dist(priors$min_dist)
      private$.seedColors  <- NULL
      private$.zMatrix     <- NULL
      private$.mus         <- NULL
      private$.sigma2      <- NULL

      nrows <- image$dim[1]
      ncols <- image$dim[2]
      coords         <- pixel_coords(image$dim)
      private$.pos_x <- coords$x
      private$.pos_y <- coords$y
      p <- private$.priors
      alpha_init <- p$shape_alpha / p$rate_alpha
      beta_init  <- p$shape_beta  / p$rate_beta

      img_values <- as.numeric(private$.image$matrix)
      km1d <- kmeans(img_values, centers = ncolors, iter.max = 100)
      centers_ord <- order(km1d$centers)
      mus_0 <- as.numeric(km1d$centers[centers_ord])

      cl <- km1d$cluster
      resid    <- img_values - mus_0[match(cl, centers_ord)]
      sigma2_0 <- var(resid)
      Z0 <- matrix(cl, nrow = nrows, ncol = ncols)

      private$.zMatrix <- Z0

      private$.zMatrix <- private$update_Z(
        Y = private$.image$matrix,
        Z = private$.zMatrix,
        alpha = alpha_init,
        beta = beta_init,
        deltas = NULL,
        seeds = NULL,
        mus = mus_0,
        sigmas = rep(sqrt(sigma2_0), private$.ncolors)
      )

      private$.mus <- mus_0
      private$.sigma2 <- sigma2_0
      private$ensure_seeds_computed()
    },

    #' @description
    #' Initialize seed positions using k-means clustering on latent segmentation
    #'
    #' @param seeds_info A list of seed configuration objects with `color` and `n_seeds`
    #'
    #' @return A list of initialized seed positions
    seeds_kmeans = function(seeds_info) {
      z_source <- if (!is.null(private$.zMatrix)) private$.zMatrix else private$.image$matrix
      kmeans_seed_positions(z_source, seeds_info)
    },

    #' @description
    #' Plot the latent discrete segmentation
    #'
    #' @return A ggplot2 object with the latent segmentation matrix
    plotZ = function(){
      imageData$new(private$.zMatrix, continuous = FALSE)$plot() + ggplot2::coord_fixed()
    },

    #' @description
    #' Run MCMC sampling with alternating parameter, position, and latent updates
    #'
    #' @details
    #' Alternates between:
    #' - Metropolis-Hastings step for model parameters and seed positions
    #' - Gibbs update for latent segmentation Z
    #' - Gibbs updates for noise parameters (mus and sigma2)
    #'
    #' @param n_iter Integer. Number of MCMC iterations
    #' @param step_size Numeric. Standard deviation for parameter proposal distribution
    #' @param init A list with initial values: `alpha`, `beta`, `deltas`.
    #'   If NULL, initializes from maximum pseudo-likelihood estimate
    #'
    #' @return A `seedBayesianResult` object
    run = function(n_iter, step_size = 0.1, init = NULL) {
      nseeds      <- length(private$.seeds)
      ncolors     <- private$.ncolors
      n_par_cont  <- 2L + nseeds
      n_pos_end   <- n_par_cont + 2L * nseeds
      n_noise_end <- n_pos_end + ncolors + 1L  # mus + sigma
      n_total     <- n_noise_end + 1L  # +1 para a coluna log_pl
      p           <- private$.priors
      dim         <- private$.image$dim

      # inicializar parâmetros contínuos (PL ajustada na segmentação latente)
      par <- initial_seed_params(init, private$.zMatrix, private$.seeds_info,
                                 private$.ncolors, nseeds)

      seed_pos <- seed_position_matrix(private$.seeds)
      min_dist <- p$min_dist
      check_seed_min_dist(seed_pos, min_dist)
      distMatrix <- seed_dist_matrix(seed_pos, private$.pos_x, private$.pos_y)

      log_post        <- private$log_posterior(par, distMatrix)
      kept            <- matrix(NA_real_, nrow = n_iter, ncol = n_total)
      update_interval <- max(1L, n_iter %/% 200L)

      # contagem das classes de Z por pixel, em blocos de iterações, para obter a
      # moda a posteriori de cada pixel com qualquer burn-in (arredondado ao bloco)
      z_block_size <- ceiling(n_iter / min(20L, n_iter))
      z_counts     <- array(0L, dim = c(dim, ncolors, ceiling(n_iter / z_block_size)))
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
        kept[i, seq(n_pos_end + 1L, n_noise_end)] <- c(private$.mus, private$.sigma2)
        kept[i, n_total] <- log_post - (lp[1] + lp[2] + lp[3])

        # Z usado nesta iteração entra na contagem do seu bloco
        b <- (i - 1L) %/% z_block_size + 1L
        for (k in seq_len(ncolors)) {
          z_counts[, , k, b] <- z_counts[, , k, b] + (private$.zMatrix == (k - 1L))
        }

        # Atualizar Z, mus e sigma2 ao final de cada passo, MENOS na última iteração
        if (i < n_iter) {
          seeds_updated <- data.frame(
            x = seed_pos[, 1L],
            y = seed_pos[, 2L],
            cor = sapply(private$.seeds, function(s) s$color)
          )

          # Atualizar Z
          private$.zMatrix <- private$update_Z(
            Y = private$.image$matrix,
            Z = private$.zMatrix,
            alpha = par[1L],
            beta = par[2L],
            deltas = par[seq(3L, 2L + nseeds)],
            seeds = seeds_updated,
            mus = private$.mus,
            sigmas = rep(sqrt(private$.sigma2), private$.ncolors)
          )

          # Atualizar mus e sigma2
          noise_params <- private$update_noise_params(
            Y = private$.image$matrix,
            Z = private$.zMatrix,
            mus = private$.mus,
            sigma2 = private$.sigma2,
            priors = p
          )
          private$.mus <- noise_params$mus
          private$.sigma2 <- noise_params$sigma2

          log_post <- private$log_posterior(par, distMatrix)
        }

        if (i %% update_interval == 0L) setTxtProgressBar(pb, i)
      }
      close(pb)

      colnames(kept) <- seed_chain_colnames(nseeds, ncolors)

      seedBayesianResult$new(
        chain            = kept,
        seeds            = private$.seeds,
        image            = imageData$new(private$.zMatrix),
        ncolors          = ncolors,
        image_continuous = private$.image,
        z_counts         = list(counts = z_counts, block_size = z_block_size)
      )
    },

    #' @description
    #' Print a summary of the continuous image sampler configuration
    #'
    #' @param ... Additional arguments (unused)
    #'
    #' @return Invisibly returns `self`
    print = function(...) {
      p <- private$.priors
      print_seed_sampler(
        "seedBayesianCont", private$.image, private$.ncolors,
        private$.seeds, p,
        extra_priors = c(
          sprintf("    mu    ~ Normal(m = %.2f, tau = %.4f)  (comum a todas as classes)", p$m, p$tau),
          sprintf("    sigma2 ~ InvGamma(%.2f, %.2f)  (comum a todas as classes)", p$a, p$b)
        )
      )
      invisible(self)
    }
  ),
  private = list(
    update_Z = function(Y, Z = NULL, alpha, beta, deltas = NULL, seeds = NULL,
                        mus, sigmas) { # sigmas: desvio-padrão (não variância), usado no dnorm do Gibbs
      n1 <- nrow(Y)
      n2 <- ncol(Y)
      K <- length(mus)
      if(is.null(Z)) Z <- matrix(sample(0:(K-1), n1*n2, replace = TRUE), nrow = n1, ncol = n2)
      if(is.null(deltas)) deltas <- 0.0
      if(is.null(seeds)) seeds <- list(list(position = c(1,1), color = 0))

      if(is.data.frame(seeds)){
        seeds_pos <- as.matrix(seeds[,1:2], drop = FALSE)
        seed_colors <- as.vector(seeds[,3])
      } else {
        seeds_pos <- lapply(seeds, \(x) x[["position"]]) |> simplify2array() |> t()
        seed_colors <- sapply(seeds, \(x) x[["color"]])
      }

      conditionalGibbsSampler(Y, Z, alpha, beta, K, seeds = seeds_pos, seedColors = seed_colors, seedDeltas = deltas, mus = mus, sigmas = sigmas, steps = 1)
    },

    update_noise_params = function(Y, Z, mus, sigma2, priors) {
      n_colors <- length(mus)

      new_mus  <- mus
      total_n  <- 0L
      total_ss <- 0.0

      for(k in 1:n_colors) {
        y_k <- Y[Z == (k-1)]
        n_k <- length(y_k)

        if(n_k == 0) next

        # Atualização do mu (priori comum a todas as classes, usa a variância comum atual)
        num_m <- (priors$m / priors$tau) + (sum(y_k) / sigma2)
        den_m <- (1 / priors$tau) + (n_k / sigma2)
        m <- num_m / den_m
        tau <- 1 / den_m

        new_mus[k] <- rnorm(1, mean = m, sd = sqrt(tau))

        total_n  <- total_n + n_k
        total_ss <- total_ss + sum((y_k - new_mus[k])^2)
      }

      # Atualização da variância comum (sigma2), com resíduos de todas as classes agrupados
      a <- priors$a + (total_n / 2)
      b <- priors$b + (total_ss / 2)
      new_sigma2 <- 1 / rgamma(1, shape = a, rate = b)

      return(list(mus = new_mus, sigma2 = new_sigma2))
    },

    ensure_seeds_computed = function() {
      if (is.null(private$.seeds) && !is.null(private$.seeds_info)) {
        private$.seeds <- self$seeds_kmeans(private$.seeds_info)
        private$.seedColors <- as.integer(sapply(private$.seeds, function(s) s$color))
      }
    },

    log_posterior = function(par, distMatrix) {
      seed_log_posterior(par, private$.zMatrix, private$.ncolors, distMatrix,
                         private$.seedColors, private$.priors)
    },
    .image      = NULL,
    .seeds_info = NULL,
    .seeds      = NULL,
    .ncolors    = NULL,
    .priors     = NULL,
    .seedColors = NULL,
    .zMatrix    = NULL,
    .mus        = NULL,
    .sigma2     = NULL,
    .pos_x      = NULL,
    .pos_y      = NULL
  )
)
