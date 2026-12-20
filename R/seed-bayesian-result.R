#' Bayesian Inference Results Class
#'
#' An R6 class that stores and summarizes results from Bayesian inference
#' via Metropolis-Hastings seed models.
#'
#' @details
#' The `seedBayesianResult` class encapsulates:
#' - The MCMC chain with all sampled parameters, as a data.frame with one row
#'   per iteration
#' - Seed information and corresponding image
#' - Acceptance rates for parameters and positions
#' - Methods for posterior inference and visualization
#'
#' The chain has the columns `iteration`, `alpha`, `beta`, `delta1`, ...,
#' `deltaM` (one per seed), `x_1`, `y_1`, ..., `x_M`, `y_M` (seed positions),
#' `mu1`, ..., `muK` and `sigma2` (continuous images only) and `log_pl`.
#'
#' In the plots of seed positions, each seed is labelled with its number `s`,
#' which matches the parameter `delta<s>`, both at its initial position and at
#' its posterior mean position.
#'
#' @examples
#' \dontrun{
#' # Run Bayesian inference
#' bayes <- seedBayesian$new(image = img, seeds_info = seeds_info,
#'                           ncolors = 2, priors = priors)
#' result <- bayes$run(n_iter = 5000)
#'
#' # Print posterior summary
#' print(result)
#'
#' # Plot trace plots
#' result$plot_traces()
#'
#' # The chain is a data.frame
#' head(result$chain)
#' }
#'
#' @export
seedBayesianResult <- R6Class(
  "seedBayesianResult",
  public = list(

    #' @description
    #' Initialize a Bayesian inference result object
    #'
    #' @param chain A data.frame (or matrix) with MCMC samples. Rows are
    #'   iterations, columns are parameters. An `iteration` column is added
    #'   when missing.
    #' @param seeds A list of seed specifications with positions and colors
    #' @param image An `imageData` object used in the inference
    #' @param ncolors Integer. Number of color categories
    #' @param image_continuous An `imageData` object for continuous image data
    #' @param z_counts For continuous images, a list with `counts`, an integer
    #'   array (rows x columns x classes x blocks) with the number of iterations
    #'   in which each pixel was in each class of the latent segmentation, per
    #'   block of `block_size` consecutive iterations
    #'
    #' @return A seedBayesianResult object
    initialize = function(chain, seeds, image, ncolors = NULL, image_continuous = NULL,
                          z_counts = NULL) {
      chain <- as.data.frame(chain)
      if (!"iteration" %in% names(chain)) {
        chain <- cbind(iteration = seq_len(nrow(chain)), chain)
      }
      rownames(chain) <- NULL

      private$.chain            <- chain
      private$.seeds            <- seeds
      private$.image            <- image
      private$.image_continuous <- image_continuous
      private$.z_counts         <- z_counts
      nseeds <- length(seeds)
      mh_names    <- c("alpha", "beta", paste0("delta", seq_len(nseeds)))
      noise_names <- if (!is.null(ncolors)) c(paste0("mu", seq_len(ncolors)), "sigma2") else character(0)
      private$.mh_param_names <- mh_names
      private$.param_names    <- c(mh_names, noise_names)
      private$.pos_names   <- c(rbind(paste0("x_", seq_len(nseeds)),
                                      paste0("y_", seq_len(nseeds))))
      if (nrow(chain) > 1L) {
        par_diff <- diff(as.matrix(chain[private$.mh_param_names]))
        pos_diff <- diff(as.matrix(chain[private$.pos_names]))
        private$.accept_rate_param <- mean(rowSums(par_diff != 0) > 0)
        private$.accept_rate_pos   <- mean(rowSums(pos_diff != 0) > 0)
      } else {
        private$.accept_rate_param <- NA_real_
        private$.accept_rate_pos   <- NA_real_
      }
    },

    #' @description
    #' Print a summary of posterior inference results
    #'
    #' @param burn_in Integer. Number of burn-in iterations to discard.
    #'   If NULL, uses 20% of the chain length
    #' @param ... Additional arguments (unused)
    #'
    #' @return Invisibly returns `self`
    print = function(burn_in = NULL, ...) {
      n <- nrow(private$.chain)
      if (is.null(burn_in)) burn_in <- floor(0.2 * n)
      cat("<seedBayesianResult>\n")
      cat(sprintf("  chain               : %d iterations  (summarising from %d)\n", n, burn_in + 1L))
      cat(sprintf("  acceptance (params) : %.1f%%\n", 100 * private$.accept_rate_param))
      cat(sprintf("  acceptance (pos)    : %.1f%%\n", 100 * private$.accept_rate_pos))
      cat("  posterior (mean  [95% CI]):\n")
      ci    <- self$credible_interval(level = 0.95, burn_in = burn_in)
      means <- self$posterior_mean(burn_in = burn_in)
      for (nm in private$.param_names) {
        row <- ci[ci$param == nm, ]
        cat(sprintf("    %-10s  %.4f  [%.4f, %.4f]\n",
                    nm, means[[nm]], row$lower, row$upper))
      }
      invisible(self)
    },

    #' @description
    #' Compute posterior mean of all parameters
    #'
    #' @param burn_in Integer. Number of burn-in iterations to discard
    #'
    #' @return A numeric vector with posterior means
    posterior_mean = function(burn_in = NULL) {
      colMeans(private$get_param_chain(burn_in))
    },

    #' @description
    #' Compute credible intervals for all parameters
    #'
    #' @param level Numeric. Credible interval level (default 0.95 for 95% CI)
    #' @param burn_in Integer. Number of burn-in iterations to discard
    #'
    #' @return A data.frame with columns: param, lower, upper
    credible_interval = function(level = 0.95, burn_in = NULL) {
      a      <- (1 - level) / 2
      bounds <- sapply(private$get_param_chain(burn_in), quantile, probs = c(a, 1 - a))
      data.frame(
        param = private$.param_names,
        lower = bounds[1, ],
        upper = bounds[2, ],
        row.names = NULL
      )
    },

    #' @description
    #' Pixel-wise posterior mode of the latent segmentation (continuous images only)
    #'
    #' @details
    #' For each pixel, the class in which it spent most iterations after the
    #' burn-in (the maximum posterior marginal of each pixel). The counts are
    #' kept in blocks of iterations, so the burn-in is rounded up to the start of
    #' the next block (or to the last block, if none starts after it); the
    #' iterations used are in the attribute `iterations`.
    #'
    #' @param burn_in Integer. Number of burn-in iterations to discard
    #'
    #' @return An integer matrix of class labels (0, ..., K - 1), with attributes
    #'   `iterations` (first and last iteration used) and `probability` (matrix
    #'   with the posterior probability of the class chosen for each pixel)
    map_segmentation = function(burn_in = NULL) {
      zc <- private$.z_counts
      if (is.null(zc)) {
        stop("The latent segmentation is only sampled for continuous images (seedBayesianCont).",
             call. = FALSE)
      }
      n <- nrow(private$.chain)
      if (is.null(burn_in)) burn_in <- floor(0.2 * n)
      if (burn_in >= n) stop("burn_in must be less than the chain length")
      bs       <- zc$block_size
      n_blocks <- dim(zc$counts)[4]
      first    <- min(ceiling(burn_in / bs) + 1L, n_blocks)
      counts   <- rowSums(zc$counts[, , , first:n_blocks, drop = FALSE], dims = 3)
      d        <- dim(counts)
      m        <- matrix(counts, ncol = d[3])
      cls      <- max.col(m, ties.method = "first")
      map      <- matrix(cls - 1L, nrow = d[1], ncol = d[2])
      attr(map, "iterations")  <- c((first - 1L) * bs + 1L, n)
      attr(map, "probability") <- matrix(m[cbind(seq_len(nrow(m)), cls)] / rowSums(m),
                                         nrow = d[1], ncol = d[2])
      map
    },

    #' @description
    #' Plot MCMC trace plots for all parameters
    #'
    #' @details
    #' One panel per group of parameters, so that the number of panels does not
    #' depend on the number of seeds: `alpha`, `beta`, the `delta`s (one line
    #' per seed), the `mu`s and `sigma2` (continuous images only) and the log
    #' pseudo-likelihood. The `mu`s are centred at their posterior means (shown
    #' in the legend), since class means usually lie on very different scales.
    #'
    #' @param burn_in Integer. Number of burn-in iterations to discard
    #'
    #' @importFrom ggplot2 ggplot geom_line facet_wrap labs theme_bw theme aes
    #' @return A ggplot2 object with faceted trace plots
    plot_traces = function(burn_in = NULL) {
      long  <- private$param_long(burn_in, include_logpl = TRUE)
      multi <- !is.na(long$series)
      ggplot(mapping = aes(x = iteration, y = value)) +
        geom_line(data = long[!multi, ], linewidth = 0.3, colour = "grey25") +
        geom_line(data = long[multi, ], aes(colour = series),
                  linewidth = 0.3, alpha = 0.8) +
        facet_wrap(~group, scales = "free_y", ncol = 2,
                   labeller = ggplot2::label_parsed) +
        private$series_scale("colour", attr(long, "mu_means")) +
        labs(x = "Iteration", y = NULL, colour = NULL, title = "MCMC Traces") +
        theme_bw(base_size = 11) +
        theme(legend.text = element_text(hjust = 0))
    },

    #' @description
    #' Plot posterior density distributions
    #'
    #' @details
    #' Same panels as `plot_traces()`, without the log pseudo-likelihood: one
    #' density per seed in the `delta` panel and one per class in the `mu`
    #' panel (centred at the posterior means). Dashed lines mark the posterior
    #' means.
    #'
    #' @param burn_in Integer. Number of burn-in iterations to discard
    #'
    #' @return A ggplot2 object with density plots and posterior means marked
    plot_densities = function(burn_in = NULL) {
      long    <- private$param_long(burn_in)
      mean_df <- unique(long[c("param", "group", "series")])
      mean_df$value <- as.numeric(tapply(long$value, long$param, mean)[mean_df$param])
      multi   <- !is.na(long$series)
      mmulti  <- !is.na(mean_df$series)
      ggplot(mapping = aes(x = value)) +
        geom_density(data = long[!multi, ], fill = "grey60", colour = "grey25", alpha = 0.5) +
        geom_density(data = long[multi, ], aes(colour = series, fill = series), alpha = 0.25) +
        geom_vline(data = mean_df[!mmulti, ], aes(xintercept = value),
                   linetype = "dashed", colour = "grey25") +
        geom_vline(data = mean_df[mmulti, ], aes(xintercept = value, colour = series),
                   linetype = "dashed") +
        facet_wrap(~group, scales = "free", ncol = 3,
                   labeller = ggplot2::label_parsed) +
        private$series_scale(c("colour", "fill"), attr(long, "mu_means")) +
        labs(x = NULL, y = "Density", colour = NULL, fill = NULL,
             title = "Posterior Distributions",
             caption = "Dashed lines: posterior means") +
        theme_bw(base_size = 11) +
        theme(legend.text = element_text(hjust = 0))
    },

    #' @description
    #' Plot posterior distributions of influence radii
    #'
    #' @details
    #' Plots the posterior distribution of `delta/beta - 1` for each seed,
    #' representing the influence radius
    #'
    #' @param burn_in Integer. Number of burn-in iterations to discard
    #'
    #' @importFrom ggplot2 geom_density geom_vline
    #' @return A ggplot2 object showing influence radius densities
    plot_radii = function(burn_in = NULL) {
      draws <- private$seed_draws(burn_in)
      valid <- draws[draws$radius > 0, ]

      if (nrow(valid) == 0) {
        return(ggplot() +
                 annotate("text", x = 0.5, y = 0.5,
                          label = "No positive radii in posterior samples") +
                 ggplot2::theme_void())
      }

      frac_valid <- tapply(draws$radius > 0, draws$seed, mean)
      caption <- paste(sprintf("seed %s: %.0f%% positive",
                               names(frac_valid), 100 * frac_valid),
                       collapse = "  |  ")

      ggplot(valid, aes(x = radius)) +
        geom_density(fill = "darkorange", alpha = 0.4) +
        geom_vline(xintercept = 0, linetype = "dotted") +
        facet_wrap(~seed, scales = "free", labeller = private$seed_labeller()) +
        labs(x = "δ/β - 1", y = "Density",
             title = "Posterior: influence radius per seed",
             caption = caption) +
        theme_bw(base_size = 11) +
        theme(strip.text = element_text(face = "bold"))
    },

    #' @description
    #' Plot image with posterior seed influence circles
    #'
    #' @details
    #' Draws the influence circle (radius `delta/beta - 1`, when positive) of
    #' each seed for `n_samples` posterior draws, and labels each seed with its
    #' number at its initial position and at its posterior mean position. The
    #' background is the observed image (discrete images) or the pixel-wise
    #' posterior mode of the latent segmentation, from `map_segmentation()`
    #' (continuous images).
    #'
    #' @param n_samples Integer. Number of posterior samples to display
    #' @param burn_in Integer. Number of burn-in iterations to discard
    #'
    #' @importFrom ggplot2 coord_fixed geom_path geom_point
    #' @return A ggplot2 object showing image with overlaid influence circles
    plot_image = function(n_samples = 200, burn_in = NULL) {
      draws <- private$seed_draws(burn_in)
      iters <- unique(draws$iteration)
      keep  <- iters[sample(seq_along(iters), min(n_samples, length(iters)))]
      circ  <- draws[draws$iteration %in% keep & !is.na(draws$radius) & draws$radius > 0, ]

      if (is.null(private$.z_counts)) {
        background <- private$.image
        title      <- "Observed image and posterior influence circles"
        subtitle   <- NULL
      } else {
        map        <- self$map_segmentation(burn_in)
        background <- imageData$new(map, continuous = FALSE)
        title      <- "Posterior segmentation (pixel-wise mode) and influence circles"
        it         <- attr(map, "iterations")
        subtitle   <- sprintf("Segmentation from iterations %d-%d", it[1], it[2])
      }

      p <- background$plot() + private$image_coords() +
        labs(title = title,
             subtitle = paste(c(subtitle, sprintf("Circles: influence radius in %d posterior draws",
                                                  length(keep))), collapse = ". "))

      if (nrow(circ) > 0) {
        theta <- seq(0, 2 * pi, length.out = 100)
        circ  <- circ[rep(seq_len(nrow(circ)), each = length(theta)), ]
        circ$x     <- circ$x + circ$radius * cos(theta)
        circ$y     <- circ$y + circ$radius * sin(theta)
        circ$group <- paste(circ$iteration, circ$seed, sep = "_")
        p <- p + geom_path(
          data        = circ,
          aes(x = x, y = y, group = group),
          color       = "red",
          alpha       = 0.12,
          linewidth   = 0.3,
          inherit.aes = FALSE
        )
      }

      private$add_seed_markers(p, burn_in)
    },

    #' @description
    #' Plot posterior seed positions with density heatmap
    #'
    #' @details
    #' Each seed is labelled with its number at its initial position and at its
    #' posterior mean position.
    #'
    #' @param burn_in Integer. Number of burn-in iterations to discard
    #'
    #' @importFrom ggplot2 element_text geom_bin2d scale_alpha_continuous annotate after_stat
    #' @return A ggplot2 object showing posterior seed position density
    plot_positions = function(burn_in = NULL) {
      draws <- private$seed_draws(burn_in)
      nrows <- private$.image$dim[1]
      ncols <- private$.image$dim[2]

      # imagem contínua embaixo (quando disponível) + heatmap via alpha, pois "fill" já mapeia o valor do pixel
      if (!is.null(private$.image_continuous)) {
        p <- private$.image_continuous$plot() +
          geom_bin2d(data = draws, aes(x = x, y = y, alpha = after_stat(count), fill = NULL),
                     binwidth = 1, fill = "red", inherit.aes = FALSE) +
          scale_alpha_continuous(range = c(0.15, 0.9), name = "Count") +
          private$image_coords()
      } else {
        p <- ggplot(draws, aes(x = x, y = y)) +
          geom_bin2d(binwidth = 1) +
          annotate("rect",
                   xmin = 0.5, xmax = nrows + 0.5,
                   ymin = 0.5, ymax = ncols + 0.5,
                   fill = NA, color = "grey50", linetype = "dashed") +
          ggplot2::scale_fill_viridis_c(option = "magma") +
          coord_fixed()
      }

      private$add_seed_markers(p, burn_in) +
        labs(x = "x", y = "y",
             title = "Posterior: seed positions") +
        theme_bw(base_size = 11) +
        theme(strip.text = element_text(face = "bold"))
    },

    #' @description
    #' Plot trace of log pseudo-likelihood across iterations
    #'
    #' @param burn_in Integer. Number of burn-in iterations to discard
    #'
    #' @return A ggplot2 object with log pseudo-likelihood trace
    plot_logpl_trace = function(burn_in = NULL) {
      ggplot(private$get_chain(burn_in), aes(x = iteration, y = log_pl)) +
        geom_line(linewidth = 0.3, alpha = 0.8, color = "steelblue") +
        labs(x = "Iteração", y = "log pseudo-verossimilhança",
             title = "Trace: log pseudo-verossimilhança") +
        theme_bw(base_size = 11)
    }
  ),
  active = list(

    #' @field chain A data.frame with all MCMC iterations: one row per
    #'   iteration, with an `iteration` column and one column per parameter
    chain             = function() private$.chain,

    #' @field image The `imageData` object
    image             = function() private$.image,

    #' @field image_continuous The continuous `imageData` object or NULL
    image_continuous  = function() private$.image_continuous,

    #' @field seeds A list of seed specifications
    seeds             = function() private$.seeds,

    #' @field accept_rate_param Proportion of accepted parameter proposals
    accept_rate_param = function() private$.accept_rate_param,

    #' @field accept_rate_pos Proportion of accepted position proposals
    accept_rate_pos   = function() private$.accept_rate_pos
  ),
  private = list(
    # Chain after discarding the first `burn_in` iterations (default: 20%).
    get_chain = function(burn_in) {
      n <- nrow(private$.chain)
      if (is.null(burn_in)) burn_in <- floor(0.2 * n)
      if (burn_in >= n) stop("burn_in must be less than the chain length")
      private$.chain[seq(burn_in + 1L, n), , drop = FALSE]
    },

    # Only the parameter columns of the chain (no iteration, positions or log_pl).
    get_param_chain = function(burn_in) {
      private$get_chain(burn_in)[private$.param_names]
    },

    # Long format of the parameters for the trace and density plots:
    # iteration, param, group (panel, as a plotmath label), series (the
    # parameter name for deltas and mus, which share a panel; NA otherwise)
    # and value. The mus are centred at their posterior means, which are kept
    # in the attribute `mu_means`.
    param_long = function(burn_in, include_logpl = FALSE) {
      nm <- private$.param_names
      if (include_logpl) nm <- c(nm, "log_pl")
      ch <- private$get_chain(burn_in)
      grp <- ifelse(grepl("^delta[0-9]+$", nm), "delta",
                    ifelse(grepl("^mu[0-9]+$", nm), "mu", nm))
      strip <- c(alpha  = "alpha",
                 beta   = "beta",
                 delta  = "delta",
                 mu     = "mu - bar(mu)",
                 sigma2 = "sigma^2",
                 log_pl = '"log pseudo-likelihood"')
      values <- ch[nm]
      is_mu  <- grp == "mu"
      mu_means      <- vapply(values[is_mu], mean, numeric(1))
      values[is_mu] <- lapply(values[is_mu], function(v) v - mean(v))
      out <- data.frame(
        iteration = rep(ch$iteration, length(nm)),
        param     = rep(nm, each = nrow(ch)),
        group     = factor(rep(unname(strip[grp]), each = nrow(ch)),
                           levels = unname(strip[intersect(names(strip), grp)])),
        series    = rep(ifelse(grp %in% c("delta", "mu"), nm, NA_character_),
                        each = nrow(ch)),
        value     = unlist(values, use.names = FALSE)
      )
      attr(out, "mu_means") <- mu_means
      out
    },

    # Colour (and fill) scale for the series that share a panel: delta1, ...,
    # deltaM, mu1, ..., muK, labelled as delta[s] and mu[k] (posterior mean).
    series_scale = function(aesthetics, mu_means = NULL) {
      lv   <- c(grep("^delta[0-9]+$", private$.param_names, value = TRUE),
                grep("^mu[0-9]+$",    private$.param_names, value = TRUE))
      pal  <- c("#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000", "#F0E442")
      cols <- if (length(lv) <= length(pal)) pal[seq_along(lv)] else
        grDevices::hcl.colors(length(lv), "Dark 3")
      lab  <- sub("([0-9]+)$", "[\\1]", lv)
      is_mu <- grepl("^mu", lv)
      if (any(is_mu) && !is.null(mu_means)) {
        lab[is_mu] <- sprintf('%s~"(mean %s)"', lab[is_mu],
                               vapply(signif(mu_means[lv[is_mu]], 3), format, character(1)))
      }
      ggplot2::scale_colour_manual(
        values     = stats::setNames(cols, lv),
        breaks     = lv,
        labels     = parse(text = lab),
        aesthetics = aesthetics
      )
    },


    # Long format by seed: iteration, seed, x, y, delta and radius (delta/beta - 1).
    seed_draws = function(burn_in) {
      ch    <- private$get_chain(burn_in)
      s     <- seq_along(private$.seeds)
      delta <- unlist(ch[paste0("delta", s)], use.names = FALSE)
      data.frame(
        iteration = rep(ch$iteration, length(s)),
        seed      = factor(rep(s, each = nrow(ch)), levels = s),
        x         = unlist(ch[paste0("x_", s)], use.names = FALSE),
        y         = unlist(ch[paste0("y_", s)], use.names = FALSE),
        delta     = delta,
        radius    = delta / rep(ch$beta, length(s)) - 1
      )
    },

    # Initial and posterior mean position of each seed: seed, x, y, type.
    seed_markers = function(burn_in) {
      s  <- seq_along(private$.seeds)
      ch <- private$get_chain(burn_in)
      markers <- rbind(
        data.frame(seed = s,
                   x    = sapply(private$.seeds, function(sd) sd$position[1]),
                   y    = sapply(private$.seeds, function(sd) sd$position[2]),
                   type = "Initial position"),
        data.frame(seed = s,
                   x    = colMeans(ch[paste0("x_", s)]),
                   y    = colMeans(ch[paste0("y_", s)]),
                   type = "Posterior mean")
      )
      markers$seed <- factor(markers$seed, levels = s)
      markers$type <- factor(markers$type, levels = c("Initial position", "Posterior mean"))
      rownames(markers) <- NULL
      markers
    },

    # Adds the seed numbers, at the initial and at the posterior mean positions,
    # to plot `p`, with a legend telling the two apart.
    add_seed_markers = function(p, burn_in) {
      p +
        ggplot2::geom_label(
          data          = private$seed_markers(burn_in),
          aes(x = x, y = y, label = seed, colour = type),
          fill          = "white",
          fontface      = "bold",
          size          = 3.2,
          label.padding = ggplot2::unit(0.12, "lines"),
          inherit.aes   = FALSE
        ) +
        ggplot2::scale_colour_manual(
          name   = "Seed",
          values = c("Initial position" = "#0072B2", "Posterior mean" = "#D55E00")
        )
    },

    # Fixed aspect ratio with limits on the image borders.
    image_coords = function() {
      coord_fixed(xlim   = c(0.5, private$.image$dim[1] + 0.5),
                  ylim   = c(0.5, private$.image$dim[2] + 0.5),
                  expand = FALSE)
    },

    # Facet labels "seed 1", "seed 2", ...
    seed_labeller = function() {
      ggplot2::as_labeller(function(s) paste("seed", s))
    },

    .chain             = NULL,
    .seeds             = NULL,
    .image             = NULL,
    .image_continuous  = NULL,
    .z_counts          = NULL,
    .accept_rate_param = NULL,
    .accept_rate_pos   = NULL,
    .param_names       = NULL,
    .mh_param_names    = NULL,
    .pos_names         = NULL
  )
)
