#' Seed Fit Result Class
#'
#' An R6 class that stores and visualizes the results of fitting a seed model
#' to image data using pseudo-likelihood maximization.
#'
#' @details
#' The `seedFitResult` class encapsulates:
#' - The fitted model with estimated parameters
#' - The log pseudo-likelihood value at convergence
#' - Convergence status
#' - Parameter estimates (alpha, beta, deltas)
#' - The original image used for fitting
#'
#' @examples
#' \dontrun{
#' # Fit a model (see seedModelFitter)
#' fitter <- seedModelFitter$new(image = img, seeds_info = seeds_info, ncolors = 2)
#' result <- fitter$fit()
#'
#' # Print summary
#' print(result)
#'
#' # Plot results with seed influence circles
#' result$plot()
#' }
#'
#' @export
seedFitResult <- R6::R6Class(
  "seedFitResult",
  public = list(

    #' @description
    #' Initialize a seed fit result
    #'
    #' @param model A `seedModel` object with fitted parameters
    #' @param logPL Numeric. The log pseudo-likelihood value at convergence
    #' @param convergence Integer. Convergence code from optimization routine
    #'   (0 = successful convergence, non-zero = failure)
    #' @param estimates A named numeric vector with parameter estimates:
    #'   alpha, beta, delta1, delta2, ...
    #' @param image An `imageData` object
    #'
    #' @return A seedFitResult object
    initialize = function(model, logPL, convergence, estimates, image) {
      private$.model       <- model
      private$.logPL       <- logPL
      private$.convergence <- convergence
      private$.estimates   <- estimates
      private$.image       <- image
      private$.seeds       <- model$seeds
    },

    #' @description
    #' Print a summary of the fit results
    #'
    #' @details
    #' Displays the convergence status, log pseudo-likelihood value,
    #' and estimated parameters
    print = function(...) {
      status <- if (private$.convergence == 0) "converged" else paste0("failed (code ", private$.convergence, ")")
      cat(sprintf("<seedFitResult> [%s]\n", status))
      cat(sprintf("  log-PL    : %.4f\n", private$.logPL))
      cat("  estimates :\n")
      for (nm in names(private$.estimates)) {
        val <- private$.estimates[[nm]]
        if (is.list(val)) {
          cat(sprintf("    %-10s  [%d seeds]\n", nm, length(val)))
        } else {
          cat(sprintf("    %-10s  %.4f\n", nm, val))
        }
      }
      invisible(self)
    },

    #' @description
    #' Plot the image with seed locations and influence area
    #'
    #' @details
    #' Overlays:
    #' - The original image
    #' - The number of each seed (matching `delta<s>` in the estimates) at its position
    #' - White circles showing the influence radius of each seed
    #'   (radius = delta/beta - 1, only if positive)
    #'
    #' @return A ggplot2 object
    plot = function(...) {
      beta  <- private$.model$beta
      seeds <- private$.model$seeds
      theta <- seq(0, 2 * pi, length.out = 300)

      p <- private$.image$plot() + ggplot2::coord_fixed()

      for (i in seq_along(seeds)) {
        seed  <- seeds[[i]]
        px    <- seed$position[1]
        py    <- seed$position[2]
        delta <- seed$delta

        r <- if (beta > 0) delta / beta - 1 else NA_real_
        if (!is.na(r) && r > 0) {
          p <- p + ggplot2::annotate("path",
                            x = px + r * cos(theta),
                            y = py + r * sin(theta),
                            color = "white", linewidth = 0.7)
        }
      }

      # número de cada seed na sua posição (mesma numeração de delta1, delta2, ...)
      p + ggplot2::annotate("label",
                            x = sapply(seeds, function(s) s$position[1]),
                            y = sapply(seeds, function(s) s$position[2]),
                            label = seq_along(seeds),
                            fontface = "bold", size = 3.2,
                            label.padding = ggplot2::unit(0.12, "lines"))
    }
  ),

  active = list(

    #' @field model The `seedModel` object with fitted parameters
    model = function() private$.model,

    #' @field logPL The log-PL value.
    logPL = function() private$.logPL,

    #' @field convergence 0 = converged, non-zero = failed
    convergence = function() private$.convergence,

    #' @field estimates A named numeric vector with alpha, beta, delta1, delta2, ...
    estimates = function() private$.estimates,

    #' @field image The `imageData` object
    image = function() private$.image,

    #' @field seeds A list of seed specifications with fitted delta values
    seeds = function() private$.seeds
  ),

  private = list(
    .model       = NULL,
    .logPL       = NULL,
    .convergence = NULL,
    .estimates   = NULL,
    .image       = NULL,
    .seeds       = NULL
  )
)
