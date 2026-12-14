# Internal helpers for the minimum-separation prior on seed positions --------

# Checks that `min_dist` is NULL or a single non-negative number.
validate_min_dist <- function(min_dist) {
  if (is.null(min_dist)) return(invisible(TRUE))
  if (!is.numeric(min_dist) || length(min_dist) != 1L ||
      !is.finite(min_dist) || min_dist < 0) {
    stop("`priors$min_dist` must be NULL or a single non-negative number.",
         call. = FALSE)
  }
  invisible(TRUE)
}

# TRUE if position `pos` is at Euclidean distance <= `min_dist` from any seed
# in `seed_pos` other than seed `s`. Always FALSE when `min_dist` is NULL.
seed_too_close <- function(pos, seed_pos, s, min_dist) {
  if (is.null(min_dist) || nrow(seed_pos) < 2L) return(FALSE)
  others <- seed_pos[-s, , drop = FALSE]
  d2 <- (others[, 1L] - pos[1L])^2 + (others[, 2L] - pos[2L])^2
  any(d2 <= min_dist^2)
}

# Stops with an informative error if the configuration in `seed_pos` has zero
# prior probability, i.e. two seeds at distance <= `min_dist`.
check_seed_min_dist <- function(seed_pos, min_dist) {
  if (is.null(min_dist) || nrow(seed_pos) < 2L) return(invisible(TRUE))
  d   <- as.matrix(stats::dist(seed_pos))
  bad <- which(d <= min_dist & upper.tri(d), arr.ind = TRUE)
  if (nrow(bad) > 0L) {
    pairs <- sprintf("seeds %d and %d (distance %.2f)",
                     bad[, 1L], bad[, 2L], d[bad])
    stop(sprintf(paste0(
      "The initial seed positions violate `min_dist = %g`: %s. ",
      "Use a smaller `min_dist` or initial positions that are further apart."),
      min_dist, paste(pairs, collapse = "; ")), call. = FALSE)
  }
  invisible(TRUE)
}
