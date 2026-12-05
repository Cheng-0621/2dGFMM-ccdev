#' P-values for testing H0: beta(s,t) = const
#'
#' The p-value is the smallest significance level alpha at which the
#' (1 - alpha) simultaneous confidence band excludes `const` somewhere on the
#' (s, t) grid. Writing vm for the simulated sup-null distribution stored in the
#' fit, that smallest alpha is
#'
#'   min(alpha_low, alpha_high) = P( vm >= max_{(s,t)} |betaHat(s,t) - const| / se(s,t) ),
#'
#' which is computed here directly from the empirical distribution of `vm`. This
#' is the exact inversion of the reported band: no binary-search tolerance, no
#' p-value floor, and no `sig_level` / `delta` correction.
#'
#' @param object gfmm2d model with `betaHat`, `betaHat.cov` and `vm`
#' @param const the constant value for the null hypothesis, default is 0 to test no effects
#' @param tol,sig_level,delta ignored; retained only for backward compatibility
#' @return p-values of all covariates in gfmm2d model

pvalues.gfmm2d <- function(object, const = 0, tol = 0.01, sig_level = 0.05, delta = 0.6) {
  vm <- object$vm
  M <- ncol(vm)
  p_values <- rep(1, nrow(vm))
  for (p in seq_len(nrow(vm))) {
    betaHat <- as.vector(object$betaHat[[p]])
    se <- sqrt(diag(object$betaHat.cov[, , p]))
    # Observed sup statistic, on the same scale as the simulated null distribution.
    stat <- max(abs(betaHat - const) / se)
    # Finite-M correction of P(vm >= stat): (r + 1) / (M + 1).
    p_values[p] <- (1 + sum(vm[p, ] >= stat)) / (M + 1)
  }
  p_values
}

#' Smallest alpha at which one side of the SCB excludes `const`
#'
#' This is the binary-search formulation used by the original implementation.
#' It is kept for comparison with the closed-form [pvalues.gfmm2d()]; with the
#' defaults both give the same p-value.
#'
#' @param v simulated sup-null draws for one coefficient
#' @param betaHat estimated coefficient surface, as a vector
#' @param se standard errors, as a vector
#' @param const null value
#' @param side "upper" (test betaHat + q se < const) or "lower"
#' @param tol tolerance on alpha
#' @param quantile_type quantile type of the simulated null draws
#' @keywords internal
#' @noRd
.scb_alpha_bisection <- function(v, betaHat, se, const, side, tol,
                                 quantile_type = 1) {
  alpha_left <- 0
  alpha_right <- 1
  while (alpha_right - alpha_left > tol) {
    alpha <- (alpha_left + alpha_right) / 2
    # type = 1 makes the empirical quantile agree with P(vm >= stat);
    # type = 7 interpolates (the earlier implementation's behaviour).
    qn <- quantile(v, 1 - alpha, type = quantile_type, names = FALSE)
    hit <- if (side == "upper") {
      any(betaHat + qn * se < const)
    } else {
      any(betaHat - qn * se > const)
    }
    # Widen the band when it already excludes const; otherwise narrow it.
    if (hit) alpha_right <- alpha else alpha_left <- alpha
  }
  (alpha_left + alpha_right) / 2
}

#' P-values via binary search on the simultaneous confidence band
#'
#' Same target quantity as [pvalues.gfmm2d()] -- the smallest alpha at which the
#' (1 - alpha) SCB excludes `const` -- but obtained by inverting the band with
#' two binary searches instead of counting the simulated null draws.
#'
#' Corrections relative to the original implementation:
#' - p = min(alpha_low, alpha_high); the `max` branch gated on `sig_level` and
#'   `delta` is removed (it turned one-sided departures into non-rejections).
#' - `tol` defaults to the Monte Carlo resolution 1/(M + 1) rather than 0.001,
#'   so the search is not coarser than the simulated null.
#' - the empirical quantile uses type = 1 by default, matching P(vm >= stat);
#'   `quantile_type = 7` restores the earlier interpolation.
#' - alpha is snapped to the nearest null-draw count, r = round(M * alpha), and
#'   returned as (r + 1) / (M + 1), the same finite-M correction used by
#'   [pvalues.gfmm2d()]. Without it the search reports 0 whenever the null draws
#'   never reach the observed statistic. `snap = FALSE` returns the raw result.
#'
#' Calling it with `tol = 0.001, quantile_type = 7, snap = FALSE` reproduces the
#' p-values reported in earlier releases (the search grid is then 1/2048).
#'
#' @inheritParams pvalues.gfmm2d
#' @param tol tolerance on alpha; default 1/(M + 1)
#' @param quantile_type quantile type of the simulated null draws; `1` (default)
#'   agrees with `P(vm >= stat)`, `7` is the R default used by the earlier
#'   implementation
#' @param snap snap alpha to the nearest null-draw count and return
#'   `(r + 1) / (M + 1)`; `FALSE` returns the raw bisection result
#' @return p-values of all covariates in gfmm2d model
pvalues.gfmm2d_bisection <- function(object, const = 0, tol = NULL,
                                     quantile_type = 1, snap = TRUE) {
  vm <- object$vm
  M <- ncol(vm)
  if (is.null(tol)) tol <- 1 / (M + 1)
  p_values <- rep(1, nrow(vm))
  for (p in seq_len(nrow(vm))) {
    betaHat <- as.vector(object$betaHat[[p]])
    se <- sqrt(diag(object$betaHat.cov[, , p]))
    alpha_high <- .scb_alpha_bisection(vm[p, ], betaHat, se, const, "upper",
                                       tol, quantile_type)
    alpha_low <- .scb_alpha_bisection(vm[p, ], betaHat, se, const, "lower",
                                      tol, quantile_type)
    alpha <- min(alpha_low, alpha_high)
    if (snap) {
      r <- round(M * alpha)
      p_values[p] <- (r + 1) / (M + 1)
    } else {
      p_values[p] <- alpha
    }
  }
  p_values
}
