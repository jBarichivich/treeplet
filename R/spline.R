# ------------------------------------------------------------------------------
# Dependency-free cubic smoothing spline with a frequency-response criterion
# ------------------------------------------------------------------------------
# Implements the natural cubic smoothing spline (Reinsch 1967; Green & Silverman
# 1994, sec. 2.1) with the stiffness parameter set from the desired amplitude of
# the frequency response at a given wavelength (Cook & Peters 1981), which is the
# standard dendrochronological parameterisation.
#
# For a series sampled at unit spacing the spline acts as a low-pass filter whose
# amplitude response is
#
#     A(w) = 1 / (1 + lambda * 12 * (1 - cos w)^2 / (2 + cos w))
#
# so requiring A = f at w = 2*pi/nyrs gives lambda in closed form. The linear
# system is symmetric, positive definite and banded with bandwidth two, and is
# solved here with an LDL' factorisation, so no sparse-matrix package is needed.

## Smoothing parameter for amplitude `f` of the frequency response at `nyrs`.
.spline_lambda <- function(nyrs, f) {
  w <- cos(2 * pi / nyrs)
  ((1 - f) / f) * (w + 2) / (12 * (w - 1)^2)
}

## Solve M u = b for symmetric positive-definite M with bandwidth 2, given as
## its diagonal d0 and its first (d1) and second (d2) sub-diagonals.
.band2_solve <- function(d0, d1, d2, b) {
  m <- length(d0)
  if (m == 1L) return(b / d0)
  dd <- numeric(m)
  l1 <- numeric(m)
  l2 <- numeric(m)
  for (j in seq_len(m)) {
    acc <- d0[j]
    if (j >= 2L) acc <- acc - l1[j - 1L]^2 * dd[j - 1L]
    if (j >= 3L) acc <- acc - l2[j - 2L]^2 * dd[j - 2L]
    if (!is.finite(acc) || acc <= 0) {
      stop("the spline system is not positive definite; check 'x', 'nyrs' and 'f'")
    }
    dd[j] <- acc
    if (j < m) {
      cross <- if (j >= 2L) l2[j - 1L] * dd[j - 1L] * l1[j - 1L] else 0
      l1[j] <- (d1[j] - cross) / dd[j]
    }
    if (j < m - 1L) l2[j] <- d2[j] / dd[j]
  }
  ## forward substitution, L z = b
  z <- numeric(m)
  for (j in seq_len(m)) {
    acc <- b[j]
    if (j >= 2L) acc <- acc - l1[j - 1L] * z[j - 1L]
    if (j >= 3L) acc <- acc - l2[j - 2L] * z[j - 2L]
    z[j] <- acc
  }
  z <- z / dd
  ## back substitution, t(L) u = z
  u <- numeric(m)
  for (j in rev(seq_len(m))) {
    acc <- z[j]
    if (j <= m - 1L) acc <- acc - l1[j] * u[j + 1L]
    if (j <= m - 2L) acc <- acc - l2[j] * u[j + 2L]
    u[j] <- acc
  }
  u
}

## Fit the smoothing spline. Returns knot values and second derivatives, which
## together define the piecewise cubic exactly.
.spline_fit <- function(x, y, lambda) {
  n <- length(x)
  h <- diff(x)
  if (!is.finite(lambda)) {
    ## limit of infinite stiffness: ordinary least-squares straight line
    fit <- stats::.lm.fit(cbind(1, x), y)
    return(list(x = x, g = as.numeric(cbind(1, x) %*% fit$coefficients),
                gamma = numeric(n)))
  }
  m <- n - 2L
  a <- 1 / h[seq_len(m)]
  cc <- 1 / h[seq_len(m) + 1L]
  b <- -(a + cc)
  d0 <- (h[seq_len(m)] + h[seq_len(m) + 1L]) / 3 + lambda * (a^2 + b^2 + cc^2)
  if (m >= 2L) {
    jj <- seq_len(m - 1L)
    d1 <- h[jj + 1L] / 6 + lambda * cc[jj] * (b[jj] + b[jj + 1L])
  } else {
    d1 <- numeric(0)
  }
  if (m >= 3L) {
    jj <- seq_len(m - 2L)
    d2 <- lambda * cc[jj] * a[jj + 2L]
  } else {
    d2 <- numeric(0)
  }
  rhs <- diff(diff(y) / h)
  u <- .band2_solve(d0, d1, d2, rhs)
  g <- y - lambda * diff(c(0, diff(c(0, u, 0)) / h, 0))
  list(x = x, g = g, gamma = c(0, u, 0))
}

## Evaluate the fitted spline at arbitrary abscissae (linear outside the range,
## as implied by the natural end conditions).
.spline_eval <- function(fit, xout) {
  x <- fit$x
  g <- fit$g
  gam <- fit$gamma
  n <- length(x)
  h <- diff(x)
  i <- stats::approx(x, seq_len(n), xout, method = "constant", f = 0,
                     rule = 2, ties = "ordered")$y
  i <- pmin(pmax(as.integer(i), 1L), n - 1L)
  t <- xout - x[i]
  hi <- h[i]
  b1 <- (g[i + 1L] - g[i]) / hi - hi * (2 * gam[i] + gam[i + 1L]) / 6
  b2 <- gam[i] / 2
  b3 <- (gam[i + 1L] - gam[i]) / (6 * hi)
  g[i] + t * (b1 + t * (b2 + t * b3))
}

#' Cubic smoothing spline with a frequency-response criterion
#'
#' Fits a natural cubic smoothing spline whose amplitude of frequency response
#' is \code{f} at a wavelength of \code{nyrs}, the standard spline of
#' dendrochronology (Cook and Peters, 1981). This is a dependency-free
#' reimplementation of the algorithm behind \code{dplR::ffcsaps} and agrees with
#' it to numerical precision.
#'
#' @param y Numeric vector of observations. Missing values are allowed: the
#'   spline is fitted to the complete cases and evaluated at every \code{x}.
#' @param x Numeric vector of abscissae, strictly increasing after sorting.
#'   Defaults to \code{seq_along(y)}.
#' @param nyrs Wavelength, in units of \code{x}, at which the amplitude of the
#'   frequency response equals \code{f}. Larger values give a stiffer curve.
#'   Defaults to half the series length.
#' @param f Amplitude of the frequency response at \code{nyrs}, between 0 and 1.
#'   The conventional choice is \code{0.5}. \code{f = 1} interpolates the data
#'   and \code{f = 0} returns the least-squares straight line.
#'
#' @return A numeric vector of fitted values, of the same length as \code{y}.
#'
#' @references
#' Cook, E. R. and Peters, K. (1981) The smoothing spline: a new approach to
#' standardizing forest interior tree-ring width series for dendroclimatic
#' studies. \emph{Tree-Ring Bulletin} 41, 45-53.
#'
#' Reinsch, C. H. (1967) Smoothing by spline functions.
#' \emph{Numerische Mathematik} 10, 177-183.
#'
#' @examples
#' set.seed(1)
#' y <- sin(seq(0, 6 * pi, length.out = 120)) + rnorm(120, 0, 0.3)
#' plot(y, type = "l", col = "grey60")
#' lines(spline_nyrs(y, nyrs = 20), lwd = 2)
#'
#' @seealso \code{\link{detrend_spline}}
#' @export
spline_nyrs <- function(y, x = seq_along(y), nyrs = length(y) / 2, f = 0.5) {
  y <- as.numeric(y)
  x <- as.numeric(x)
  n <- length(x)
  if (length(y) != n) {
    stop("'x' and 'y' must have the same length")
  }
  if (n < 3L) {
    stop("there must be at least 3 data points")
  }
  if (!is.numeric(f) || length(f) != 1L || is.na(f) || f < 0 || f > 1) {
    stop("'f' must be a single number between 0 and 1")
  }
  if (!is.numeric(nyrs) || length(nyrs) != 1L || is.na(nyrs) || nyrs <= 1) {
    stop("'nyrs' must be a single number greater than 1")
  }
  ox <- order(x)
  xs <- x[ox]
  ys <- y[ox]
  if (any(diff(xs) <= 0)) {
    stop("the values of 'x' must be distinct")
  }
  ok <- is.finite(xs) & is.finite(ys)
  if (sum(ok) < 3L) {
    stop("there must be at least 3 non-missing data points")
  }
  lambda <- if (f == 1) 0 else if (f == 0) Inf else .spline_lambda(nyrs, f)
  fit <- .spline_fit(xs[ok], ys[ok], lambda)
  out <- numeric(n)
  out[ox] <- if (all(ok)) fit$g else .spline_eval(fit, xs)
  out
}

#' Detrend a series with a frequency-response cubic smoothing spline
#'
#' Removes the low-frequency variability of a series by dividing it by, or
#' subtracting from it, a cubic smoothing spline fitted with
#' \code{\link{spline_nyrs}}. Equivalent to
#' \code{dplR::detrend(method = "Spline")}.
#'
#' @param y Numeric vector of observations.
#' @param x Numeric vector of abscissae. Defaults to \code{seq_along(y)}.
#' @param nyrs Wavelength at which the amplitude of the frequency response of
#'   the fitted spline equals \code{f}. Defaults to two thirds of the series
#'   length, the usual default in dendrochronology.
#' @param f Amplitude of the frequency response at \code{nyrs}.
#' @param difference If \code{TRUE}, detrend by subtraction, giving residuals
#'   centred on zero. If \code{FALSE} (the default), detrend by division, giving
#'   dimensionless indices centred on one. Division is only meaningful for
#'   strictly positive series such as ring widths; use \code{TRUE} for stable
#'   isotope ratios, which can be negative.
#'
#' @return A numeric vector of detrended values, of the same length as \code{y}.
#'   Attribute \code{"curve"} holds the fitted spline.
#'
#' @examples
#' set.seed(1)
#' rw <- 1 + exp(-seq(0, 3, length.out = 100)) + rnorm(100, 0, 0.1)
#' idx <- detrend_spline(rw, nyrs = 30)
#' plot(rw, type = "l"); lines(attr(idx, "curve"), col = "red", lwd = 2)
#'
#' @seealso \code{\link{spline_nyrs}}
#' @export
detrend_spline <- function(y, x = seq_along(y), nyrs = length(y) * 0.67,
                           f = 0.5, difference = FALSE) {
  curve <- spline_nyrs(y, x = x, nyrs = nyrs, f = f)
  if (!isTRUE(difference) && any(curve <= 0, na.rm = TRUE)) {
    warning("the fitted spline is not strictly positive; ",
            "consider 'difference = TRUE' for series that can be negative")
  }
  out <- if (isTRUE(difference)) y - curve else y / curve
  attr(out, "curve") <- curve
  out
}
