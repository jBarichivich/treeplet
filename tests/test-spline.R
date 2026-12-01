## Tests run by R CMD check. Deliberately dependency-free: the spline is checked
## against an independent dense-matrix solution of the same penalised problem and
## against its own design criterion, not against another package.
library(treeplet)

ok <- function(cond, what) {
  if (!isTRUE(cond)) stop("FAILED: ", what, call. = FALSE)
  cat("ok  ", what, "\n")
}

## --- the fitted values minimise the penalised criterion -------------------
## Brute force: g = (I + lambda * Q R^-1 Q')^-1 y  (Green & Silverman 1994)
brute <- function(x, y, lambda) {
  n <- length(x); h <- diff(x); m <- n - 2L
  Q <- matrix(0, n, m); R <- matrix(0, m, m)
  for (j in seq_len(m)) {
    Q[j, j] <- 1 / h[j]
    Q[j + 1L, j] <- -(1 / h[j] + 1 / h[j + 1L])
    Q[j + 2L, j] <- 1 / h[j + 1L]
    R[j, j] <- (h[j] + h[j + 1L]) / 3
    if (j < m) { R[j, j + 1L] <- h[j + 1L] / 6; R[j + 1L, j] <- h[j + 1L] / 6 }
  }
  as.numeric(solve(diag(n) + lambda * Q %*% solve(R) %*% t(Q), y))
}
lambda_of <- function(nyrs, f) {
  w <- cos(2 * pi / nyrs)
  ((1 - f) / f) * (w + 2) / (12 * (w - 1)^2)
}

set.seed(42)
y <- cumsum(rnorm(120)) + 20
for (nyrs in c(5, 15, 40)) {
  for (f in c(0.1, 0.5, 0.9)) {
    d <- max(abs(spline_nyrs(y, nyrs = nyrs, f = f) - brute(seq_along(y), y, lambda_of(nyrs, f))))
    ok(d < 1e-8, sprintf("equals the dense solution (nyrs=%g, f=%g)", nyrs, f))
  }
}

xu <- sort(c(1, 2, 4, 7, 11, 12, 15, 20, 21, 25, 30, 31, 35, 40, 44, 50))
yu <- sin(xu / 6) * 2 + 8
ok(max(abs(spline_nyrs(yu, xu, nyrs = 12) - brute(xu, yu, lambda_of(12, 0.5)))) < 1e-8,
   "equals the dense solution with unequal spacing")

## --- the frequency response is the one asked for --------------------------
nn <- 2000; tt <- seq_len(nn); keep <- 300:(nn - 300)
for (nyrs in c(30, 60)) {
  for (f in c(0.2, 0.5, 0.8)) {
    amp <- max(abs(spline_nyrs(sin(2 * pi * tt / nyrs), nyrs = nyrs, f = f)[keep]))
    ok(abs(amp - f) < 0.01,
       sprintf("amplitude at the design wavelength is %g (got %.4f)", f, amp))
  }
}

## --- limiting cases --------------------------------------------------------
ok(isTRUE(all.equal(spline_nyrs(y, nyrs = 10, f = 1), y)), "f = 1 interpolates")
ok(isTRUE(all.equal(spline_nyrs(y, nyrs = 10, f = 0),
                    as.numeric(fitted(lm(y ~ seq_along(y)))), tolerance = 1e-8)),
   "f = 0 is the least-squares line")
ok(all(is.finite(spline_nyrs(replace(y, c(5, 50, 51, 119), NA), nyrs = 20))),
   "missing values are interpolated, not propagated")
ok(isTRUE(all.equal(spline_nyrs(y, nyrs = 20),
                    rev(spline_nyrs(rev(y), nyrs = 20)))),
   "the spline is symmetric under time reversal")

## --- detrending ------------------------------------------------------------
rw <- 1 + exp(-seq(0, 3, length.out = 100))
idx <- detrend_spline(rw, nyrs = 30)
ok(abs(mean(idx) - 1) < 0.02, "ratio detrending gives indices centred on one")
dif <- detrend_spline(rw, nyrs = 30, difference = TRUE)
ok(abs(mean(dif)) < 0.02, "difference detrending gives residuals centred on zero")
ok(length(attr(idx, "curve")) == length(rw), "the fitted curve is returned")
ok(inherits(try(spline_nyrs(1:10, nyrs = 1), silent = TRUE), "try-error"), "nyrs <= 1 is an error")
ok(inherits(try(spline_nyrs(1:2), silent = TRUE), "try-error"), "fewer than 3 points is an error")
ok(inherits(try(spline_nyrs(1:10, f = 2), silent = TRUE), "try-error"), "f outside [0, 1] is an error")
cat("\nall spline tests passed\n")
