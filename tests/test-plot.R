library(treeplet)
ok <- function(cond, what) {
  if (!isTRUE(cond)) stop("FAILED: ", what, call. = FALSE)
  cat("ok  ", what, "\n")
}

set.seed(20)
yr <- 1985:2016; n <- length(yr)
x <- 19.5 + cos(seq_len(n) / 7) * 0.7 + rnorm(n, 0, 0.06)
y <- 16.4 + sin(seq_len(n) / 5) * 0.5 + rnorm(n, 0, 0.05)
z <- 1.0 + sin(seq_len(n) / 4) * 0.2 + rnorm(n, 0, 0.05)
C1 <- as.numeric(scale(25 + rnorm(n))); C2 <- as.numeric(scale(-5 + rnorm(n)))

pdf(file = NULL)
on.exit(dev.off(), add = TRUE)
before <- par(no.readonly = TRUE)

s <- plot_triplet(yr, x, y, z, verbose = FALSE)
ok(inherits(s, "triplet"), "surface mode returns a triplet object")
ok(!is.null(s$model) && inherits(s$model, "gam"), "the fitted gam is returned")
ok(!is.null(s$pmat) && identical(dim(s$pmat), c(4L, 4L)), "the viewing matrix is returned")
ok(nrow(s$data) == n, "all years are kept")
ok(identical(par("mgp"), before$mgp), "par() is restored on exit")
ok(identical(par("cex.axis"), before$cex.axis), "cex.axis is restored on exit")
## the viewing transformation must survive the call, or nothing can be added to
## the finished plot
addpt <- grDevices::trans3d(s$data$X[1], s$data$Y[1], s$data$Z[1], s$pmat)
ok(all(is.finite(c(addpt$x, addpt$y))), "trans3d works on the returned pmat")
ok(addpt$x > par("usr")[1] && addpt$x < par("usr")[2] &&
   addpt$y > par("usr")[3] && addpt$y < par("usr")[4],
   "added points land inside the plot region after the call returns")

tr <- plot_triplet(yr, x, y, z, TRIPLET_MODE = "trajectory", verbose = FALSE)
ok(is.null(tr$model), "trajectory mode fits no surface")
ok(!isTRUE(all.equal(tr$data$X, s$data$X)), "trajectory mode smooths by default")
ok(isTRUE(all.equal(plot_triplet(yr, x, y, z, TRIPLET_MODE = "trajectory",
                                 SURFACE_TYPE = "raw", verbose = FALSE)$data$X,
                    s$data$X)),
   "an explicit SURFACE_TYPE is honoured in trajectory mode")

b <- plot_triplet(yr, x, y, z, C1 = C1, C2 = C2, color_by_bivariate = TRUE, verbose = FALSE)
ok(length(unique(b$colors)) > 1, "bivariate colouring varies between years")
C1m <- replace(C1, 1:3, NA)
bm <- plot_triplet(yr, x, y, z, C1 = C1m, C2 = C2, color_by_bivariate = TRUE,
                   point_col = "red", verbose = FALSE)
ok(sum(bm$colors == "red") == 3, "years with missing climate take point_col")

ok(nrow(plot_triplet(yr, replace(x, 2, NA), y, z, verbose = FALSE)$data) == n - 1,
   "incomplete years are dropped")
rv <- plot_triplet(rev(yr), rev(x), rev(y), rev(z), verbose = FALSE)
ok(identical(rv$data$year, as.numeric(yr)), "unordered input is sorted by year")

hp <- plot_triplet(yr, x, y, z, SURFACE_TYPE = "highpass", nyrs_spline = 12,
                   highpass_difference = TRUE, verbose = FALSE)
ok(abs(mean(hp$data$Z)) < 0.05, "highpass with differences centres the series")

ok(!inherits(try(plot_triplet(yr, x, y, z, TRIPLET_MODE = "trajectory",
                              bottom_mean_lines = TRUE, bottom_shade_quadrant = "NE",
                              label_years = TRUE, verbose = FALSE), silent = TRUE),
             "try-error"), "quadrant shading and year labels draw")
for (q in list(1, 2, 3, 4, "Q1", "q2", "NE", "sw")) {
  ok(!inherits(try(plot_triplet(yr, x, y, z, bottom_shade_quadrant = q,
                                verbose = FALSE), silent = TRUE), "try-error"),
     paste("quadrant spelling", q, "is accepted"))
}

err <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
ok(err(plot_triplet(yr, x, y, z[-1])), "unequal lengths are an error")
ok(err(plot_triplet(yr, x, y, z, TRIPLET_MODE = "nonsense")), "a bad mode is an error")
ok(err(plot_triplet(yr, x, y, z, SURFACE_TYPE = "nonsense")), "a bad surface type is an error")
ok(err(plot_triplet(yr, x, y, z, color_by_bivariate = TRUE)), "bivariate needs C1 and C2")
ok(err(plot_triplet(yr, x, y, z, bottom_shade_quadrant = "Q9")), "a bad quadrant is an error")
ok(err(plot_triplet(yr[1:5], x[1:5], y[1:5], z[1:5])), "too few years for the surface is an error")
ok(err(plot_triplet(yr, x, y, rep(1, n))), "a constant z is an error in surface mode")
ok(!err(plot_triplet(yr, x, y, rep(1, n), TRIPLET_MODE = "trajectory", verbose = FALSE)),
   "a constant z is fine in trajectory mode")
ok(!err(f_triplet_surface_trajectory(yr, x, y, z, verbose = FALSE)),
   "the compatibility alias works")
cat("\nall plot tests passed\n")
