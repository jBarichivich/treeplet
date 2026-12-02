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

## --- year labels -----------------------------------------------------------
ok(!err(plot_triplet(yr, x, y, z, label_years = TRUE, label_extremes = 5,
                     label_col = "firebrick", verbose = FALSE)),
   "surface mode labels the extreme years")
ok(!err(plot_triplet(yr, x, y, z, label_years = TRUE, label_which = c(1990, 2000),
                     verbose = FALSE)), "surface mode labels chosen years")
ok(!err(plot_triplet(yr, x, y, z, TRIPLET_MODE = "trajectory", label_years = TRUE,
                     label_extremes = 3, verbose = FALSE)),
   "trajectory mode labels the extreme years")
lw <- tryCatch({ plot_triplet(yr, x, y, z, label_years = TRUE,
                              label_which = c(1990, 3000), verbose = FALSE); "none" },
               warning = function(w) "warned")
ok(lw == "warned", "a year with no data warns")
d <- plot_triplet(yr, x, y, z, verbose = FALSE)$data
ok(identical(treeplet:::.label_idx(d, NULL, 5, 1), order(d$Z)[1:5]),
   "label_extremes picks the lowest growth")
ok(identical(treeplet:::.label_idx(d, c(1985, 1990), 5, 1), which(d$year %in% c(1985, 1990))),
   "label_which takes precedence over label_extremes")
ok(length(treeplet:::.label_idx(d, NULL, 0, 4)) == length(seq(1, nrow(d), by = 4)),
   "label_every thins the labels")

## --- shipped datasets ------------------------------------------------------
ok(nrow(triplet_obs) == 600 && nrow(triplet_orchidee) == 600, "the datasets load")
ok(all(c("year", "site", "TRI", "d18O_R", "D13C_R") %in% names(triplet_obs)),
   "triplet_obs has the documented columns")
ok("GPP" %in% names(triplet_orchidee), "triplet_orchidee carries GPP")
ok(identical(levels(triplet_obs$site), levels(triplet_orchidee$site)),
   "the two datasets share their site codes")
fon <- subset(triplet_obs, site == "FON" & year >= 1953)
ok(nrow(fon) == 48 && !anyNA(fon$TRI), "FON 1953-2000 is complete")
ok(fon$year[which.min(fon$TRI)] == 1976, "1976 is the lowest-growth year at FON")
ok(!err(plot_triplet(fon$year, fon$d18O_R, fon$D13C_R, fon$TRI, verbose = FALSE)),
   "the paper's figure draws from the shipped data")

## --- the quadrant cross must sit inside the box ----------------------------
w <- tryCatch({ plot_triplet(yr, x, y, z, TRIPLET_MODE = "trajectory",
                             bottom_mean_lines = TRUE, mx = 1e6,
                             verbose = FALSE); "none" },
              warning = function(e) "warned")
ok(w == "warned", "a cross outside the plotted range warns")
ok(!err(plot_triplet(yr, x, y, z, TRIPLET_MODE = "trajectory",
                     bottom_mean_lines = TRUE, bottom_shade_quadrant = "SE",
                     label_years = TRUE, label_every = 8, verbose = FALSE)),
   "trajectory with quadrant cross, shading and labels draws")
fon <- subset(triplet_obs, site == "FON" & year >= 1953)
ok(!err(plot_triplet(fon$year, fon$d18O_R, fon$D13C_R, fon$TRI,
                     TRIPLET_MODE = "trajectory", bottom_mean_lines = TRUE,
                     bottom_shade_quadrant = "SE", verbose = FALSE)),
   "the FON trajectory draws from the shipped data")

## --- the surface must be on the scale of the data, not of the link ---------
lf <- plot_triplet(yr, x, y, z, gam_family = Gamma(link = "log"), verbose = FALSE)
gz <- as.numeric(mgcv::predict.gam(
  lf$model, newdata = expand.grid(X = lf$grid$x, Y = lf$grid$y),
  type = "response"))
ok(isTRUE(all.equal(as.numeric(lf$grid$z), gz)),
   "a log-link surface is predicted on the response scale")
lfit <- as.numeric(mgcv::predict.gam(lf$model, newdata = lf$data, type = "response"))
ok(min(lfit) > 0.5 * min(z) && max(lfit) < 2 * max(z),
   "a log-link surface meets the data on their own scale")
ok(all(lf$grid$z > 0), "a log-link surface stays positive")
ok(isTRUE(all.equal(range(plot_triplet(yr, x, y, z, verbose = FALSE)$grid$z),
                    range(plot_triplet(yr, x, y, z, gam_family = gaussian(),
                                       verbose = FALSE)$grid$z))),
   "the identity link is unaffected by the fix")

## --- surface model and fit control -----------------------------------------
si <- plot_triplet(yr, x, y, z, verbose = FALSE)
sj <- plot_triplet(yr, x, y, z, surface_model = "joint", verbose = FALSE)
ok(any(grepl("^ti\\(", rownames(summary(si$model)$s.table))),
   "the default surface carries a separately tested interaction")
ok(any(grepl("^t2\\(", rownames(summary(sj$model)$s.table))),
   "surface_model = 'joint' fits one inseparable surface")
ok(!isTRUE(all.equal(range(si$grid$z), range(sj$grid$z))),
   "the two surface models differ")
ok(any(grepl("^te\\(", rownames(summary(
     plot_triplet(yr, x, y, z, gam_formula = Z ~ te(X, Y, k = 4),
                  verbose = FALSE)$model)$s.table))),
   "gam_formula overrides surface_model")

edf <- function(...) sum(summary(plot_triplet(yr, x, y, z, verbose = FALSE,
                                              ...)$model)$edf)
ok(edf(gam_gamma = 5) < edf(gam_gamma = 1),
   "a larger gam_gamma gives a stiffer surface")
ok(summary(plot_triplet(yr, x, y, z, gam_select = TRUE,
                        verbose = FALSE)$model)$s.table["ti(X,Y)", "edf"] <
   summary(si$model)$s.table["ti(X,Y)", "edf"],
   "gam_select shrinks the interaction")
ok(plot_triplet(yr, x, y, z, gam_method = "GCV.Cp", verbose = FALSE)$model$method
   == "GCV", "gam_method reaches mgcv::gam")
ok(err(plot_triplet(yr[1:8], x[1:8], y[1:8], z[1:8], surface_model = "joint")) &&
   err(plot_triplet(yr[1:8], x[1:8], y[1:8], z[1:8])),
   "both surface models need more years than their k^2 coefficients")
ok(!err(capture.output(print(si))) && !err(capture.output(print(sj))),
   "print() works for both surface models")
ok(any(grepl("interaction", capture.output(print(si)))),
   "print() reports the interaction test")
cat("\nall plot tests passed\n")
