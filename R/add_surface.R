# ------------------------------------------------------------------------------
# Overlay a second response surface on an existing triplet plot
# ------------------------------------------------------------------------------

#' Add a second response surface to a triplet plot
#'
#' Fits a response surface to a second set of series and draws it, as a
#' wireframe, on the triplet plot already on the device. Use it to compare a
#' simulation with the observations, or two sites, in one box rather than in two
#' panels.
#'
#' The second surface is drawn in the viewing transformation of the first, so
#' the two share axes. That is only meaningful when both sets of series are on
#' the same scale: where a model carries a mean bias, as land surface models
#' commonly do for carbon isotope discrimination, centre each series on its own
#' mean first and compare the shapes of the responses, reporting the bias
#' separately.
#'
#' @param x,y Numeric vectors of the two isotope series of the second set.
#' @param z Numeric vector of radial growth of the second set.
#' @param triplet The object returned by \code{\link{plot_triplet}} for the plot
#'   on the device, which carries the viewing transformation and the axis
#'   limits.
#' @param xlim,ylim,zlim Limits for the added surface. \code{NULL} takes those
#'   of the existing plot. Predictions outside \code{zlim} are dropped, so the
#'   wireframe stops at the box rather than being drawn through it.
#' @param gam_k,gam_family,gam_formula As in \code{\link{plot_triplet}}.
#' @param grid_len Resolution of the wireframe.
#' @param col,lwd,lty Colour, width and type of the wireframe lines.
#' @param point_pch,point_cex,point_col Symbol, size and colour of the yearly
#'   points of the second set. \code{point_pch = NA}, the default, draws none.
#'
#' @return Invisibly, a list with the fitted \code{model} and the prediction
#'   \code{grid}.
#'
#' @examples
#' fon <- function(d) subset(d, site == "FON" & year >= 1953 & year <= 2000)
#' obs <- fon(triplet_obs)
#' orc <- fon(triplet_orchidee)
#' cen <- function(v) v - mean(v, na.rm = TRUE)   # remove the model's bias
#'
#' xl <- range(cen(obs$d18O_R), cen(orc$d18O_R))
#' yl <- range(cen(obs$D13C_R), cen(orc$D13C_R))
#' zl <- range(obs$TRI, orc$TRI)
#'
#' p <- plot_triplet(obs$year, cen(obs$d18O_R), cen(obs$D13C_R), obs$TRI,
#'                   xlim = xl, ylim = yl, zlim = zl, point_col = "black",
#'                   zlab = "Tree-ring index", verbose = FALSE)
#' add_triplet_surface(cen(orc$d18O_R), cen(orc$D13C_R), orc$TRI, p,
#'                     col = "firebrick", point_pch = 16)
#'
#' @seealso \code{\link{plot_triplet}}
#' @export
add_triplet_surface <- function(x, y, z, triplet,
                                xlim = NULL, ylim = NULL, zlim = NULL,
                                gam_k = 3, gam_family = stats::gaussian(),
                                gam_formula = NULL, grid_len = 20,
                                col = "firebrick", lwd = 1, lty = 1,
                                point_pch = NA, point_cex = 1,
                                point_col = col) {
  if (!inherits(triplet, "triplet")) {
    stop("'triplet' must be the object returned by plot_triplet()")
  }
  if (is.null(triplet$pmat)) {
    stop("'triplet' carries no viewing transformation")
  }
  n <- length(x)
  if (length(y) != n || length(z) != n) {
    stop("'x', 'y' and 'z' must have the same length")
  }
  dat <- data.frame(X = as.numeric(x), Y = as.numeric(y), Z = as.numeric(z))
  dat <- dat[stats::complete.cases(dat), , drop = FALSE]
  if (nrow(dat) < 3L) {
    stop("fewer than 3 complete observations")
  }

  lims <- triplet$limits
  if (is.null(xlim)) xlim <- if (is.null(lims)) range(dat$X) else lims$x
  if (is.null(ylim)) ylim <- if (is.null(lims)) range(dat$Y) else lims$y
  if (is.null(zlim)) zlim <- if (is.null(lims)) range(dat$Z) else lims$z

  mod <- .fit_surface(dat, .surface_formula(gam_formula, gam_k), gam_k,
                      gam_family)
  xg <- seq(xlim[1], xlim[2], length.out = grid_len)
  yg <- seq(ylim[1], ylim[2], length.out = grid_len)
  zz <- outer(xg, yg, function(Xv, Yv) {
    as.numeric(mgcv::predict.gam(mod, newdata = data.frame(X = Xv, Y = Yv)))
  })
  if (!is.null(zlim)) zz[zz < zlim[1] | zz > zlim[2]] <- NA

  p <- triplet$pmat
  for (i in seq_along(xg)) {
    graphics::lines(grDevices::trans3d(rep(xg[i], length(yg)), yg, zz[i, ], p),
                    col = col, lwd = lwd, lty = lty)
  }
  for (j in seq_along(yg)) {
    graphics::lines(grDevices::trans3d(xg, rep(yg[j], length(xg)), zz[, j], p),
                    col = col, lwd = lwd, lty = lty)
  }
  if (!is.na(point_pch)) {
    graphics::points(grDevices::trans3d(dat$X, dat$Y, dat$Z, p),
                     pch = point_pch, cex = point_cex, col = point_col)
  }
  invisible(list(model = mod, grid = list(x = xg, y = yg, z = zz)))
}
