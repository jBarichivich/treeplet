# ------------------------------------------------------------------------------
# Tree-ring triplet: growth-isotope surface and trajectory
# ------------------------------------------------------------------------------
# Based on PLOT_TREERING_TRIPLET_ALERCE_vBicolor.R and
# f_triplet_surface_trajectory.R (J. Barichivich, Madrid, 17 August 2025).

## Default isotope axis labels. A session that is not UTF-8 cannot represent
## the Greek capital delta or the per-mille sign and would draw them as dots,
## so fall back on an ASCII spelling there.
.iso_label <- function(element = c("O", "C")) {
  element <- match.arg(element)
  if (isTRUE(l10n_info()[["UTF-8"]])) {
    if (element == "O") {
      "\u0394\u00B9\u2078O (\u2030)"
    } else {
      "\u0394\u00B9\u00B3C (\u2030)"
    }
  } else {
    if (element == "O") "D18O (per mil)" else "D13C (per mil)"
  }
}

## Which rows get a year label.
.label_idx <- function(dat, which_years, extremes, every) {
  if (!is.null(which_years)) {
    missing_yrs <- setdiff(which_years, dat$year)
    if (length(missing_yrs)) {
      warning("no data for year(s) ", paste(missing_yrs, collapse = ", "),
              call. = FALSE)
    }
    return(which(dat$year %in% which_years))
  }
  if (is.numeric(extremes) && length(extremes) == 1L && !is.na(extremes) &&
      extremes > 0) {
    return(order(dat$Z)[seq_len(min(as.integer(extremes), nrow(dat)))])
  }
  seq(1L, nrow(dat), by = max(1L, as.integer(every)))
}

## Canonical quadrant label from the several spellings accepted.
.resolve_quadrant <- function(q) {
  if (is.null(q)) return(NULL)
  q <- toupper(as.character(q)[1L])
  q <- switch(q, "1" = "Q1", "2" = "Q2", "3" = "Q3", "4" = "Q4",
              "NE" = "Q1", "NW" = "Q2", "SW" = "Q3", "SE" = "Q4", q)
  if (!q %in% paste0("Q", 1:4)) {
    stop("'bottom_shade_quadrant' must be one of 1:4, \"Q1\"-\"Q4\" or ",
         "\"NE\"/\"NW\"/\"SW\"/\"SE\"")
  }
  q
}

## Corners of one quadrant of the bottom plane, split at (mx, my).
.quadrant_poly <- function(q, xlim, ylim, mx, my) {
  switch(q,
    "Q1" = rbind(c(mx, my), c(xlim[2], my), c(xlim[2], ylim[2]), c(mx, ylim[2])),
    "Q2" = rbind(c(xlim[1], my), c(mx, my), c(mx, ylim[2]), c(xlim[1], ylim[2])),
    "Q3" = rbind(c(xlim[1], ylim[1]), c(mx, ylim[1]), c(mx, my), c(xlim[1], my)),
    "Q4" = rbind(c(mx, ylim[1]), c(xlim[2], ylim[1]), c(xlim[2], my), c(mx, my)))
}

## Shading and mean cross on the bottom plane of the box.
.draw_bottom_plane <- function(p, xlim, ylim, zproj, mx, my, quadrant,
                               shade_col, shade_alpha, shade_border,
                               mean_lines, mean_col, mean_lwd, mean_lty) {
  if (!is.null(quadrant)) {
    poly_xy <- .quadrant_poly(quadrant, xlim, ylim, mx, my)
    trp <- grDevices::trans3d(poly_xy[, 1], poly_xy[, 2],
                              rep(zproj, nrow(poly_xy)), p)
    graphics::polygon(trp,
                      col = grDevices::adjustcolor(shade_col, shade_alpha),
                      border = shade_border)
  }
  if (isTRUE(mean_lines)) {
    tr1 <- grDevices::trans3d(rep(mx, 2), ylim, rep(zproj, 2), p)
    tr2 <- grDevices::trans3d(xlim, rep(my, 2), rep(zproj, 2), p)
    graphics::lines(tr1, col = mean_col, lwd = mean_lwd, lty = mean_lty)
    graphics::lines(tr2, col = mean_col, lwd = mean_lwd, lty = mean_lty)
  }
  invisible(NULL)
}

#' Plot a tree-ring triplet
#'
#' Draws the tree-ring triplet of Barichivich et al. (2021): annual radial
#' growth seen jointly with the stable carbon and oxygen isotope ratios of the
#' same rings. Two views are available. The \emph{surface} view fits a smooth
#' response surface of growth over the isotope plane with a generalised additive
#' model and drops each year onto it, showing the shape of the growth response.
#' The \emph{trajectory} view joins the years in time and projects the path onto
#' the isotope plane, showing how the system moves through that space. Yearly
#' points can be coloured by a bivariate climate map, which adds two further
#' dimensions to the three of the triplet.
#'
#' @param year Numeric vector of years.
#' @param x,y Numeric vectors of the two isotope series, conventionally
#'   oxygen on \code{x} and carbon on \code{y}.
#' @param z Numeric vector of radial growth, usually basal area increment or a
#'   detrended ring-width chronology.
#' @param TRIPLET_MODE \code{"surface"} for the fitted response surface,
#'   \code{"trajectory"} for the temporal path with its projection.
#' @param SURFACE_TYPE Preprocessing applied to \code{x}, \code{y} and \code{z}:
#'   \code{"raw"} for none, \code{"highpass"} to spline-detrend all three,
#'   \code{"lowpass"} to smooth all three with a spline. The default,
#'   \code{NULL}, means \code{"raw"} in surface mode and \code{"lowpass"} in
#'   trajectory mode, where smoothing makes the path legible.
#' @param nyrs_spline Spline wavelength, in years, used for \code{"highpass"}
#'   and \code{"lowpass"}; see \code{\link{spline_nyrs}}.
#' @param highpass_difference Passed to \code{\link{detrend_spline}} when
#'   \code{SURFACE_TYPE = "highpass"}. \code{TRUE} detrends by subtraction,
#'   which is the sensible choice for isotope ratios, since they can be
#'   negative. \code{FALSE}, the default, detrends by division as is customary
#'   for ring widths.
#' @param C1,C2 Optional seasonalised climate variables for the two axes of the
#'   bivariate colour map, conventionally temperature on \code{C1} and a
#'   moisture variable such as scPDSI on \code{C2}.
#' @param color_by_bivariate If \code{TRUE}, colour the yearly points by the
#'   bivariate class of \code{C1} and \code{C2}.
#' @param bi_dim Classes per climate variable, 3 (thirds) or 4 (quarters).
#' @param pal_custom Named vector of colours with \code{"i-j"} keys, or a
#'   palette name accepted by \code{\link{bivariate_palette}}. \code{NULL} uses
#'   the blue-orange map of the paper.
#' @param theta,phi Azimuthal and colatitude viewing angles, as in
#'   \code{\link[graphics]{persp}}.
#' @param expand Vertical expansion of the box.
#' @param nticks Number of ticks per axis.
#' @param tick_type \code{"detailed"} for labelled ticks, \code{"simple"} for
#'   arrows.
#' @param xlab,ylab,zlab Axis labels. The isotope labels default to
#'   \code{NULL}, which gives the Unicode forms of the oxygen and carbon
#'   isotope ratios in a UTF-8 session and plain ASCII forms otherwise.
#'   Rendering the Unicode forms needs a font covering the Greek block; see
#'   \code{font_family}.
#' @param zlim Limits of the growth axis. \code{NULL} takes the range of the
#'   data and, in surface mode, of the fitted surface.
#' @param point_pch,point_cex,point_col Symbol, size and colour of the yearly
#'   points. \code{point_col} is ignored where
#'   \code{color_by_bivariate = TRUE}, except for years whose climate is
#'   missing.
#' @param grid_len Resolution of the prediction grid for the surface.
#' @param surface_model Form of the fitted surface.
#'   \code{"interaction"}, the default, fits
#'   \code{Z ~ s(X) + s(Y) + ti(X, Y)}: a response to each isotope separately
#'   plus a separately tested interaction between them, so
#'   \code{summary()} reports an edf and a p-value for the joint term.
#'   \code{"joint"} fits \code{Z ~ t2(X, Y)}, one inseparable surface, as in
#'   the figures of the paper. The two give different surfaces; see Details.
#' @param gam_k Basis dimension of each smooth. Either surface carries
#'   \code{gam_k^2} coefficients, so more years than that are needed; lower it
#'   for short series, and check it afterwards with
#'   \code{\link[mgcv]{k.check}} on the returned \code{model}.
#' @param gam_family Family passed to \code{\link[mgcv]{gam}}, for instance
#'   \code{mgcv::scat()} for heavy-tailed residuals.
#' @param gam_formula Optional formula overriding \code{surface_model}
#'   entirely, for example \code{Z ~ te(X, Y, k = 4)}.
#' @param gam_method Smoothness selection method passed to
#'   \code{\link[mgcv]{gam}}.
#' @param gam_gamma Multiplier inflating the effective degrees of freedom in
#'   smoothness selection. Raising it gives a stiffer surface; see Details.
#' @param gam_select If \code{TRUE}, add a penalty on the null space of each
#'   smooth, letting a term shrink to zero. With \code{surface_model =
#'   "interaction"} this lets the interaction vanish outright, which is the
#'   right null for the question the triplet asks.
#' @param surface_col,surface_border,surface_shade Fill, border and shading of
#'   the fitted surface.
#' @param residual_segments If \code{TRUE}, drop a vertical segment from each
#'   year to the fitted surface.
#' @param traj_col Colour of the trajectory. \code{NULL} follows
#'   \code{point_col}.
#' @param traj_lwd Line width of the trajectory.
#' @param traj_point_pch,traj_point_cex Symbol and size of trajectory points.
#' @param bottom_traj_col,bottom_traj_lwd Colour and line width of the
#'   projection of the trajectory on the isotope plane.
#' @param bottom_arrow_every Draw an arrow, and a vertical connector, every
#'   \code{n}-th step of the projection.
#' @param bottom_arrow_len_in Arrow head length, in inches.
#' @param label_years If \code{TRUE}, label the yearly points with their year,
#'   in either mode.
#' @param label_which Years to label. \code{NULL}, the default, labels every
#'   \code{label_every}-th year.
#' @param label_extremes If greater than zero, and \code{label_which} is
#'   \code{NULL}, label this many years of lowest growth instead, which is how
#'   the figures of the paper pick out the years worth naming. Lowest growth is
#'   read off \code{z} after any preprocessing.
#' @param label_every,label_cex,label_col,label_pos,label_offset_ch Spacing,
#'   size, colour, position and offset of the year labels.
#' @param bottom_mean_lines If \code{TRUE}, draw a cross at \code{(mx, my)} on
#'   the bottom plane, dividing it into quadrants.
#' @param mx,my Position of that cross. \code{NULL} uses the means of the
#'   untransformed \code{x} and \code{y}.
#' @param bottom_mean_col,bottom_mean_lwd,bottom_mean_lty Colour, width and
#'   type of the quadrant lines.
#' @param bottom_shade_quadrant Quadrant to shade, given as 1 to 4,
#'   \code{"Q1"} to \code{"Q4"}, or \code{"NE"}, \code{"NW"}, \code{"SW"},
#'   \code{"SE"}. \code{NULL} shades none.
#' @param bottom_shade_col,bottom_shade_alpha,bottom_shade_border Colour,
#'   opacity and border of the shaded quadrant.
#' @param font_family Font family for the plot, or \code{NULL} to leave the
#'   device font alone. A font with Greek and the per-mille sign is needed for
#'   the default isotope labels; \code{"Arial Unicode MS"} works on macOS and
#'   \code{"DejaVu Sans"} on most Linux systems.
#' @param cex_axis,cex_lab Axis and label magnification.
#' @param mgp Axis title, label and line positions, as in
#'   \code{\link[graphics]{par}}.
#' @param verbose If \code{TRUE}, report the preprocessing applied and any rows
#'   dropped.
#' @param ... Further arguments passed to \code{\link[graphics]{persp}}.
#'
#' @details
#' The surface is a generalised additive model, and three of its settings are
#' worth a thought on annual tree-ring series.
#'
#' \strong{Which surface.} \code{"joint"} fits one inseparable surface, which
#' is what the figures of Barichivich et al. (2021) show. \code{"interaction"}
#' separates the response into each isotope on its own plus a joint term, so
#' the question the triplet is usually drawn to ask, whether growth is coupled
#' to the two isotopes jointly or only additively, is answered by the edf and
#' p-value \code{summary()} reports for \code{ti(X, Y)} rather than read off
#' the shape of the surface. The two forms do not give the same surface, so a
#' figure drawn under one will not be reproduced by the other.
#'
#' \strong{How stiff.} Annual chronologies are autocorrelated, so the
#' effective sample size falls well below the number of years and smoothness
#' selection at \code{gam_gamma = 1} will fit a surface wilder than the data
#' support. A defensible stiffness is \code{gam_gamma = n / n_eff}, with
#' \code{n_eff = n * (1 - r) / (1 + r)} for a residual lag-one
#' autocorrelation \code{r}: at \code{n = 56} and \code{r = 0.64} that is
#' \code{n_eff = 12} and \code{gam_gamma = 4.5}. The default stays at 1 so
#' that nothing changes silently, not because 1 is the right value.
#'
#' \strong{How not to choose.} Do not compare an additive and an interaction
#' fit by AIC on these series. Against simulated AR(1) nulls, AIC picks a
#' surface where none exists a large fraction of the time, the more so the
#' more autocorrelated the series. Use the \code{ti()} test, or
#' \code{gam_select = TRUE}, and judge the result against the autocorrelation
#' of the residuals.
#'
#' @return Invisibly, an object of class \code{"triplet"}: a list with the
#'   plotted \code{data}, the point \code{colors}, the fitted \code{model}
#'   (surface mode only), the prediction \code{grid}, and \code{pmat}, the
#'   viewing transformation.
#'
#'   The last two are the ones worth knowing about. \code{pmat} passed to
#'   \code{\link[grDevices]{trans3d}} projects any point into the finished
#'   plot, which is how slope labels, year tags and leader lines are placed on
#'   a panel after it is drawn. \code{model} is the fitted \code{gam}, so
#'   \code{summary()}, \code{\link[mgcv]{k.check}} and
#'   \code{\link[stats]{residuals}} need no refit.
#'
#' @references
#' Barichivich, J., Peylin, P., Launois, T., Daux, V., Risi, C., Jeong, J. and
#' Luyssaert, S. (2021) A triple tree-ring constraint for tree growth and
#' physiology in a global land surface model. \emph{Biogeosciences} 18,
#' 3781-3803. \doi{10.5194/bg-18-3781-2021}
#'
#' @examples
#' set.seed(20)
#' yr <- 1985:2016
#' n  <- length(yr)
#' x  <- 19.5 + cos(seq_len(n) / 7) * 0.7 + rnorm(n, 0, 0.06)
#' y  <- 16.4 + sin(seq_len(n) / 5) * 0.5 + rnorm(n, 0, 0.05)
#' z  <-  1.0 + sin(seq_len(n) / 4) * 0.2 + rnorm(n, 0, 0.05)
#' C1 <- as.numeric(scale(25 + rnorm(n)))
#' C2 <- as.numeric(scale(-5 + rnorm(n)))
#'
#' # three-dimensional triplet: growth over the isotope plane
#' plot_triplet(yr, x, y, z, TRIPLET_MODE = "surface")
#'
#' # five-dimensional triplet: points coloured by bivariate climate
#' plot_triplet(yr, x, y, z, C1 = C1, C2 = C2, color_by_bivariate = TRUE)
#'
#' # trajectory with the mean cross and one quadrant shaded
#' plot_triplet(yr, x, y, z, TRIPLET_MODE = "trajectory",
#'              bottom_mean_lines = TRUE, bottom_shade_quadrant = "Q1",
#'              label_years = TRUE, label_every = 5)
#'
#' @importFrom mgcv gam t2 te s predict.gam
#' @export
plot_triplet <- function(
  year, x, y, z,
  TRIPLET_MODE = c("surface", "trajectory"),
  SURFACE_TYPE = NULL,
  nyrs_spline = 15,
  highpass_difference = FALSE,
  C1 = NULL,
  C2 = NULL,
  color_by_bivariate = FALSE,
  bi_dim = 3,
  pal_custom = NULL,
  theta = 40, phi = 30,
  expand = 1,
  nticks = 5,
  tick_type = c("detailed", "simple"),
  xlab = NULL,
  ylab = NULL,
  zlab = "Z",
  zlim = NULL,
  point_pch = 16, point_cex = 1, point_col = "gray10",
  grid_len = 20,
  surface_model = c("interaction", "joint"),
  gam_k = 3,
  gam_family = stats::gaussian(),
  gam_formula = NULL,
  gam_method = "REML",
  gam_gamma = 1,
  gam_select = FALSE,
  surface_col = "white", surface_border = NULL, surface_shade = 0.1,
  residual_segments = TRUE,
  traj_col = NULL,
  traj_lwd = 2,
  traj_point_pch = 16, traj_point_cex = 1,
  bottom_traj_col = "grey75", bottom_traj_lwd = 1,
  bottom_arrow_every = 1, bottom_arrow_len_in = 0.06,
  label_years = FALSE, label_which = NULL, label_extremes = 0,
  label_every = 1, label_cex = 0.5, label_col = "black",
  label_pos = 3, label_offset_ch = 0.3,
  bottom_mean_lines = FALSE,
  mx = NULL, my = NULL,
  bottom_mean_col = "grey80", bottom_mean_lwd = 1, bottom_mean_lty = 3,
  bottom_shade_quadrant = NULL,
  bottom_shade_col = "gold", bottom_shade_alpha = 0.25,
  bottom_shade_border = NA,
  font_family = NULL,
  cex_axis = 0.9, cex_lab = 1,
  mgp = c(3.2, 0.8, 0),
  verbose = TRUE,
  ...
) {
  TRIPLET_MODE <- match.arg(TRIPLET_MODE)
  surface_model <- match.arg(surface_model)
  if (is.null(xlab)) xlab <- .iso_label("O")
  if (is.null(ylab)) ylab <- .iso_label("C")
  tick_type <- match.arg(tick_type)

  n_in <- length(year)
  if (length(x) != n_in || length(y) != n_in || length(z) != n_in) {
    stop("'year', 'x', 'y' and 'z' must have the same length")
  }
  if (n_in < 3L) {
    stop("at least 3 years are needed")
  }
  if (is.null(SURFACE_TYPE)) {
    SURFACE_TYPE <- if (TRIPLET_MODE == "trajectory") "lowpass" else "raw"
  }
  SURFACE_TYPE <- match.arg(SURFACE_TYPE, c("raw", "highpass", "lowpass"))
  if (is.null(traj_col)) traj_col <- point_col

  if (isTRUE(color_by_bivariate)) {
    if (is.null(C1) || is.null(C2)) {
      stop("provide 'C1' and 'C2' when 'color_by_bivariate = TRUE'")
    }
    if (length(C1) != n_in || length(C2) != n_in) {
      stop("'C1' and 'C2' must have the same length as 'year'")
    }
  }

  ## ---- order, drop incomplete years ---------------------------------------
  o <- order(year)
  dat <- data.frame(year = as.numeric(year)[o],
                    X = as.numeric(x)[o],
                    Y = as.numeric(y)[o],
                    Z = as.numeric(z)[o])
  dat$C1 <- if (is.null(C1)) NA_real_ else as.numeric(C1)[o]
  dat$C2 <- if (is.null(C2)) NA_real_ else as.numeric(C2)[o]

  keep <- stats::complete.cases(dat[, c("year", "X", "Y", "Z")])
  if (!all(keep)) {
    if (verbose) {
      message("Dropping ", sum(!keep), " year(s) with missing year/x/y/z.")
    }
    dat <- dat[keep, , drop = FALSE]
  }
  if (nrow(dat) < 3L) {
    stop("fewer than 3 complete years remain")
  }
  raw <- dat

  ## ---- preprocessing -------------------------------------------------------
  if (SURFACE_TYPE == "highpass") {
    if (verbose) {
      message("Detrending x, y and z with a ", nyrs_spline,
              "-year spline (", if (highpass_difference) "differences" else "ratios",
              ").")
    }
    for (v in c("X", "Y", "Z")) {
      dat[[v]] <- as.numeric(detrend_spline(dat[[v]], nyrs = nyrs_spline,
                                            difference = highpass_difference))
    }
  } else if (SURFACE_TYPE == "lowpass") {
    if (verbose) {
      message("Smoothing x, y and z with a ", nyrs_spline, "-year spline.")
    }
    for (v in c("X", "Y", "Z")) {
      dat[[v]] <- spline_nyrs(dat[[v]], nyrs = nyrs_spline)
    }
  } else if (verbose) {
    message("No preprocessing: SURFACE_TYPE = \"raw\".")
  }

  ## The mean cross keys the quadrants of the isotope plane, so it is placed on
  ## the axes actually drawn: the untransformed means for "raw" and "lowpass",
  ## the detrended means for "highpass".
  ref <- if (SURFACE_TYPE == "highpass") dat else raw
  if (is.null(mx)) mx <- mean(ref$X, na.rm = TRUE)
  if (is.null(my)) my <- mean(ref$Y, na.rm = TRUE)
  ## Smoothing shrinks the plotted range, so a cross placed on the raw means can
  ## fall outside the box, where the quadrants would be drawn clipped or empty.
  if (isTRUE(bottom_mean_lines) || !is.null(bottom_shade_quadrant)) {
    if (mx < min(dat$X) || mx > max(dat$X) || my < min(dat$Y) || my > max(dat$Y)) {
      warning("the quadrant cross at (", signif(mx, 4), ", ", signif(my, 4),
              ") lies outside the plotted range; set 'mx' and 'my' explicitly",
              call. = FALSE)
    }
  }

  ## ---- point colours -------------------------------------------------------
  bi_col <- rep(point_col, nrow(dat))
  if (isTRUE(color_by_bivariate)) {
    pal <- if (is.null(pal_custom)) "blueor" else pal_custom
    bi_col <- bivariate_colours(dat$C1, dat$C2, dim = bi_dim, pal = pal,
                                na_col = point_col)
    n_na <- sum(!stats::complete.cases(dat[, c("C1", "C2")]))
    if (n_na > 0L && verbose) {
      message("Bivariate colouring: ", n_na,
              " year(s) have missing C1/C2 and use 'point_col'.")
    }
  }

  ## ---- device set-up -------------------------------------------------------
  ## Restore only what is changed here. Restoring the whole of par() would also
  ## restore "usr", undoing the coordinate system persp() sets up and leaving
  ## 'pmat' useless for adding to the finished plot.
  changed <- c("cex.axis", "cex.lab", "mgp")
  if (!is.null(font_family)) changed <- c(changed, "family")
  op <- graphics::par(changed)
  on.exit(graphics::par(op), add = TRUE)
  graphics::par(cex.axis = cex_axis, cex.lab = cex_lab, mgp = mgp)
  if (!is.null(font_family)) graphics::par(family = font_family)

  ## persp needs a non-degenerate box on every axis
  .pad <- function(r) {
    if (diff(r) > 0) return(r)
    d <- if (r[1] == 0) 0.5 else abs(r[1]) * 0.05
    c(r[1] - d, r[2] + d)
  }
  rx <- .pad(range(dat$X))
  ry <- .pad(range(dat$Y))
  xg <- seq(rx[1], rx[2], length.out = grid_len)
  yg <- seq(ry[1], ry[2], length.out = grid_len)
  quadrant <- .resolve_quadrant(bottom_shade_quadrant)
  mod <- NULL
  zz <- NULL

  if (TRIPLET_MODE == "surface") {
    ## ---- fitted response surface ------------------------------------------
    form <- if (!is.null(gam_formula)) {
      stats::as.formula(gam_formula)
    } else if (surface_model == "interaction") {
      stats::as.formula(sprintf(
        "Z ~ s(X, k = %d) + s(Y, k = %d) + ti(X, Y, k = %d)",
        gam_k, gam_k, gam_k))
    } else {
      stats::as.formula(paste0("Z ~ t2(X, Y, k = ", gam_k, ")"))
    }
    for (v in c("X", "Y", "Z")) {
      if (stats::sd(dat[[v]]) == 0) {
        stop("'", tolower(v), "' has no variance, so no surface can be fitted")
      }
    }
    ## both surface models carry k^2 coefficients:
    ## 1 + 2(k-1) + (k-1)^2 for the interaction form, k^2 for the joint one
    if (nrow(dat) <= gam_k^2) {
      stop("the surface needs more years than its ", gam_k^2,
           " coefficients at gam_k = ", gam_k, ": ",
           "lower 'gam_k', or use TRIPLET_MODE = \"trajectory\"")
    }
    mod <- tryCatch(
      mgcv::gam(form, data = dat, method = gam_method, family = gam_family,
                gamma = gam_gamma, select = gam_select),
      error = function(e) {
        stop("the surface could not be fitted (", conditionMessage(e),
             "); try a lower 'gam_k', a 'gam_gamma' nearer 1, or ",
             "TRIPLET_MODE = \"trajectory\"", call. = FALSE)
      })
    ## Predict on the response scale. With a non-identity link the default,
    ## link-scale prediction would put the surface on a different scale from
    ## the points and the axis it is drawn against.
    zz <- outer(xg, yg, function(Xv, Yv) {
      as.numeric(mgcv::predict.gam(mod, newdata = data.frame(X = Xv, Y = Yv),
                                   type = "response"))
    })
    if (is.null(zlim)) zlim <- .pad(range(c(dat$Z, zz), finite = TRUE))

    p <- graphics::persp(x = xg, y = yg, z = zz, theta = theta, phi = phi,
                         col = surface_col, border = surface_border,
                         shade = surface_shade, expand = expand,
                         xlab = xlab, ylab = ylab, zlab = zlab,
                         ticktype = tick_type, nticks = nticks,
                         zlim = zlim, ...)

    zproj <- zlim[1] + max(1e-9, 1e-6 * max(1, diff(range(zlim))))
    if (isTRUE(bottom_mean_lines) || !is.null(quadrant)) {
      .draw_bottom_plane(p, range(xg), range(yg), zproj, mx, my, quadrant,
                         bottom_shade_col, bottom_shade_alpha,
                         bottom_shade_border, bottom_mean_lines,
                         bottom_mean_col, bottom_mean_lwd, bottom_mean_lty)
    }

    obs <- grDevices::trans3d(dat$X, dat$Y, dat$Z, p)
    if (isTRUE(residual_segments)) {
      zhat <- as.numeric(mgcv::predict.gam(mod, newdata = dat,
                                           type = "response"))
      prd <- grDevices::trans3d(dat$X, dat$Y, zhat, p)
      graphics::segments(obs$x, obs$y, prd$x, prd$y, col = bi_col, lty = 1)
    }
    graphics::points(obs, pch = point_pch, cex = point_cex, col = bi_col)
    if (isTRUE(label_years)) {
      idx <- .label_idx(dat, label_which, label_extremes, label_every)
      graphics::text(obs$x[idx], obs$y[idx], labels = dat$year[idx],
                     cex = label_cex, pos = label_pos, offset = label_offset_ch,
                     col = label_col)
    }

  } else {
    ## ---- temporal trajectory ----------------------------------------------
    if (is.null(zlim)) zlim <- .pad(range(dat$Z, finite = TRUE))
    zproj <- zlim[1] + max(1e-9, 1e-6 * max(1, diff(range(zlim))))

    ## an invisible surface only to establish the viewing transformation
    p <- graphics::persp(x = xg, y = yg,
                         z = matrix(zproj, length(xg), length(yg)),
                         theta = theta, phi = phi, col = NA, border = NA,
                         shade = 0, expand = expand,
                         xlab = xlab, ylab = ylab, zlab = zlab,
                         ticktype = tick_type, nticks = nticks,
                         zlim = zlim, ...)

    if (isTRUE(bottom_mean_lines) || !is.null(quadrant)) {
      .draw_bottom_plane(p, range(xg), range(yg), zproj, mx, my, quadrant,
                         bottom_shade_col, bottom_shade_alpha,
                         bottom_shade_border, bottom_mean_lines,
                         bottom_mean_col, bottom_mean_lwd, bottom_mean_lty)
    }

    nn <- nrow(dat)
    tr_main <- grDevices::trans3d(dat$X, dat$Y, dat$Z, p)
    tr_bot <- grDevices::trans3d(dat$X, dat$Y, rep(zproj, nn), p)
    seg_idx <- seq(1L, nn, by = max(1L, as.integer(bottom_arrow_every)))

    graphics::segments(tr_bot$x[seg_idx], tr_bot$y[seg_idx],
                       tr_main$x[seg_idx], tr_main$y[seg_idx],
                       col = grDevices::adjustcolor(bottom_traj_col, 0.6),
                       lwd = bottom_traj_lwd * 0.45)
    graphics::lines(tr_bot$x, tr_bot$y, col = bottom_traj_col,
                    lwd = bottom_traj_lwd)
    if (nn >= 2L) {
      ii <- seg_idx[seg_idx < nn]
      if (length(ii)) {
        graphics::arrows(tr_bot$x[ii], tr_bot$y[ii],
                         tr_bot$x[ii + 1L], tr_bot$y[ii + 1L],
                         col = bottom_traj_col, lwd = bottom_traj_lwd,
                         length = bottom_arrow_len_in, angle = 25, code = 2)
      }
    }
    graphics::lines(tr_main$x, tr_main$y, col = traj_col, lwd = traj_lwd)
    graphics::points(tr_main$x, tr_main$y, pch = traj_point_pch,
                     cex = traj_point_cex, col = bi_col)

    if (isTRUE(label_years)) {
      idx <- .label_idx(dat, label_which, label_extremes, label_every)
      graphics::text(tr_main$x[idx], tr_main$y[idx], labels = dat$year[idx],
                     cex = label_cex, pos = label_pos, offset = label_offset_ch,
                     col = label_col)
    }
  }

  out <- list(data = dat[, c("year", "X", "Y", "Z")],
              colors = bi_col,
              model = mod,
              grid = list(x = xg, y = yg, z = zz),
              pmat = p,
              call = match.call())
  class(out) <- "triplet"
  invisible(out)
}

#' @rdname plot_triplet
#' @description
#' \code{f_triplet_surface_trajectory} is a synonym kept for compatibility with
#' scripts written against the original function.
#' @export
f_triplet_surface_trajectory <- plot_triplet

#' @export
print.triplet <- function(x, ...) {
  cat("Tree-ring triplet\n")
  cat("  years : ", min(x$data$year), "-", max(x$data$year),
      " (", nrow(x$data), " points)\n", sep = "")
  cat("  mode  : ", if (is.null(x$model)) "trajectory" else "surface", "\n",
      sep = "")
  if (!is.null(x$model)) {
    sm <- summary(x$model)
    cat("  surface: deviance explained ",
        format(round(100 * sm$dev.expl, 1), nsmall = 1), "%\n", sep = "")
    ti <- grep("^ti\\(", rownames(sm$s.table))
    if (length(ti) == 1L) {
      cat("  interaction ", rownames(sm$s.table)[ti], ": edf ",
          format(round(sm$s.table[ti, "edf"], 2), nsmall = 2),
          ", p = ", format.pval(sm$s.table[ti, "p-value"], digits = 2),
          "\n", sep = "")
    }
  }
  invisible(x)
}
