# ------------------------------------------------------------------------------
# Bivariate colour classing (dependency-free replacement for biscale)
# ------------------------------------------------------------------------------

#' Bivariate colour palettes
#'
#' Returns a named vector of colours for a \code{dim} by \code{dim} bivariate
#' colour map. Names are the class keys \code{"i-j"} produced by
#' \code{\link{bivariate_class}}, where \code{i} indexes the first variable and
#' \code{j} the second.
#'
#' @param dim Number of classes per variable, 3 (thirds) or 4 (quarters).
#' @param pal Palette name. \code{"blueor"} is the blue-orange map used in
#'   Barichivich et al. (2021); \code{"purplegreen"} and \code{"brownblue"} are
#'   colour-blind-friendlier alternatives.
#'
#' @return A named character vector of hexadecimal colours.
#'
#' @examples
#' bivariate_palette(3)
#' bivariate_palette(4, "purplegreen")
#'
#' @export
bivariate_palette <- function(dim = 3, pal = c("blueor", "purplegreen", "brownblue")) {
  pal <- match.arg(pal)
  if (!is.numeric(dim) || length(dim) != 1L || !dim %in% c(3, 4)) {
    stop("'dim' must be 3 or 4")
  }
  out <- switch(
    paste0(pal, dim),
    blueor3 = c(
      "1-1" = "#d3d3d3", "2-1" = "#d8a386", "3-1" = "#dd6a29",
      "1-2" = "#7ebbd2", "2-2" = "#819185", "3-2" = "#845e29",
      "1-3" = "#169dd0", "2-3" = "#167984", "3-3" = "#174f28"),
    blueor4 = c(
      "1-1" = "#d3d3d3", "2-1" = "#d6b3a0", "3-1" = "#d9926a", "4-1" = "#dd6a29",
      "1-2" = "#9cc4d2", "2-2" = "#9ea69f", "3-2" = "#a08769", "4-2" = "#a36229",
      "1-3" = "#5fb2d1", "2-3" = "#60979f", "3-3" = "#617b69", "4-3" = "#635929",
      "1-4" = "#169dd0", "2-4" = "#16869e", "3-4" = "#166d68", "4-4" = "#174f28"),
    purplegreen3 = c(
      "1-1" = "#e8e8e8", "2-1" = "#e4acac", "3-1" = "#c85a5a",
      "1-2" = "#b0d5df", "2-2" = "#ad9ea5", "3-2" = "#985356",
      "1-3" = "#64acbe", "2-3" = "#627f8c", "3-3" = "#574249"),
    purplegreen4 = c(
      "1-1" = "#e8e8e8", "2-1" = "#e4bdbd", "3-1" = "#d98d8d", "4-1" = "#c85a5a",
      "1-2" = "#c6dbe0", "2-2" = "#c0b2b6", "3-2" = "#b78a8d", "4-2" = "#ab5e61",
      "1-3" = "#9ac7d0", "2-3" = "#96a5ac", "3-3" = "#8f8187", "4-3" = "#875a5f",
      "1-4" = "#64acbe", "2-4" = "#639099", "3-4" = "#5f6f78", "4-4" = "#574249"),
    brownblue3 = c(
      "1-1" = "#e8e8e8", "2-1" = "#b8d6be", "3-1" = "#73ae80",
      "1-2" = "#b5c0da", "2-2" = "#90b2b3", "3-2" = "#5a9178",
      "1-3" = "#6c83b5", "2-3" = "#567994", "3-3" = "#2a5a5b"),
    brownblue4 = c(
      "1-1" = "#e8e8e8", "2-1" = "#ccdfcf", "3-1" = "#a4c8ab", "4-1" = "#73ae80",
      "1-2" = "#ccd3e4", "2-2" = "#b2c4c9", "3-2" = "#8fadab", "4-2" = "#689385",
      "1-3" = "#a7b4d6", "2-3" = "#94a7b6", "3-3" = "#79909c", "4-3" = "#56787e",
      "1-4" = "#6c83b5", "2-4" = "#62789c", "3-4" = "#4f6a7f", "4-4" = "#2a5a5b"),
    stop("unknown palette"))
  out
}

## Quantile bins, robust to tied values and to duplicated break points.
.quantile_bin <- function(v, dim) {
  out <- rep(NA_integer_, length(v))
  ok <- is.finite(v)
  if (!any(ok)) return(out)
  brk <- stats::quantile(v[ok], probs = seq(0, 1, length.out = dim + 1L),
                         na.rm = TRUE, names = FALSE, type = 7)
  if (anyDuplicated(brk)) {
    ## ties collapse the quantiles: fall back on ranks so every class is used
    r <- rank(v[ok], ties.method = "first")
    out[ok] <- pmin(as.integer(ceiling(r / length(r) * dim)), dim)
    return(out)
  }
  ## right-closed intervals, matching cut()/classInt and therefore biscale
  out[ok] <- as.integer(cut(v[ok], breaks = brk, include.lowest = TRUE,
                            labels = FALSE))
  out
}

#' Bivariate quantile classes
#'
#' Classifies two variables into a \code{dim} by \code{dim} grid of quantile
#' classes, the classing used by the bivariate colour map of the tree-ring
#' triplet. This reproduces \code{biscale::bi_class(style = "quantile")} without
#' the dependency.
#'
#' @param x,y Numeric vectors of the same length, typically two seasonalised
#'   climate variables such as temperature and a drought index.
#' @param dim Number of classes per variable, 3 or 4.
#'
#' @return A character vector of class keys \code{"i-j"}, with \code{NA} where
#'   either variable is missing. Attributes \code{"bin_x"} and \code{"bin_y"}
#'   hold the integer bins.
#'
#' @examples
#' set.seed(1)
#' bivariate_class(rnorm(12), rnorm(12), dim = 3)
#'
#' @seealso \code{\link{bivariate_palette}}, \code{\link{bivariate_legend}}
#' @export
bivariate_class <- function(x, y, dim = 3) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  if (length(x) != length(y)) {
    stop("'x' and 'y' must have the same length")
  }
  if (!is.numeric(dim) || length(dim) != 1L || !dim %in% c(3, 4)) {
    stop("'dim' must be 3 or 4")
  }
  bx <- .quantile_bin(x, dim)
  by <- .quantile_bin(y, dim)
  out <- ifelse(is.na(bx) | is.na(by), NA_character_, paste(bx, by, sep = "-"))
  attr(out, "bin_x") <- bx
  attr(out, "bin_y") <- by
  out
}

#' Colours from a bivariate colour map
#'
#' Convenience wrapper that classifies two variables and returns one colour per
#' observation.
#'
#' @param x,y Numeric vectors of the same length.
#' @param dim Number of classes per variable, 3 or 4.
#' @param pal Either a palette name accepted by \code{\link{bivariate_palette}}
#'   or a named vector of colours with \code{"i-j"} keys.
#' @param na_col Colour used where either variable is missing.
#'
#' @return A character vector of colours.
#'
#' @examples
#' set.seed(1)
#' bivariate_colours(rnorm(10), rnorm(10))
#'
#' @export
bivariate_colours <- function(x, y, dim = 3, pal = "blueor", na_col = "grey10") {
  cls <- bivariate_class(x, y, dim = dim)
  cmap <- if (is.character(pal) && length(pal) == 1L && is.null(names(pal))) {
    bivariate_palette(dim, pal)
  } else {
    pal
  }
  missing_keys <- setdiff(stats::na.omit(unique(cls)), names(cmap))
  if (length(missing_keys)) {
    stop("the palette has no colour for class(es): ",
         paste(missing_keys, collapse = ", "))
  }
  out <- unname(cmap[cls])
  out[is.na(cls)] <- na_col
  out
}

#' Legend for a bivariate colour map
#'
#' Draws the \code{dim} by \code{dim} colour square that keys the point colours
#' of a triplet plot. The legend is drawn in the current plot region, so place
#' it with \code{\link[graphics]{layout}} or \code{par(fig = )} to inset it in a
#' corner of an existing figure.
#'
#' @param dim Number of classes per variable, 3 or 4.
#' @param pal Palette name or named vector of colours, as in
#'   \code{\link{bivariate_colours}}.
#' @param xlab,ylab Axis labels for the two variables.
#' @param arrow If \code{TRUE}, label the axes with arrows pointing towards
#'   higher classes.
#' @param cex Label size.
#' @param border Border colour of the legend cells.
#'
#' @return Invisibly, the matrix of colours drawn.
#'
#' @examples
#' op <- par(mar = c(3, 3, 1, 1))
#' bivariate_legend(3, xlab = "Temperature", ylab = "scPDSI")
#' par(op)
#'
#' @export
bivariate_legend <- function(dim = 3, pal = "blueor",
                             xlab = "Variable 1", ylab = "Variable 2",
                             arrow = TRUE, cex = 0.7, border = "white") {
  cmap <- if (is.character(pal) && length(pal) == 1L && is.null(names(pal))) {
    bivariate_palette(dim, pal)
  } else {
    pal
  }
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, dim), ylim = c(0, dim), asp = 1)
  m <- matrix(NA_character_, dim, dim)
  for (i in seq_len(dim)) {
    for (j in seq_len(dim)) {
      key <- paste(i, j, sep = "-")
      col <- cmap[[key]]
      m[i, j] <- col
      graphics::rect(i - 1, j - 1, i, j, col = col, border = border)
    }
  }
  lab <- if (isTRUE(arrow)) {
    tip <- if (isTRUE(l10n_info()[["UTF-8"]])) "\u2192" else "->"
    c(paste(xlab, tip), paste(ylab, tip))
  } else {
    c(xlab, ylab)
  }
  graphics::mtext(lab[1], side = 1, line = 0.5, cex = cex)
  graphics::mtext(lab[2], side = 2, line = 0.5, cex = cex)
  invisible(m)
}
