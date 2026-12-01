#' treeplet: tree-ring triplets of growth and stable isotopes
#'
#' Draws the tree-ring triplet of Barichivich et al. (2021), a joint view of
#' annual radial growth and the stable carbon and oxygen isotope ratios of the
#' same rings, either as a fitted response surface or as a temporal trajectory
#' through the isotope plane. Yearly points can be coloured by a bivariate
#' climate map.
#'
#' The package carries its own frequency-response cubic smoothing spline
#' (\code{\link{spline_nyrs}}, \code{\link{detrend_spline}}) and its own
#' bivariate quantile classing (\code{\link{bivariate_class}}), so \pkg{mgcv} is
#' the only dependency.
#'
#' @section Main functions:
#' \describe{
#'   \item{\code{\link{plot_triplet}}}{the triplet surface or trajectory}
#'   \item{\code{\link{bivariate_legend}}}{key for the bivariate point colours}
#'   \item{\code{\link{spline_nyrs}}}{cubic smoothing spline, as in dplR::ffcsaps}
#'   \item{\code{\link{detrend_spline}}}{spline detrending, as in dplR::detrend}
#' }
#'
#' @references
#' Barichivich, J., Peylin, P., Launois, T., Daux, V., Risi, C., Jeong, J. and
#' Luyssaert, S. (2021) A triple tree-ring constraint for tree growth and
#' physiology in a global land surface model. \emph{Biogeosciences} 18,
#' 3781-3803. \doi{10.5194/bg-18-3781-2021}
#'
#' @keywords internal
"_PACKAGE"
