#' Observed tree-ring triplets from Barichivich et al. (2021)
#'
#' Annual ring-width indices and stable isotope ratios for the six European
#' tree-ring sites used to evaluate the ORCHIDEE land surface model, as
#' distributed with the article's supplementary data.
#'
#' @format A data frame of 600 rows (6 sites by 100 years) and 5 columns:
#' \describe{
#'   \item{year}{Calendar year, 1901 to 2000.}
#'   \item{site}{Site code, a factor with levels \code{kes}, \code{siv},
#'     \code{bro}, \code{ren}, \code{FON} and \code{ann}; see Details.}
#'   \item{TRI}{Tree-ring index, each series divided by its mean, so
#'     dimensionless.}
#'   \item{d18O_R}{Oxygen isotope ratio of the rings, delta notation, per mille.}
#'   \item{D13C_R}{Carbon isotope discrimination of the rings, capital delta
#'     notation, per mille.}
#' }
#'
#' @details
#' The site codes stand for Kessi (\code{kes}) and Sivakkovaara (\code{siv}) in
#' Finland, both Scots pine; Bromarv (\code{bro}) in Finland, oak; and Rennes
#' (\code{ren}), Fontainebleau (\code{FON}) and Annecy (\code{ann}) in France,
#' oak. Fontainebleau, a sessile oak site, is the main evaluation site of the
#' paper, where the model is also compared with the MAIDENiso tree-ring model
#' over 1953 to 2000. Coverage differs between sites, and missing years are
#' \code{NA}.
#'
#' @source Supplementary data of the article, file \code{DATA_bg-2020-446.xlsx},
#'   sheet \code{OBSERVATIONS}. See \code{data-raw/prepare-data.R} in the
#'   package sources.
#'
#' @references
#' Barichivich, J., Peylin, P., Launois, T., Daux, V., Risi, C., Jeong, J. and
#' Luyssaert, S. (2021) A triple tree-ring constraint for tree growth and
#' physiology in a global land surface model. \emph{Biogeosciences} 18,
#' 3781-3803. \doi{10.5194/bg-18-3781-2021}
#'
#' @seealso \code{\link{triplet_orchidee}}
#'
#' @examples
#' fon <- subset(triplet_obs, site == "FON" & year >= 1953)
#' plot_triplet(fon$year, fon$d18O_R, fon$D13C_R, fon$TRI,
#'              zlab = "Tree-ring index", point_col = "black",
#'              label_years = TRUE, label_extremes = 5, label_col = "firebrick",
#'              verbose = FALSE)
"triplet_obs"

#' Simulated tree-ring triplets from the ORCHIDEE land surface model
#'
#' The ORCHIDEE simulation matching \code{\link{triplet_obs}}, site for site and
#' year for year, with gross primary productivity alongside the three tree-ring
#' variables.
#'
#' @format A data frame of 600 rows (6 sites by 100 years) and 6 columns:
#' \describe{
#'   \item{year}{Calendar year, 1901 to 2000.}
#'   \item{site}{Site code, with the levels of \code{\link{triplet_obs}}.}
#'   \item{TRI}{Simulated tree-ring index, dimensionless.}
#'   \item{d18O_R}{Simulated oxygen isotope ratio of the rings, per mille.}
#'   \item{D13C_R}{Simulated carbon isotope discrimination of the rings, per
#'     mille.}
#'   \item{GPP}{Simulated gross primary productivity.}
#' }
#'
#' @source Supplementary data of the article, file \code{DATA_bg-2020-446.xlsx},
#'   sheet \code{ORCHIDEE_MODEL}. See \code{data-raw/prepare-data.R} in the
#'   package sources.
#'
#' @references
#' Barichivich, J., Peylin, P., Launois, T., Daux, V., Risi, C., Jeong, J. and
#' Luyssaert, S. (2021) A triple tree-ring constraint for tree growth and
#' physiology in a global land surface model. \emph{Biogeosciences} 18,
#' 3781-3803. \doi{10.5194/bg-18-3781-2021}
#'
#' @seealso \code{\link{triplet_obs}}
#'
#' @examples
#' fon <- subset(triplet_orchidee, site == "FON" & year >= 1953)
#' plot_triplet(fon$year, fon$d18O_R, fon$D13C_R, fon$TRI,
#'              zlab = "Tree-ring index", point_col = "black", verbose = FALSE)
"triplet_orchidee"
