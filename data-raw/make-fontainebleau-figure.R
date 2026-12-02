## Observed and ORCHIDEE tree-ring triplets for Fontainebleau, 1953-2000,
## after Fig. 1d-e of Barichivich et al. (2021).
## Run from the package root: Rscript data-raw/make-fontainebleau-figure.R
library(treeplet)

utf8 <- isTRUE(l10n_info()[["UTF-8"]])
XL <- if (utf8) "δ¹⁸O (‰)" else "d18O (per mil)"
YL <- if (utf8) "Δ¹³C (‰)" else "D13C (per mil)"

fon <- function(d) subset(d, site == "FON" & year >= 1953 & year <= 2000)
obs <- fon(triplet_obs)
orc <- fon(triplet_orchidee)

## a common growth axis, so the two panels can be read against each other
zl <- range(c(obs$TRI, orc$TRI), finite = TRUE)

png("man/figures/fon-obs-orchidee.png", 2300, 1150, res = 190)
op <- par(mfrow = c(1, 2), mar = c(1.5, 1.5, 2.5, 1.5))

for (p in list(list(d = obs, lab = "(a) observed"),
               list(d = orc, lab = "(b) ORCHIDEE"))) {
  plot_triplet(p$d$year, p$d$d18O_R, p$d$D13C_R, p$d$TRI,
               surface_model = "joint",     # the surface the paper shows
               xlab = XL, ylab = YL, zlab = "Tree-ring index",
               point_col = "black", point_cex = 0.9, zlim = zl,
               label_years = TRUE, label_extremes = 5,
               label_col = "firebrick", label_cex = 0.5,
               theta = 40, phi = 30, verbose = FALSE)
  title(main = p$lab, cex.main = 1.1, font.main = 1, line = 0.5)
}
par(op)
dev.off()
cat("written man/figures/fon-obs-orchidee.png\n")
