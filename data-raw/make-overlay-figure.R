## Observed and ORCHIDEE response surfaces for Fontainebleau in one box,
## 1953-2000, centred on their own means so the shapes can be compared.
## Run from the package root: Rscript data-raw/make-overlay-figure.R
library(treeplet)

utf8 <- isTRUE(l10n_info()[["UTF-8"]])
XL <- if (utf8) "δ¹⁸O anomaly (‰)" else "d18O anomaly (per mil)"
YL <- if (utf8) "Δ¹³C anomaly (‰)" else "D13C anomaly (per mil)"

fon <- function(d) subset(d, site == "FON" & year >= 1953 & year <= 2000)
obs <- fon(triplet_obs)
orc <- fon(triplet_orchidee)
cen <- function(v) v - mean(v, na.rm = TRUE)

xl <- range(cen(obs$d18O_R), cen(orc$d18O_R))
yl <- range(cen(obs$D13C_R), cen(orc$D13C_R))
zl <- range(obs$TRI, orc$TRI)

png("man/figures/fon-overlay.png", 1500, 1350, res = 190)
p <- plot_triplet(obs$year, cen(obs$d18O_R), cen(obs$D13C_R), obs$TRI,
                  xlim = xl, ylim = yl, zlim = zl,
                  xlab = XL, ylab = YL, zlab = "Tree-ring index",
                  surface_col = "grey97", surface_shade = 0.08,
                  surface_border = "grey45",
                  point_col = "black", point_cex = 0.8,
                  theta = 40, phi = 30, verbose = FALSE)
add_triplet_surface(cen(orc$d18O_R), cen(orc$D13C_R), orc$TRI, p,
                    col = "firebrick", lwd = 0.9, grid_len = 14,
                    point_pch = 16, point_cex = 0.7)
legend("topright", legend = c("observed", "ORCHIDEE"),
       col = c("grey45", "firebrick"), lwd = c(5, 1.4), lty = 1,
       bty = "n", cex = 0.75, seg.len = 1.6)
dev.off()
cat("written man/figures/fon-overlay.png\n")

## what the centring sets aside
for (v in c("d18O_R", "D13C_R", "TRI")) {
  cat(sprintf("  %-7s bias (ORCHIDEE - obs) = %+6.2f   sd ratio = %.2f\n", v,
              mean(orc[[v]]) - mean(obs[[v]]), sd(orc[[v]]) / sd(obs[[v]])))
}
