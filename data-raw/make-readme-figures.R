## Regenerates the illustrative figures used in README.md.
## Run from the package root: Rscript data-raw/make-readme-figures.R
library(treeplet)
fig <- function(name, w = 1250, h = 1100) {
  png(file.path("man/figures", name), w, h, res = 190)
}
set.seed(20)
yr <- 1985:2016; n <- length(yr)
x  <- 19.5 + cos(seq_len(n) / 7) * 0.7 + rnorm(n, 0, 0.06)
y  <- 16.4 + sin(seq_len(n) / 5) * 0.5 + rnorm(n, 0, 0.05)
z  <-  1.0 + sin(seq_len(n) / 4) * 0.2 + rnorm(n, 0, 0.05)
C1 <- as.numeric(scale(25 + rnorm(n)))
C2 <- as.numeric(scale(-5 + rnorm(n)))
XL <- "D18O (per mil)"; YL <- "D13C (per mil)"

fig("surface.png")
plot_triplet(yr, x, y, z, zlab = "BAI", xlab = XL, ylab = YL, verbose = FALSE)
dev.off()

fig("surface-bivariate.png")
plot_triplet(yr, x, y, z, C1 = C1, C2 = C2, color_by_bivariate = TRUE,
             point_cex = 1.3, zlab = "BAI", xlab = XL, ylab = YL, verbose = FALSE)
op <- par(fig = c(0.01, 0.27, 0.70, 0.99), new = TRUE, mar = c(2.4, 2.4, 0.2, 0.2))
bivariate_legend(3, xlab = "Temperature", ylab = "scPDSI", cex = 0.5)
par(op); dev.off()

fig("trajectory.png")
plot_triplet(yr, x, y, z, TRIPLET_MODE = "trajectory", traj_col = "firebrick",
             zlab = "BAI", xlab = XL, ylab = YL, verbose = FALSE)
dev.off()

fig("trajectory-quadrant.png")
plot_triplet(yr, x, y, z, TRIPLET_MODE = "trajectory", traj_col = "firebrick",
             bottom_mean_lines = TRUE, bottom_shade_quadrant = "Q1",
             bottom_mean_col = "grey45", bottom_mean_lwd = 1.2,
             label_years = TRUE, label_every = 4,
             zlab = "BAI", xlab = XL, ylab = YL, verbose = FALSE)
dev.off()
cat("figures written to man/figures/\n")
