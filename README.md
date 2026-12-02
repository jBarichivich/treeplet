# treeplet

Tree-ring triplets: annual radial growth seen jointly with the stable carbon and
oxygen isotope ratios of the same rings, as introduced in
[Barichivich et al. (2021)](https://doi.org/10.5194/bg-18-3781-2021).

Two views of the same three series are available. The **surface** view fits a
smooth response of growth over the isotope plane with a GAM and drops each year
onto it, showing the shape of the growth response. The **trajectory** view joins
the years in time and projects that path onto the isotope plane, showing how the
system moves through the space. Yearly points can be coloured by a bivariate
climate map, which adds two further dimensions to the three of the triplet.

`mgcv` is the only dependency: the frequency-response cubic smoothing spline and
the bivariate quantile classing are implemented in the package.

## Installation

```r
# install.packages("remotes")
remotes::install_github("jBarichivich/treeplet")
```

## Quick start

```r
library(treeplet)

set.seed(20)
yr <- 1985:2016; n <- length(yr)
x  <- 19.5 + cos(seq_len(n) / 7) * 0.7 + rnorm(n, 0, 0.06)   # D18O
y  <- 16.4 + sin(seq_len(n) / 5) * 0.5 + rnorm(n, 0, 0.05)   # D13C
z  <-  1.0 + sin(seq_len(n) / 4) * 0.2 + rnorm(n, 0, 0.05)   # BAI
C1 <- as.numeric(scale(25 + rnorm(n)))                       # temperature
C2 <- as.numeric(scale(-5 + rnorm(n)))                       # scPDSI
```

### Growth response surface

```r
plot_triplet(yr, x, y, z, zlab = "BAI")
```

<img src="man/figures/surface.png" width="70%">

Each point is one year, dropped onto the fitted surface by a vertical segment,
so the segments read as residuals of the growth response.

### Five-dimensional triplet

```r
plot_triplet(yr, x, y, z, C1 = C1, C2 = C2, color_by_bivariate = TRUE,
             zlab = "BAI")
bivariate_legend(3, xlab = "Temperature", ylab = "scPDSI")
```

<img src="man/figures/surface-bivariate.png" width="70%">

Points are coloured by the joint tercile class of two seasonalised climate
variables, so warm-dry and cool-wet years separate by colour within the
response surface.

### Trajectory

```r
plot_triplet(yr, x, y, z, TRIPLET_MODE = "trajectory", traj_col = "firebrick",
             zlab = "BAI")
```

<img src="man/figures/trajectory.png" width="70%">

In trajectory mode the three series are smoothed by default with a spline of
`nyrs_spline` years, so the path shows the low-frequency movement rather than
year-to-year noise. Pass `SURFACE_TYPE = "raw"` to keep the raw values.

### Trajectory with quadrants

```r
plot_triplet(yr, x, y, z, TRIPLET_MODE = "trajectory", traj_col = "firebrick",
             bottom_mean_lines = TRUE, bottom_shade_quadrant = "Q1",
             label_years = TRUE, label_every = 4, zlab = "BAI")
```

<img src="man/figures/trajectory-quadrant.png" width="70%">

The cross marks the mean of each isotope series and divides the plane into
quadrants; shading one highlights, for instance, the warm-dry corner that the
trajectory enters and leaves.

## The data of the paper

The supplementary data of Barichivich et al. (2021) ship with the package, as
`triplet_obs` (observations) and `triplet_orchidee` (the ORCHIDEE simulation):
ring-width index, ring delta-18-O and ring Delta-13-C for six European sites
over 1901-2000, with simulated GPP alongside in the model set. The site codes
are Kessi (`kes`) and Sivakkovaara (`siv`), Scots pine in Finland; Bromarv
(`bro`), oak in Finland; and Rennes (`ren`), Fontainebleau (`FON`) and Annecy
(`ann`), oak in France.

Fig. 1d-e of the paper, the observed and simulated triplets for Fontainebleau
over 1953-2000, is then four lines each:

```r
fon <- function(d) subset(d, site == "FON" & year >= 1953 & year <= 2000)
obs <- fon(triplet_obs); orc <- fon(triplet_orchidee)
zl  <- range(c(obs$TRI, orc$TRI))          # a common growth axis

par(mfrow = c(1, 2))
for (d in list(obs, orc))
  plot_triplet(d$year, d$d18O_R, d$D13C_R, d$TRI, zlim = zl,
               surface_model = "joint",          # the surface the paper shows
               zlab = "Tree-ring index", point_col = "black",
               label_years = TRUE, label_extremes = 5, label_col = "firebrick")
```

<img src="man/figures/fon-obs-orchidee.png" width="100%">

`label_extremes = 5` names the five years of lowest growth, the way the paper
picks out the years worth labelling; 1976 is the extreme in both panels.
Observed and simulated growth correlate at r = 0.51 over this period and the
oxygen ratios at r = 0.66, while the simulated Delta-13-C carries a bias of
nearly 4 per mille and about half the observed variance, which is why its
surface is so much flatter than the observed one.

## Preprocessing

`SURFACE_TYPE` controls what is done to the three series before plotting:

| value | effect |
|---|---|
| `"raw"` | nothing; the default in surface mode |
| `"lowpass"` | smooth all three with a spline of `nyrs_spline` years; the default in trajectory mode |
| `"highpass"` | detrend all three with a spline of `nyrs_spline` years |

For `"highpass"`, set `highpass_difference = TRUE` with isotope series. Ratio
detrending, the convention for ring widths, is not meaningful for quantities
that can be negative.

## The fitted surface

`surface_model` chooses what is fitted over the isotope plane:

| value | formula | what it is for |
|---|---|---|
| `"interaction"` | `Z ~ s(X) + s(Y) + ti(X, Y)` | the default: a response to each isotope plus a separately tested joint term |
| `"joint"` | `Z ~ t2(X, Y)` | one inseparable surface, as in the figures of the paper |

The default answers the question the triplet is usually drawn to ask. With
`ti()` in the model, `summary()` reports an edf and a p-value for the
interaction itself, instead of leaving it to be judged by the shape of the
surface:

```r
p <- plot_triplet(fon$year, fon$d18O_R, fon$D13C_R, fon$TRI)
p                                   # prints the interaction test
summary(p$model)                    # and the whole fit
mgcv::k.check(p$model)              # is gam_k large enough?
```

The two forms do not give the same surface, so a figure drawn under one is not
reproduced by the other; pass `surface_model = "joint"` to match the paper.

Three settings are worth a thought on annual series, and `?plot_triplet` covers
them: `gam_gamma` to stiffen the fit against autocorrelation, for which
`n / n_eff` is a defensible value and 1 only a safe default; `gam_select` to
let the interaction shrink to zero; and why AIC is not a safe way to choose
between the additive and interaction fits on autocorrelated series.

## The spline

`spline_nyrs()` and `detrend_spline()` are standalone replacements for
`dplR::ffcsaps()` and `dplR::detrend(method = "Spline")`: a natural cubic
smoothing spline whose amplitude of frequency response is `f` at a wavelength of
`nyrs` years (Cook and Peters, 1981), solved by the Reinsch algorithm with an
LDL' factorisation of the banded system.

```r
y <- cumsum(rnorm(120)) + 20
plot(y, type = "l", col = "grey60")
lines(spline_nyrs(y, nyrs = 20), lwd = 2)       # 50% response at 20 years
```

On equally spaced data it agrees with `dplR::ffcsaps()` to machine precision.
On unequally spaced abscissae it differs, because it evaluates the spline
exactly at the knots rather than interpolating it from a fixed grid; it reaches
a lower value of the penalised criterion in that case.

## Citation

Barichivich, J., Peylin, P., Launois, T., Daux, V., Risi, C., Jeong, J. and
Luyssaert, S. (2021). A triple tree-ring constraint for tree growth and
physiology in a global land surface model. *Biogeosciences* 18, 3781-3803.
<https://doi.org/10.5194/bg-18-3781-2021>

## Licence

GPL-3
