## Builds data/triplet_obs.rda and data/triplet_orchidee.rda from the
## supplementary data of Barichivich et al. (2021), Biogeosciences 18,
## 3781-3803, distributed with the article as DATA_bg-2020-446.xlsx and kept
## here for provenance.
##
## Run from the package root:  Rscript data-raw/prepare-data.R
## Needs readxl, which is a development-time dependency only.

xlsx <- "data-raw/DATA_bg-2020-446.xlsx"
stopifnot(file.exists(xlsx))

## The sheets carry two header rows: the variable on the first, the site on the
## second, so each column is one variable at one site.
read_sheet <- function(sheet) {
  raw <- as.data.frame(readxl::read_excel(xlsx, sheet = sheet, col_names = FALSE,
                                          .name_repair = "minimal"))
  variable <- as.character(raw[1, ])
  site <- as.character(raw[2, ])
  body <- raw[-(1:2), ]
  year <- as.numeric(body[[1]])

  sites <- unique(site[-1])
  vars <- unique(variable[-1])
  out <- do.call(rbind, lapply(sites, function(s) {
    d <- data.frame(year = year, site = s, stringsAsFactors = FALSE)
    for (v in vars) {
      j <- which(variable == v & site == s)
      col <- if (length(j) == 1L) body[[j]] else rep(NA, length(year))
      col[col == "NA"] <- NA
      d[[v]] <- suppressWarnings(as.numeric(col))
    }
    d
  }))
  out$site <- factor(out$site, levels = sites)
  rownames(out) <- NULL
  out
}

tidy <- function(d) {
  keep <- intersect(c("year", "site", "TRI", "d18O_R", "D13C_R", "GPP"), names(d))
  d <- d[, keep]
  d[order(d$site, d$year), ]
}

triplet_obs <- tidy(read_sheet("OBSERVATIONS"))
triplet_orchidee <- tidy(read_sheet("ORCHIDEE_MODEL"))
rownames(triplet_obs) <- NULL
rownames(triplet_orchidee) <- NULL

str(triplet_obs)
str(triplet_orchidee)

save(triplet_obs, file = "data/triplet_obs.rda", compress = "xz", version = 2)
save(triplet_orchidee, file = "data/triplet_orchidee.rda", compress = "xz", version = 2)
cat("\nwritten to data/\n")
