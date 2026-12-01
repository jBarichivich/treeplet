library(treeplet)
ok <- function(cond, what) {
  if (!isTRUE(cond)) stop("FAILED: ", what, call. = FALSE)
  cat("ok  ", what, "\n")
}

set.seed(1)
a <- rnorm(60); b <- rnorm(60)
cl3 <- bivariate_class(a, b, 3)
ok(length(unique(cl3)) == 9, "a 3x3 map uses all nine classes")
ok(all(table(attr(cl3, "bin_x")) == 20), "quantile bins are equal in size")
ok(length(unique(bivariate_class(a, b, 4))) == 16, "a 4x4 map uses all sixteen classes")

ok(all(bivariate_class(1:9, 1:9, 3) == c(rep("1-1", 3), rep("2-2", 3), rep("3-3", 3))),
   "perfectly correlated inputs fall on the diagonal")
tied <- rep(c(1, 2, 3), length.out = 30)
ok(length(unique(bivariate_class(tied, tied, 3))) == 3, "tied values still fill three classes")
ok(length(unique(attr(bivariate_class(rep(5, 20), rep(5, 20), 3), "bin_x"))) == 3,
   "a constant input falls back on ranks")

cl <- bivariate_class(c(a[1:5], NA), c(b[1:5], NA), 3)
ok(is.na(cl[6]), "missing values give a missing class")
ok(bivariate_colours(c(1, 2, NA), c(1, 2, NA), na_col = "red")[3] == "red",
   "missing values take na_col")

for (d in c(3, 4)) {
  for (p in c("blueor", "purplegreen", "brownblue")) {
    pal <- bivariate_palette(d, p)
    ok(length(pal) == d^2 && !anyNA(pal), sprintf("palette %s has %d colours", p, d^2))
    ok(all(grepl("^#[0-9a-fA-F]{6}$", pal)), sprintf("palette %s is valid hex", p))
  }
}
ok(inherits(try(bivariate_palette(5), silent = TRUE), "try-error"), "dim 5 is an error")
ok(inherits(try(bivariate_class(1:5, 1:4), silent = TRUE), "try-error"),
   "mismatched lengths are an error")
cat("\nall bivariate tests passed\n")
