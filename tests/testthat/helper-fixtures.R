# Fixtures: outputs of a frozen reference implementation on fixed inputs.
# The equivalence tests compare the package against them.
fixture <- function(name) {
  path <- testthat::test_path("fixtures", paste0(name, ".rds"))
  if (!file.exists(path)) testthat::skip(paste("fixture not available:", name))
  readRDS(path)
}

start_values <- function(dat, K) {
  J <- ncol(dat)
  list(a = rep(1, J), b = stats::qlogis(pmin(pmax(colMeans(dat, na.rm = TRUE), .01), .99)),
       g = matrix(0, J, K), beta = rep(0, K), eta = rep(0, K))
}

# Research-code fit as stored in a fixture, made usable by the package's Stage 3.
as_fit <- function(f, N) { f$N <- N; f }

# Compare two data frames of inference output column by column.
# p-values: the reference implementation computed mean(|e| > |est|), with
# residuals on the fitted plane equal to 0 only up to round-off, so a draw
# exactly as extreme as the estimate (|e| = |est|, e.g. a draw in which the
# residual is 0) was counted or not by round-off. The package sets those
# residuals to exactly 0 and counts such ties (>=). So:
# - an estimate of 0 must have p = 1 (the reference's p, BH-adjusted p and
#   flags are recomputed with that change);
# - other p-values can only be larger than the reference's (monotone = FALSE
#   when other draws differ too), by at most
#   `ties` (the share of tied draws: small with threshold or null centering,
#   large with estimate centering). If any is larger, BH-adjusted p and flags
#   are not compared; otherwise everything must match.
expect_same_table <- function(a, b, tol = 1e-10, fdr = 0.05, ties = 0.05, monotone = TRUE) {
  testthat::expect_equal(names(a), names(b))
  skip_cols <- character(0)
  if (all(c("est", "p") %in% names(a))) {
    z <- !is.na(a$est) & a$est == 0
    testthat::expect_true(all(a$p[z] == 1))
    b$p[z] <- 1
    if ("p_bh" %in% names(b)) {
      b$p_bh <- stats::p.adjust(b$p, "BH")
      b$flag <- b$p_bh < fdr
    }
    up <- a$p - b$p
    if (monotone) testthat::expect_true(all(up >= -1e-12, na.rm = TRUE))
    testthat::expect_lte(max(abs(up), na.rm = TRUE), ties)
    if (any(abs(up) > 1e-12, na.rm = TRUE)) skip_cols <- c("p", "p_bh", "flag")
  }
  for (v in setdiff(names(a), skip_cols)) {
    if (is.numeric(a[[v]])) testthat::expect_equal(a[[v]], b[[v]], tolerance = tol, label = v)
    else testthat::expect_identical(as.character(a[[v]]), as.character(b[[v]]), label = v)
  }
}
