# 3PL items (experimental): fixed lower asymptotes.

threepl_setup <- function(N = 1500, guess = c(rep(NA, 5), rep(0.2, 5)), seed = 31) {
  set.seed(seed); J <- length(guess)
  x <- cbind(g1 = stats::rbinom(N, 1, 0.5), z = as.vector(scale(stats::rnorm(N))))
  eps <- matrix(0, J, 2); eps[2, 1] <- 0.6; eps[8, 1] <- -0.5
  lam <- stats::runif(J, 1.2, 2); nu0 <- stats::rnorm(J, 0, 0.7)
  sim <- .simulate_itemcov_data(x, lam, nu0, NULL, NULL, eps, c(0.3, 0.4), c(0, 0.1),
                                seed = seed + 1, guess = guess)
  list(J = J, N = N, x = x, dat = sim$dat, guess = guess, lam = lam, eps = eps,
       st = .default_start(sim$dat, 2, if (all(is.na(guess))) NULL else guess))
}

test_that("3PL response terms: reduce to the 2PL at c = 0; derivatives of the log-likelihood", {
  set.seed(1)
  e <- matrix(stats::rnorm(40, 0, 2), 10, 4); y <- matrix(stats::rbinom(40, 1, 0.5), 10, 4)
  obs <- matrix(TRUE, 10, 4); obs[3, 2] <- FALSE
  r2 <- .resp_terms(e, y, obs, NULL, hessian = TRUE)
  r0 <- .resp_terms(e, y, obs, rep(0, 4), hessian = TRUE)
  for (nm in c("P", "R", "V", "F")) expect_equal(r0[[nm]], r2[[nm]], tolerance = 1e-12)
  expect_equal(.resp_loglik(e, y, obs, rep(0, 4)), .resp_loglik(e, y, obs), tolerance = 1e-12)
  guess <- c(NA, 0.25, NA, 0.1)
  r3 <- .resp_terms(e, y, obs, guess, hessian = TRUE)
  h <- 1e-5
  ll <- function(e) .resp_loglik(e, y, obs, guess)
  expect_equal(r3$R, (ll(e + h) - ll(e - h)) / (2 * h), tolerance = 1e-7)
  expect_equal(r3$V, -(ll(e + h) - 2 * ll(e) + ll(e - h)) / h^2, tolerance = 1e-4)
  # Fisher's weight is the expectation of V over y
  v1 <- .resp_terms(e, y * 0 + 1, obs, guess, hessian = TRUE)$V
  v0 <- .resp_terms(e, y * 0, obs, guess, hessian = TRUE)$V
  expect_equal(r3$F, r3$P * v1 + (1 - r3$P) * v0, tolerance = 1e-12)
})

test_that("3PL with asymptotes 0 reproduces the 2PL fit", {
  skip_on_cran()
  s <- threepl_setup(N = 800, guess = rep(NA, 8))
  f2 <- .fit_stage1(s$dat, s$x, s$st)
  f0 <- .fit_stage1(s$dat, s$x, s$st, guess = rep(0, s$J))
  expect_true(f0$convergence$converged)
  expect_equal(f0$gamma.mat, f2$gamma.mat, tolerance = 1e-5)
  expect_equal(f0$alpha.vec, f2$alpha.vec, tolerance = 1e-5)
  expect_equal(f0$loglik, f2$loglik, tolerance = 1e-8)
  expect_equal(f0$vcov, f2$vcov, tolerance = 1e-4)
})

test_that("3PL information is the Jacobian of the score", {
  skip_on_cran()
  s <- threepl_setup(N = 600)
  f <- .fit_stage1(s$dat, s$x, s$st, anchor = 1, guess = s$guess)
  p0 <- .pack_stage1(f$beta, f$eta, f$alpha.vec, f$beta.vec, f$gamma.mat)
  score <- function(p) {
    u <- .unpack_stage1(p, s$J, 2)
    es <- .estep_aq(u$a, u$b, u$g, s$x, s$dat, u$beta, u$eta, 21, guess = s$guess)
    .score_stage1(u$a, u$b, u$g, s$x, s$dat, u$beta, u$eta, es$q, es$Theta, guess = s$guess)
  }
  ix <- .stage1_index(s$J, 2)
  h <- 1e-5
  for (c in c(ix$beta[1], ix$eta[2], ix$a[9], ix$b[7], max(ix$g))) {   # struct, 3PL slope and intercept, 3PL DIF
    dp <- replace(numeric(length(p0)), c, h)
    jac <- -(score(p0 + dp) - score(p0 - dp)) / (2 * h)
    expect_equal(jac, unname(f$info[, c]), tolerance = 1e-4)
  }
})

test_that("3PL fit: convergence, anchor invariance, recovery", {
  skip_on_cran()
  s <- threepl_setup(N = 3000)
  f <- .fit_stage1(s$dat, s$x, s$st, guess = s$guess)
  expect_true(f$convergence$converged)
  expect_lt(f$convergence$max_abs_score, 1e-3)
  expect_identical(f$guess, s$guess)
  fa <- .fit_stage1(s$dat, s$x, s$st, anchor = 9, guess = s$guess)
  expect_equal(fa$alpha.vec, f$alpha.vec, tolerance = 1e-4)
  expect_equal(fa$loglik, f$loglik, tolerance = 1e-6)
  ia <- .stage1_index(s$J, 2)$a
  z <- (f$alpha.vec - s$lam) / sqrt(diag(f$vcov)[ia])
  expect_lt(max(abs(z)), 4)
  # identified DIF of item 8 (3PL) on g1, difficulty metric
  s2 <- .ml1_itemcov(f$gamma.mat, f$alpha.vec, f$beta, NULL, "difficulty")
  expect_lt(abs(s2$eps[8, 1] - s$eps[8, 1]), 0.25)
  expect_lt(abs(s2$alpha[1] - 0.3), 0.15)
})

test_that("mnlfa_ic(itemtype = \"3PL\", guessing =): interface, inference paths, checks", {
  skip_on_cran()
  s <- threepl_setup(N = 800)
  pd <- as.data.frame(s$x)
  colnames(s$dat) <- paste0("i", 1:s$J)
  ctl <- mnlfa_control(M = 200, n_pilot = 100, seed = 1)
  it <- rep(c("2PL", "3PL"), each = 5)
  f <- mnlfa_ic(s$dat, pd, ~ g1 + z, itemtype = it, guessing = 0.2, control = ctl)
  expect_equal(unname(coef(f, "guessing")), s$guess)
  expect_identical(f$coding$itemtype, it)
  expect_output(print(f), "5 2PL, 5 3PL (fixed guessing; experimental)", fixed = TRUE)
  fn <- mnlfa_ic(s$dat, pd, ~ g1 + z, itemtype = stats::setNames(it, colnames(s$dat))[10:1],
                 guessing = stats::setNames(s$guess, colnames(s$dat))[10:1], inference = FALSE, control = ctl)
  expect_equal(fn$stage1$gamma.mat, f$stage1$gamma.mat, tolerance = 1e-8)
  expect_true(all(is.na(coef(mnlfa_ic(s$dat, pd, ~ g1, inference = FALSE, control = ctl), "guessing"))))
  sims <- simulate(f, seed = 3, residual = "none")
  expect_equal(unname(attr(sims, "truth")$guessing), s$guess)
  cl <- rep(1:40, length.out = s$N)
  fc <- mnlfa_ic(s$dat, pd, ~ g1 + z, itemtype = it, guessing = 0.2, cluster = cl, control = ctl)
  expect_identical(fc$inference$settings$vcov_type, "cluster")
  expect_true(all(is.finite(infer(fc, cluster_method = "wild")$inference$slopes$se)))
  w <- stats::runif(s$N, 1, 2); school <- rep(1:40, each = s$N / 40)
  Rw <- ilsa_replicates(w, (school + 1) %/% 2, (school + 1) %% 2)
  fr <- mnlfa_ic(s$dat, pd, ~ g1 + z, itemtype = it, guessing = 0.2, weights = w, replicate_weights = Rw,
                 control = ctl)
  expect_identical(fr$inference$settings$vcov_type, "replicate")
  r2 <- .restore_stage1_fit(.compact_stage1_fit(fc$stage1))
  expect_equal(r2$guess, fc$stage1$guess)
  expect_equal(r2$vcov, fc$stage1$vcov, tolerance = 1e-10)
  expect_error(mnlfa_ic(s$dat, pd, ~ g1, itemtype = "3PL"), "need a fixed lower asymptote")
  expect_error(mnlfa_ic(s$dat, pd, ~ g1, itemtype = it, guessing = c(rep(NA, 5), rep(0.2, 4), NA)),
               "need a fixed lower asymptote")
  expect_error(mnlfa_ic(s$dat, pd, ~ g1, guessing = 0.2), "only with 3PL")
  expect_error(mnlfa_ic(s$dat, pd, ~ g1, itemtype = it, guessing = rep(0.2, 10)), "NA for items that are not 3PL")
  expect_error(mnlfa_ic(s$dat, pd, ~ g1, itemtype = it, guessing = 1), "[0, 1)", fixed = TRUE)
})
