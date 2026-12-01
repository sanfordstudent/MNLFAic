# 3PL items (experimental): fixed or estimated lower asymptotes.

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

test_that("mnlfa_ic(itemtype = \"3PL\", guessing =): fixed asymptotes, interface, inference paths, checks", {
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
  gt <- confint(f, "guessing")
  expect_false(any(gt$estimated)); expect_true(all(is.na(gt$se)))
  sf <- utils::capture.output(print(summary(f)))
  expect_true(any(grepl("Item types: 5 2PL, 5 3PL (fixed guessing; experimental)", sf, fixed = TRUE)))
  expect_true(any(grepl("Fixed lower asymptotes: 5 item(s), all 0.2", sf, fixed = TRUE)))
  expect_false(any(grepl("Estimated lower asymptotes", sf)))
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
  expect_error(mnlfa_ic(s$dat, pd, ~ g1, guessing = 0.2), "only with 3PL")
  expect_error(mnlfa_ic(s$dat, pd, ~ g1, itemtype = it, guessing = rep(0.2, 10)), "NA for items that are not 3PL")
  expect_error(mnlfa_ic(s$dat, pd, ~ g1, itemtype = it, guessing = 1), "[0, 1)", fixed = TRUE)
})

# Stage B: estimated asymptotes ------------------------------------------------

test_that("terms for estimated asymptotes are derivatives in logit(c); prior terms", {
  set.seed(2)
  e <- matrix(stats::rnorm(40, 0, 2), 10, 4); y <- matrix(stats::rbinom(40, 1, 0.5), 10, 4)
  obs <- matrix(TRUE, 10, 4); obs[4, 3] <- FALSE
  gest <- c(FALSE, TRUE, FALSE, TRUE)
  guess <- c(NA, 0.25, 0.1, 0.15)
  ll_g <- function(gl, de = 0) {                   # log-likelihood of the estimated columns
    gs <- guess; gs[gest] <- stats::plogis(gl)
    .resp_loglik(e + de, y, obs, gs)[, gest]
  }
  g0 <- stats::qlogis(guess[gest]); h <- 1e-4
  t3 <- .resp_guess_terms(e, y, obs, guess, gest, hessian = TRUE)
  sh <- function(v) rep(v, each = 10)
  num_g  <- (ll_g(g0 + h) - ll_g(g0 - h)) / (2 * h)
  num_gg <- -(ll_g(g0 + h) - 2 * ll_g(g0) + ll_g(g0 - h)) / h^2
  num_eg <- -(ll_g(g0 + h, h) - ll_g(g0 + h, -h) - ll_g(g0 - h, h) + ll_g(g0 - h, -h)) / (4 * h^2)
  expect_equal(t3$Rg, num_g, tolerance = 1e-7)
  expect_equal(t3$Vgg, num_gg, tolerance = 1e-4)
  expect_equal(t3$Veg, num_eg, tolerance = 1e-4)
  p <- .resp_terms(e, y, obs, guess)$P[, gest]
  v1 <- .resp_guess_terms(e, y * 0 + 1, obs, guess, gest, hessian = TRUE)
  v0 <- .resp_guess_terms(e, y * 0, obs, guess, gest, hessian = TRUE)
  expect_equal(t3$Fgg, p * v1$Vgg + (1 - p) * v0$Vgg, tolerance = 1e-12)
  expect_equal(t3$Feg, p * v1$Veg + (1 - p) * v0$Veg, tolerance = 1e-12)
  # prior: gradient and curvature in logit(c)
  cc <- c(0.1, 0.3); pr <- c(5, 17)
  lp <- function(gl) .guess_prior_terms(stats::plogis(gl), pr)$lp
  gl <- stats::qlogis(cc)
  expect_equal(.guess_prior_terms(cc, pr)$grad, (lp(gl + h) - lp(gl - h)) / (2 * h), tolerance = 1e-7)
  expect_equal(.guess_prior_terms(cc, pr)$nhess, -(lp(gl + h) - 2 * lp(gl) + lp(gl - h)) / h^2, tolerance = 1e-4)
  expect_equal(.guess_prior_terms(cc, c(1, 1))$grad, c(0, 0))
  expect_equal(.guess_prior_terms(cc, NULL)$nhess, c(0, 0))
  expect_equal(.guess_start(c(5, 17)), 0.2)
  expect_equal(.guess_start(NULL), 0.2)
})

estimated_setup <- function(N, prior = c(5, 17), guess = c(rep(NA, 5), rep(0.2, 5)), onepl = NULL) {
  s <- threepl_setup(N = N, guess = guess)
  gest <- !is.na(s$guess)
  g0 <- s$guess; g0[gest] <- .guess_start(prior)
  s$gest <- gest; s$g0 <- g0; s$st <- .default_start(s$dat, 2, g0)
  s
}

test_that("estimated asymptotes: penalized information is the Jacobian of the penalized score", {
  skip_on_cran()
  s <- estimated_setup(600)
  f <- .fit_stage1(s$dat, s$x, s$st, anchor = 1, guess = s$g0, guess_est = s$gest, guess_prior = c(5, 17))
  p0 <- .pack_stage1(f$beta, f$eta, f$alpha.vec, f$beta.vec, f$gamma.mat, stats::qlogis(f$guess[s$gest]))
  expect_equal(dim(f$info), rep(length(p0), 2))
  score <- function(p) {
    u <- .unpack_stage1(p, s$J, 2); gs <- s$g0; gs[s$gest] <- stats::plogis(u$gc)
    es <- .estep_aq(u$a, u$b, u$g, s$x, s$dat, u$beta, u$eta, 21, guess = gs)
    .score_stage1(u$a, u$b, u$g, s$x, s$dat, u$beta, u$eta, es$q, es$Theta, guess = gs, gest = s$gest) +
      c(numeric(length(p) - 5), .guess_prior_terms(stats::plogis(u$gc), c(5, 17))$grad)
  }
  ix <- .stage1_index(s$J, 2); cp <- max(ix$g) + 1:5
  h <- 1e-5
  for (k in c(ix$beta[1], ix$a[8], ix$b[6], max(ix$g), cp[1], cp[4])) {
    dp <- replace(numeric(length(p0)), k, h)
    jac <- -(score(p0 + dp) - score(p0 - dp)) / (2 * h)
    expect_equal(jac, unname(f$info[, k]), tolerance = 1e-4)
  }
})

test_that("estimated asymptotes: recovery, anchor invariance, prior vs none, 1PL mix", {
  skip_on_cran()
  s <- estimated_setup(3000)
  fp <- .fit_stage1(s$dat, s$x, s$st, guess = s$g0, guess_est = s$gest, guess_prior = c(5, 17))
  fm <- .fit_stage1(s$dat, s$x, s$st, guess = s$g0, guess_est = s$gest, guess_prior = NULL)
  expect_true(fp$convergence$converged); expect_true(fm$convergence$converged)
  expect_lt(fp$convergence$max_abs_score, 1e-3)
  expect_lt(max(abs(fp$guess[6:10] - 0.2)), 0.1)
  expect_true(all(is.na(fp$guess[1:5])))
  expect_identical(fp$guess_est, s$gest); expect_identical(fp$guess_prior, c(5, 17)); expect_null(fm$guess_prior)
  cp <- max(.stage1_index(s$J, 2)$g) + 1:5
  expect_true(all(diag(fp$vcov)[cp] < diag(fm$vcov)[cp]))       # the prior adds information
  fa <- .fit_stage1(s$dat, s$x, s$st, anchor = 8, guess = s$g0, guess_est = s$gest, guess_prior = c(5, 17))
  expect_equal(fa$guess, fp$guess, tolerance = 1e-5)
  expect_equal(diag(fa$vcov)[cp], diag(fp$vcov)[cp], tolerance = 1e-4)
  # 1PL items with estimated 3PL items: the restriction gets the extra parameters
  onepl <- c(rep(TRUE, 3), rep(FALSE, 7))
  f1 <- .fit_stage1(s$dat, s$x, s$st, guess = s$g0, guess_est = s$gest, guess_prior = c(5, 17), onepl = onepl)
  expect_true(f1$convergence$converged)
  expect_equal(unname(f1$alpha.vec[1:3]), rep(f1$alpha.vec[[1]], 3), tolerance = 1e-12)
  expect_equal(dim(f1$vcov), dim(fp$vcov))
})

test_that("estimated asymptotes without a prior near 0 give a warning", {
  skip_on_cran()
  s <- estimated_setup(1500, prior = NULL, guess = rep(NA, 10))   # 2PL data
  gest <- c(rep(FALSE, 7), rep(TRUE, 3)); g0 <- ifelse(gest, 0.2, NA)
  expect_warning(.fit_stage1(s$dat, s$x, .default_start(s$dat, 2, g0), guess = g0, guess_est = gest,
                             guess_prior = NULL, max_fallback = 0),
                 "within 0.01 of 0 or 1")
})

test_that("mnlfa_ic() with estimated asymptotes: interface, inference paths, checks", {
  skip_on_cran()
  s <- threepl_setup(N = 800)
  pd <- as.data.frame(s$x)
  colnames(s$dat) <- paste0("i", 1:s$J)
  ctl <- mnlfa_control(M = 200, n_pilot = 100, seed = 1)
  it <- rep(c("2PL", "3PL"), each = 5)
  f <- mnlfa_ic(s$dat, pd, ~ g1 + z, itemtype = it, control = ctl)
  expect_identical(f$stage1$guess_est, rep(c(FALSE, TRUE), each = 5))
  expect_output(print(f), "5 3PL (estimated guessing, Beta(5, 17) prior; experimental)", fixed = TRUE)
  gt <- confint(f, "guessing")
  expect_equal(gt$item, colnames(s$dat)[6:10]); expect_true(all(gt$estimated))
  expect_true(all(gt$ci_low > 0 & gt$ci_low < gt$est & gt$est < gt$ci_high & gt$ci_high < 1))
  sb <- summary(f)
  expect_equal(sb$guessing, gt)
  expect_output(print(sb), "Estimated lower asymptotes (guessing) of 3PL items (Wald", fixed = TRUE)
  expect_equal(confint(f, "guessing", level = 0.5)$est, gt$est)
  expect_equal(tail(rownames(vcov(f)), 5), paste0("logit_guessing:i", 6:10))
  fx <- mnlfa_ic(s$dat, pd, ~ g1 + z, itemtype = it, guessing = c(rep(NA, 7), 0.2, 0.2, NA), inference = FALSE,
                 control = ctl)
  expect_identical(fx$stage1$guess_est, c(rep(FALSE, 5), TRUE, TRUE, FALSE, FALSE, TRUE))
  expect_equal(unname(coef(fx, "guessing")[8:9]), c(0.2, 0.2))
  expect_output(print(fx), "guessing 3 estimated, Beta(5, 17) prior, 2 fixed", fixed = TRUE)
  fn <- mnlfa_ic(s$dat, pd, ~ g1 + z, itemtype = it, inference = FALSE,
                 control = mnlfa_control(guessing_prior = NULL))
  expect_output(print(fn), "estimated guessing, no prior", fixed = TRUE)
  cl <- rep(1:40, length.out = s$N)
  fc <- mnlfa_ic(s$dat, pd, ~ g1 + z, itemtype = it, cluster = cl, control = ctl)
  expect_identical(fc$inference$settings$vcov_type, "cluster")
  expect_true(all(confint(fc, "guessing")$se > 0))
  fw <- infer(fc, cluster_method = "wild")
  gw <- confint(fw, "guessing")
  expect_true(all(gw$ci_low < gw$est & gw$est < gw$ci_high))
  expect_error(confint(fw, "guessing", level = 0.9), "inference level")
  expect_output(print(summary(fw)), "of 3PL items (bootstrap", fixed = TRUE)
  w <- stats::runif(s$N, 1, 2); school <- rep(1:40, each = s$N / 40)
  Rw <- ilsa_replicates(w, (school + 1) %/% 2, (school + 1) %% 2)
  fr <- mnlfa_ic(s$dat, pd, ~ g1 + z, itemtype = it, weights = w, replicate_weights = Rw, control = ctl)
  expect_identical(fr$inference$settings$vcov_type, "replicate")
  expect_true(all(is.finite(confint(fr, "guessing")$se)))
  r2 <- .restore_stage1_fit(.compact_stage1_fit(fc$stage1))
  expect_equal(r2$vcov, fc$stage1$vcov, tolerance = 1e-10)
  expect_identical(r2$guess_est, fc$stage1$guess_est)
  expect_error(infer(f, guessing_prior = NULL), "need a new fit")
  expect_error(mnlfa_control(guessing_prior = c(0.5, 2)), "two numbers >= 1")
  expect_error(confint(mnlfa_ic(s$dat, pd, ~ g1, inference = FALSE, control = ctl), "guessing"), "no 3PL items")
})

test_that("simulate_mnlfa_ic(guessing =) generates 3PL data", {
  pd <- data.frame(g = rep(0:1, 300))
  args <- list(pd, ~ g, slopes = rep(1.5, 6), intercepts = seq(-1, 1, length.out = 6), impact = 0.3, seed = 4)
  s0 <- do.call(simulate_mnlfa_ic, args)
  sna <- do.call(simulate_mnlfa_ic, c(args, list(guessing = NA)))
  expect_identical(sna$responses, s0$responses)                   # no asymptote: the 2PL draws
  expect_null(s0$truth$guessing)
  g <- c(rep(0.25, 3), rep(NA, 3))
  s3 <- do.call(simulate_mnlfa_ic, c(args, list(guessing = g)))
  ref <- .simulate_itemcov_data(s3$x, rep(1.5, 6), seq(-1, 1, length.out = 6), NULL, NULL, matrix(0, 6, 1),
                                0.3, 0, seed = 4, guess = g)
  expect_identical(unname(s3$responses), ref$dat)
  expect_equal(unname(s3$truth$guessing), g)
  expect_true(all(colMeans(s3$responses)[1:3] > colMeans(s0$responses)[1:3]))
  expect_error(do.call(simulate_mnlfa_ic, c(args, list(guessing = c(0.2, 0.2)))), "length 1 or 6")
  expect_error(do.call(simulate_mnlfa_ic, c(args, list(guessing = 1))), "[0, 1)", fixed = TRUE)
})

test_that("a guessing prior with its mode at 0 or 1 starts at the prior mean", {
  expect_equal(.guess_start(c(1, 5)), 1 / 6)
  expect_equal(.guess_start(c(5, 1)), 5 / 6)
  expect_equal(.guess_start(c(5, 17)), 0.2)
  expect_equal(.guess_start(c(1, 1)), 0.2)
})

test_that("a singular information matrix gives an NA covariance, not an error", {
  info <- diag(c(1, 1, 0)); info[3, 3] <- 0
  expect_true(all(is.na(.cov_inverse(info))))
  expect_true(.vcov_singular(list(vcov = .cov_inverse(info))))
  expect_false(.vcov_singular(list(vcov = diag(2))))
  skip_on_cran()
  # maximum likelihood with asymptotes running to 0: the fit is returned with
  # its estimates, a warning, an NA covariance and no inference
  sim <- simulate_mnlfa_ic(data.frame(g = rep(0:1, 500)), ~ g, slopes = rep(1.3, 10),
                           intercepts = seq(-1, 1, length.out = 10), impact = 0.3, guessing = 0.15, seed = 8)
  w <- character(0)
  fit <- withCallingHandlers(
    mnlfa_ic(sim$responses, sim$person_data, ~ g, itemtype = "3PL", control = mnlfa_control(guessing_prior = NULL)),
    warning = function(cond) { w <<- c(w, conditionMessage(cond)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("information matrix is singular", w)))
  expect_true(all(is.na(vcov(fit))))
  expect_null(fit$inference)
  expect_false(anyNA(coef(fit)))
  expect_true(any(grepl("singular", utils::capture.output(print(fit)))))
  expect_error(summary(fit), "information matrix is singular")
  expect_error(infer(fit), "information matrix is singular")
})
