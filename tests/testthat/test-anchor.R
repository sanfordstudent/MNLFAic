# Automatic Stage-1 anchor.
# The anchor is bookkeeping: the maximum likelihood, the anchor-invariant
# parameters and their SEs, and every Stage-2 result must agree with an
# anchor-1 fit whenever both reach the optimum.

# Stage-3 results from two anchors agree (up to the Stage-1 convergence
# tolerance). Residuals that are zero by construction are compared by their
# estimates only.
expect_anchor_free <- function(i1, i2, tol = 1e-3) {
  cols <- c("est", "se", "ci_low", "ci_high", "p")
  for (tab in c("impact", "gamma", "category_effects"))
    if (!is.null(i1[[tab]])) expect_equal(i1[[tab]][, cols], i2[[tab]][, cols], tolerance = tol)
  for (tab in c("residual", "total")) {
    a <- i1[[tab]]; b <- i2[[tab]]
    expect_equal(a$est, b$est, tolerance = tol)
    expect_equal(a$se, b$se, tolerance = tol)
    expect_equal(a$ci_low, b$ci_low, tolerance = tol)
    # p-values: draws in which a cell's residual is exactly 0 tie with the
    # estimate, and `>` decides such ties by round-off
    nz <- abs(a$est) > 1e-8
    expect_lt(max(abs(a$p[nz] - b$p[nz])), 0.05)
  }
  expect_identical(i1$residual$flag, i2$residual$flag)
}

anchor_setup <- function() {
  set.seed(51)
  J <- 25; K <- 2; N <- 2000
  items <- data.frame(aoa = stats::rnorm(J, 7, 1.5), pos = sample(c("noun", "verb", "adjective"), J, TRUE))
  des <- .build_item_design(items, continuous = "aoa", categorical = "pos", omit = list(pos = "noun"), standardize = TRUE)
  x <- cbind(female = stats::rbinom(N, 1, 0.5), age = as.vector(scale(stats::rnorm(N))))
  lam <- stats::runif(J, 0.8, 2); nu0 <- stats::rnorm(J, 0, 1); nu0[1] <- 3.5            # item 1: easy ...
  eps <- matrix(0, J, K); eps[1, 1] <- -1.2; eps[c(6, 12), 1] <- c(0.5, -0.5); eps[c(9, 20), 2] <- c(0.4, -0.3)
  gam <- cbind(c(0.05, -0.1, 0.05), c(0, 0.05, -0.05))                                     # ... and much easier for girls
  sim <- .simulate_itemcov_data(x, lam, nu0, des$W, gam, eps, c(0.1, 0.5), c(-0.1, 0.1), seed = 52)
  st <- list(a = rep(1, J), b = stats::qlogis(pmin(pmax(colMeans(sim$dat), .01), .99)), g = matrix(0, J, K),
             beta = c(0, 0), eta = c(0, 0))
  f <- x[, "female"] == 1
  cells <- pmin(colSums(sim$dat[f, ] == 0), colSums(sim$dat[!f, ] == 0), colSums(sim$dat[f, ] == 1), colSums(sim$dat[!f, ] == 1))
  list(J = J, K = K, des = des, x = x, sim = sim, st = st, f = f, cells = cells)
}

test_that("automatic anchor avoids a nearly separated item and weakly discriminating items", {
  s <- anchor_setup()
  a <- .choose_stage1_anchor(s$sim$dat, s$x)
  r_rest <- .item_rest_correlation(s$sim$dat)
  elig <- r_rest >= stats::median(r_rest)
  expect_false(a == 1)
  expect_true(elig[a])
  expect_equal(s$cells[a], max(s$cells[elig]))
  # A balanced but uninformative item (the Kim et al. case) is screened out.
  dat2 <- s$sim$dat; dat2[, 2] <- 0
  set.seed(53)
  for (grp in list(which(s$f), which(!s$f))) dat2[sample(grp, floor(length(grp) / 2)), 2] <- 1
  cells2 <- pmin(colSums(dat2[s$f, ] == 0), colSums(dat2[!s$f, ] == 0), colSums(dat2[s$f, ] == 1), colSums(dat2[!s$f, ] == 1))
  expect_equal(which.max(cells2), 2)                # the count rule alone would pick it
  expect_false(.choose_stage1_anchor(dat2, s$x) == 2)
  dna <- s$sim$dat; set.seed(54); dna[sample(length(dna), 500)] <- NA
  expect_false(anyNA(.item_rest_correlation(dna)))
})

test_that("anchor 1 vs. automatic anchor: same optimum, same invariant quantities", {
  skip_on_cran()
  s <- anchor_setup()
  f1 <- suppressWarnings(.fit_stage1(s$sim$dat, s$x, s$st, anchor = 1))
  fa <- .fit_stage1(s$sim$dat, s$x, s$st)
  ix <- .stage1_index(s$J, s$K)
  se <- function(ff) sqrt(diag(solve(ff$info)))
  s1 <- se(f1); sa <- se(fa)
  expect_identical(f1$anchor, 1L)
  expect_true(fa$convergence$converged && fa$convergence$em_fallbacks == 0)
  expect_lt(abs(f1$loglik - fa$loglik), 1e-4)
  expect_true(all(fa$gamma.mat[fa$anchor, ] == 0))
  expect_equal(f1$alpha.vec, fa$alpha.vec, tolerance = 1e-4)
  expect_equal(f1$beta.vec, fa$beta.vec, tolerance = 1e-4)
  expect_lt(max(abs(sa[c(ix$a, ix$b)] / s1[c(ix$a, ix$b)] - 1)), 1e-3)
  expect_equal(f1$eta, fa$eta, tolerance = 1e-4)
  expect_lt(max(abs(sa[ix$eta] / s1[ix$eta] - 1)), 1e-3)
  p1 <- .ml1_itemcov(f1$gamma.mat, f1$alpha.vec, f1$beta, s$des$W)
  pa <- .ml1_itemcov(fa$gamma.mat, fa$alpha.vec, fa$beta, s$des$W)
  expect_equal(p1$alpha, pa$alpha, tolerance = 1e-4)
  expect_equal(unlist(p1$gamma), unlist(pa$gamma), tolerance = 1e-4)
  expect_equal(p1$eps, pa$eps, tolerance = 1e-4)
  # Stage 3: the draws are made in centered difficulty coordinates, so the same
  # seed gives the same results for both anchors (up to the Stage-1
  # convergence tolerance), for every centering and both forms.
  for (args in list(list(), list(center = "estimate"), list(center = "null"), list(metric = "logit"))) {
    i1 <- do.call(.dif_inference_itemcov, c(list(f1, s$des$W, s$des, M = 2000, seed = 9), args))
    ia <- do.call(.dif_inference_itemcov, c(list(fa, s$des$W, s$des, M = 2000, seed = 9), args))
    expect_anchor_free(i1, ia)
  }
})

test_that("centered difficulty coordinates: Jacobian, square root, wild draws", {
  set.seed(61)
  J <- 8; K <- 2; D <- 2 * K + 2 * J + (J - 1) * K
  lam <- stats::runif(J, 0.5, 2); nu <- matrix(stats::rnorm(J * K), J, K); nu[3, ] <- 0
  beta <- c(0.2, -0.1)
  p0 <- c(beta, c(0, 0), lam, stats::rnorm(J), as.vector(t(nu[-3, ])))   # anchor 3: the other items' DIF, row-major
  phi_fun <- function(p) {
    ix <- .stage1_index(J, K)
    g <- matrix(0, J, K); g[setdiff(1:J, 3), ] <- matrix(p[ix$g], J - 1, K, byrow = TRUE)
    .phi_of(p[ix$beta], p[ix$a], g)
  }
  A <- .phi_jacobian(lam, nu, 3, D)
  Afd <- sapply(seq_len(D), function(k) { e <- numeric(D); e[k] <- 1e-6; (phi_fun(p0 + e) - phi_fun(p0 - e)) / 2e-6 })
  expect_lt(max(abs(A - Afd)), 1e-7)
  # centered DIF sums to zero over items; beta~ + mean shift is beta
  ph <- .phi_of(beta, lam, nu); ip <- .phi_index(J, K)
  expect_lt(max(abs(colSums(matrix(ph[ip$d], J, K)))), 1e-12)
  # symmetric square root: S S = P V P, S symmetric, and the centered directions get no noise
  B <- matrix(stats::rnorm(D * D), D); V <- A %*% crossprod(B) %*% t(A)
  S <- .phi_sqrt(V, J, K)
  expect_equal(S, t(S), tolerance = 1e-12)
  expect_equal(S %*% S, V, tolerance = 1e-8)
  expect_lt(max(abs(colSums(matrix((matrix(stats::rnorm(5 * nrow(S)), 5) %*% S)[1, ip$d], J, K)))), 1e-10)
})

test_that("the cluster-robust and wild cluster bootstraps are anchor-free too", {
  skip_on_cran()
  s <- anchor_setup()
  cl <- rep(seq_len(100), each = nrow(s$x) / 100)
  f1 <- suppressWarnings(.fit_stage1(s$sim$dat, s$x, s$st, anchor = 1, cluster = cl))
  f9 <- suppressWarnings(.fit_stage1(s$sim$dat, s$x, s$st, anchor = 9, cluster = cl))
  for (cm in c("wild", "sandwich")) {
    i1 <- .dif_inference_itemcov(f1, s$des$W, s$des, M = 1000, seed = 3, cluster_method = cm)
    i9 <- .dif_inference_itemcov(f9, s$des$W, s$des, M = 1000, seed = 3, cluster_method = cm)
    expect_anchor_free(i1, i9)
  }
})

test_that("tied slopes: Stage 2 takes the midpoint of the solutions, whatever the anchor", {
  set.seed(71)
  J <- 10; K <- 2
  lam <- rep(1.3, J)
  d <- matrix(stats::rnorm(J * K), J, K); beta <- c(0.2, -0.3)
  anchored <- function(a) list(nu = -lam * (d - rep(1, J) %o% d[a, ]), beta = beta - d[a, ])
  W <- cbind(a = rep(c(0, 1), 5), b = rep(c(0, 0, 1, 1, 0), 2))
  for (Wx in list(NULL, W)) {
    r <- lapply(c(1, 4, 7), function(a) { s <- anchored(a); .ml1_itemcov(s$nu, lam, s$beta, Wx) })
    expect_true(all(r[[1]]$nonunique))
    for (k in 2:3) {
      expect_equal(r[[k]]$alpha, r[[1]]$alpha, tolerance = 1e-10)
      expect_equal(r[[k]]$eps, r[[1]]$eps, tolerance = 1e-10)
      expect_equal(unlist(r[[k]]$gamma), unlist(r[[1]]$gamma), tolerance = 1e-10)
    }
    if (is.null(Wx)) {        # the midpoint of the two middle difficulty DIF values
      mid <- apply(d, 2, function(v) mean(sort(v)[J / 2 + 0:1]))
      expect_equal(unname(r[[1]]$alpha), beta - mid, tolerance = 1e-10)
    } else {                  # an LAD solution
      s <- anchored(1); X <- cbind(lam, lam * W)
      for (c in 1:K) {
        b <- c(r[[1]]$delta[c], -r[[1]]$gamma[[c]])          # difficulty metric reports -gamma
        b_rq <- suppressWarnings(quantreg::rq.fit(X, s$nu[, c], tau = 0.5))$coefficients
        expect_equal(sum(abs(s$nu[, c] - X %*% b)), sum(abs(s$nu[, c] - X %*% b_rq)), tolerance = 1e-10)
      }
    }
  }
})

test_that("1PL: Stage 2 and Stage 3 are anchor-free, with a note on the tie", {
  skip_on_cran()
  sim <- simulate_mnlfa_ic(data.frame(g = rep(0:1, 400), z = stats::rnorm(800)), ~ g + z,
                           slopes = rep(1.2, 12), intercepts = seq(-1, 1, length.out = 12),
                           impact = c(0.3, 0.2), residual_dif = cbind(c(0.6, rep(0, 11)), 0), seed = 72)
  fits <- lapply(c(1, 6), function(a)
    mnlfa_ic(sim$responses, sim$person_data, ~ g + z, itemtype = "1PL",
             control = mnlfa_control(anchor = a, M = 500, n_pilot = 200, seed = 1)))
  expect_true(all(fits[[1]]$stage2$nonunique))
  expect_equal(fits[[1]]$stage2$alpha, fits[[2]]$stage2$alpha, tolerance = 1e-4)
  expect_anchor_free(fits[[1]]$inference, fits[[2]]$inference)
  out <- utils::capture.output(summary(fits[[1]]))
  expect_true(any(grepl("Stage-2 solution was not unique for g, z", out, fixed = TRUE)))
})
