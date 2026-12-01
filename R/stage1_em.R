# Stage 1 building blocks with adaptive Gauss-Hermite quadrature.
#
# Model (anchored; item 1 = the anchor in the fitted order, its DIF fixed at 0):
#   logit P(y_ij = 1 | theta) = a_j theta + b_j + x_i' g_j,
#   theta_i ~ N(x_i' beta, exp(x_i' eta)).
# Adaptive quadrature centers the nodes at each person's posterior mode m_i and
# scales them by the posterior curvature s_i:
#   int f_i(theta) dtheta ~= sqrt(2) s_i sum_l w_l exp(z_l^2) f_i(m_i + sqrt(2) s_i z_l),
# with f_i(theta) = P(y_i | theta) N(theta; mu_i, sigma_i^2). Posterior weights
# q_il are proportional to w_l exp(z_l^2) f_i(theta_il). Everything downstream
# (item M-step, score, Louis information) needs only the node matrix Theta and
# the weights q. Missing responses (NA) contribute nothing.
#
# Sampling weights w (one per person; default 1) multiply each person's
# contribution to the log-likelihood, so they enter as w_i q_il wherever
# posterior expectations are summed over persons (M-steps, score, Louis
# information); q itself stays the posterior. With w = 1 every result is
# unchanged to the last bit.
#
# 3PL items (experimental) have a fixed lower asymptote c_j:
#   P(y_ij = 1 | theta) = c_j + (1 - c_j) plogis(e_ij),  e_ij = a_j theta + b_j + x_i' g_j.
# `guess` is NULL (no 3PL items) or a J-vector with c_j for 3PL items and NA
# for the others. The link is not canonical, so (.resp_terms()) the
# complete-data score in e is (y - P) s / P (s = plogis(e)) rather than
# y - P, and the negative complete-data Hessian depends on y. Items without an
# asymptote use the canonical logistic terms, computed exactly as before.

# Response terms at linear predictors e (N x J): P, R (complete-data score in
# e), and with hessian = TRUE, V (negative complete-data Hessian in e, used by
# the Louis information) and F (Fisher's expected weight, positive; used by
# the M-step and the posterior mode). All are multiplied by obs. For a 3PL item,
# with s = plogis(e) and P = c + (1 - c) s:
#   R = (y - P) s / P,
#   F = (1 - c) s^2 (1 - s) / P,
#   V = F - (y - P) c s (1 - s) / P^2.
.resp_terms <- function(e, y0, obs, guess = NULL, hessian = FALSE) {
  P <- stats::plogis(e)
  out <- list(P = P, R = (y0 - P) * obs)
  if (hessian) out$V <- out$F <- P * (1 - P) * obs
  j3 <- if (is.null(guess)) integer(0) else which(!is.na(guess))
  if (length(j3) == 0) return(out)
  cg <- rep(guess[j3], each = nrow(e))
  s  <- P[, j3, drop = FALSE]
  P3 <- cg + (1 - cg) * s
  r  <- y0[, j3, drop = FALSE] - P3
  o3 <- obs[, j3, drop = FALSE]
  out$P[, j3] <- P3
  out$R[, j3] <- r * s / P3 * o3
  if (hessian) {
    Fw <- (1 - cg) * s^2 * (1 - s) / P3
    out$F[, j3] <- Fw * o3
    out$V[, j3] <- (Fw - r * cg * s * (1 - s) / P3^2) * o3
  }
  out
}

# Terms for estimated asymptotes, in their logit g_j = logit(c_j), for the
# items in `gest` (logical J-vector; columns in item order). With s = plogis(e),
# P = c + (1 - c) s, Q = 1 - P = (1 - c)(1 - s), k = c (1 - c), the
# derivatives of P are P_e = (1 - c) s (1 - s), P_g = (1 - s) k,
# P_ee = P_e (1 - 2 s), P_eg = -s (1 - s) k, P_gg = (1 - s) k (1 - 2 c), and
# with l_P = (y - P) / (P Q) and A = y / P^2 + (1 - y) / Q^2:
#   Rg  = l_P P_g = (y - P) c / P                (complete-data score in g)
#   Vxy = A P_x P_y - l_P P_xy                   (negative complete-data Hessian)
#   Fxy = P_x P_y / (P Q)                        (Fisher's weight)
# for (x, y) = (e, g) and (g, g). All N x n_est, times obs.
.resp_guess_terms <- function(e, y0, obs, guess, gest, hessian = FALSE) {
  je <- which(gest)
  N <- nrow(e)
  cg <- rep(guess[je], each = N)
  e  <- e[, je, drop = FALSE]; y <- y0[, je, drop = FALSE]; o <- obs[, je, drop = FALSE]
  s  <- stats::plogis(e); s1 <- stats::plogis(-e)
  P  <- cg + (1 - cg) * s; Q <- (1 - cg) * s1
  k  <- cg * (1 - cg)
  out <- list(Rg = (y - P) * cg / P * o)
  if (hessian) {
    lP <- (y - P) / (P * Q)
    A  <- y / P^2 + (1 - y) / Q^2
    Pe <- (1 - cg) * s * s1; Pg <- s1 * k
    out$Veg <- (A * Pe * Pg + lP * s * s1 * k) * o
    out$Vgg <- (A * Pg^2 - lP * Pg * (1 - 2 * cg)) * o
    out$Feg <- Pe * Pg / (P * Q) * o
    out$Fgg <- Pg^2 / (P * Q) * o
  }
  out
}

# Beta(alpha, beta) prior on estimated asymptotes c (prior = c(alpha, beta),
# or NULL: none, plain maximum likelihood). In terms of g = logit(c): log
# density (no Jacobian; the estimate is the posterior mode of c), its gradient
# in g and its negative second derivative in g, per item.
.guess_prior_terms <- function(c, prior) {
  if (is.null(prior)) return(list(lp = 0 * c, grad = 0 * c, nhess = 0 * c))
  a1 <- prior[1] - 1; b1 <- prior[2] - 1
  list(lp = (if (a1 != 0) a1 * log(c) else 0) + (if (b1 != 0) b1 * log1p(-c) else 0),
       grad = a1 * (1 - c) - b1 * c,
       nhess = (a1 + b1) * c * (1 - c))
}

# Start value of estimated asymptotes: the prior mode, or 0.2 without a prior
# (or with a flat one). A prior with alpha = 1 or beta = 1 has its mode at 0
# or 1, outside the parameter space; it starts at the prior mean instead.
.guess_start <- function(prior) {
  if (is.null(prior) || sum(prior) <= 2) return(0.2)
  if (any(prior == 1)) return(prior[1] / sum(prior))
  (prior[1] - 1) / (sum(prior) - 2)
}

# M-step for estimated asymptotes: Fisher-scoring steps in g = logit(c) per
# item, items and nodes fixed, with step halving on each item's expected
# complete-data log-likelihood plus its log prior.
.mstep_guess <- function(a, b, g, x, dat, q, Theta, guess, gest, prior, n_newton = 2, w = NULL) {
  if (!is.null(w)) q <- w * q
  N <- nrow(dat); je <- which(gest)
  obs <- !is.na(dat); y0 <- ifelse(obs, dat, 0)
  lin0 <- rep(1, N) %*% t(b) + x %*% t(g)
  objective <- function(gs) .q_items(a, b, g, x, dat, Theta, q, gs)[je] + .guess_prior_terms(gs[je], prior)$lp
  Oold <- objective(guess)
  for (it in seq_len(n_newton)) {
    G <- numeric(length(je)); H <- numeric(length(je))
    for (l in seq_len(ncol(Theta))) {
      gt <- .resp_guess_terms(outer(Theta[, l], a) + lin0, y0, obs, guess, gest, hessian = TRUE)
      G <- G + colSums(q[, l] * gt$Rg); H <- H + colSums(q[, l] * gt$Fgg)
    }
    pr <- .guess_prior_terms(guess[je], prior)
    step <- (G + pr$grad) / (H + pr$nhess)
    step[!is.finite(step)] <- 0
    step <- pmax(pmin(step, 2), -2)
    gl <- stats::qlogis(guess[je]); frac <- rep(1, length(je))
    for (h in 0:10) {
      gs <- guess; gs[je] <- stats::plogis(gl + frac * step)
      Onew <- objective(gs)
      bad <- !is.finite(Onew) | Onew < Oold - 1e-10
      if (!any(bad) || h == 10) break
      frac[bad] <- frac[bad] / 2
    }
    frac[bad] <- 0
    guess[je] <- stats::plogis(gl + frac * step)
    Oold <- objective(guess)
  }
  guess
}

# Log-likelihood contributions (N x J, times obs) at linear predictors e.
.resp_loglik <- function(e, y0, obs, guess = NULL) {
  ll <- (y0 * stats::plogis(e, log.p = TRUE) + (1 - y0) * stats::plogis(-e, log.p = TRUE)) * obs
  j3 <- if (is.null(guess)) integer(0) else which(!is.na(guess))
  if (length(j3) == 0) return(ll)
  cg <- rep(guess[j3], each = nrow(e)); e3 <- e[, j3, drop = FALSE]; y3 <- y0[, j3, drop = FALSE]
  ll[, j3] <- (y3 * log(cg + (1 - cg) * stats::plogis(e3)) +
                 (1 - y3) * (log1p(-cg) + stats::plogis(-e3, log.p = TRUE))) * obs[, j3, drop = FALSE]
  ll
}

# Posterior mode and curvature scale of theta for every person, by Newton's
# method (the log-posterior is strictly concave; steps capped at 1). With 3PL
# items it need not be concave, and the steps use Fisher's weight (scoring).
.posterior_mode <- function(a, lin0, x, obs, y0, beta, eta, start = NULL,
                            tol = 1e-8, max_iter = 100, guess = NULL) {
  mu <- as.vector(x %*% beta); s2 <- as.vector(exp(x %*% eta))
  m  <- if (is.null(start)) mu else start
  for (it in seq_len(max_iter)) {
    rt   <- .resp_terms(outer(m, a) + lin0, y0, obs, guess, hessian = TRUE)
    grad <- as.vector(rt$R %*% a) - (m - mu) / s2
    info <- as.vector(rt$F %*% (a^2)) + 1 / s2
    step <- pmax(pmin(grad / info, 1), -1)
    m    <- m + step
    if (max(abs(step)) < tol) break
  }
  rt   <- .resp_terms(outer(m, a) + lin0, y0, obs, guess, hessian = TRUE)
  info <- as.vector(rt$F %*% (a^2)) + 1 / s2
  list(mode = m, scale = 1 / sqrt(info), iterations = it)
}

# Adaptive E-step. Returns list(q = N x n posterior weights, loglik, loglik_i,
# Theta = N x n nodes, mode = posterior modes for warm starts).
.estep_aq <- function(a, b, g, x, dat, beta, eta, n_nodes = 21, start = NULL, w = NULL, guess = NULL) {
  N <- nrow(dat)
  if (is.null(w)) w <- rep(1, N)
  rule <- .gauss_hermite(n_nodes)
  obs  <- !is.na(dat); y0 <- ifelse(obs, dat, 0)
  lin0 <- rep(1, N) %*% t(b) + x %*% t(g)
  pm   <- .posterior_mode(a, lin0, x, obs, y0, beta, eta, start, guess = guess)
  mu   <- as.vector(x %*% beta); sd_i <- sqrt(as.vector(exp(x %*% eta)))
  Theta <- pm$mode + sqrt(2) * pm$scale %o% rule$z
  L <- matrix(0, N, n_nodes)                                 # log f_i(theta_il)
  for (l in seq_len(n_nodes)) {
    e <- outer(Theta[, l], a) + lin0
    L[, l] <- rowSums(.resp_loglik(e, y0, obs, guess)) +
              stats::dnorm(Theta[, l], mu, sd_i, log = TRUE)
  }
  Lw  <- L + rep(1, N) %*% t(rule$logw)
  mx  <- apply(Lw, 1, max)
  ew  <- exp(Lw - mx)
  tot <- rowSums(ew)
  ll_i <- log(sqrt(2) * pm$scale) + mx + log(tot)
  list(q = ew / tot, loglik = sum(w * ll_i), loglik_i = ll_i, Theta = Theta, mode = pm$mode)
}

# Expected complete-data log-likelihood of each item (J-vector).
.q_items <- function(a, b, g, x, dat, Theta, q, guess = NULL) {
  N <- nrow(dat); obs <- !is.na(dat); y0 <- ifelse(obs, dat, 0)
  lin0 <- rep(1, N) %*% t(b) + x %*% t(g)
  j3 <- if (is.null(guess)) integer(0) else which(!is.na(guess))
  out <- numeric(ncol(dat))
  for (l in seq_len(ncol(Theta))) {
    eta_l <- outer(Theta[, l], a) + lin0
    ll <- y0 * eta_l - log1p(exp(-abs(eta_l))) - pmax(eta_l, 0)
    if (length(j3))                          # 3PL items
      ll[, j3] <- .resp_loglik(eta_l[, j3, drop = FALSE], y0[, j3, drop = FALSE], obs[, j3, drop = FALSE], guess[j3])
    out <- out + colSums(q[, l] * obs * ll)
  }
  out
}

# Item M-step: `n_newton` Newton steps on each item's expected complete-data
# log-likelihood, all items at once, with per-item step halving so that no
# item's objective decreases. Item 1 (the anchor) has g fixed at 0.
# With 1PL items (onepl), their intercepts and DIF take per-item Newton steps
# with the slope held fixed, and their common slope one Newton step from the
# gradient and curvature summed over them; the 1PL items share one step
# fraction, halved until their total objective does not decrease.
#
# 3PL items take Fisher-scoring steps (Fisher's weight instead of the
# negative Hessian, which need not be positive definite).
.mstep_items <- function(a, b, g, x, dat, q, Theta, n_newton = 2, w = NULL, onepl = NULL, guess = NULL) {
  N <- nrow(dat); J <- ncol(dat); K <- ncol(x); m <- 2 + K
  if (!is.null(w)) q <- w * q                # weighted posterior counts
  one <- !is.null(onepl) && any(onepl)
  obs <- !is.na(dat); y0 <- ifelse(obs, dat, 0)
  pairs <- which(upper.tri(diag(m), diag = TRUE), arr.ind = TRUE)   # (u, v), u <= v
  Qold  <- .q_items(a, b, g, x, dat, Theta, q, guess)
  for (it in seq_len(n_newton)) {
    lin0 <- rep(1, N) %*% t(b) + x %*% t(g)
    G <- matrix(0, m, J)                   # gradient, rows = (a, b, g_1..g_K)
    H <- matrix(0, nrow(pairs), J)         # negative Hessian, upper triangle
    for (l in seq_len(ncol(Theta))) {
      th <- Theta[, l]
      if (is.null(guess)) {
        P  <- stats::plogis(outer(th, a) + lin0)
        R  <- (y0 - P) * obs
        V  <- P * (1 - P) * obs
      } else {
        rt <- .resp_terms(outer(th, a) + lin0, y0, obs, guess, hessian = TRUE)
        R  <- rt$R; V <- rt$F
      }
      Z  <- cbind(th, 1, x)
      G  <- G + crossprod(q[, l] * Z, R)
      Zp <- q[, l] * Z[, pairs[, 1], drop = FALSE] * Z[, pairs[, 2], drop = FALSE]
      H  <- H + crossprod(Zp, V)
    }
    step <- matrix(0, m, J)
    for (j in seq_len(J)) {
      Hj <- matrix(0, m, m); Hj[pairs] <- H[, j]; Hj[pairs[, 2:1]] <- H[, j]
      free <- if (j == 1) 1:2 else 1:m
      if (one && onepl[j]) free <- free[-1]  # slope held fixed: common step below
      step[free, j] <- tryCatch(solve(Hj[free, free], G[free, j]), error = function(e) 0)
    }
    if (one) {                               # common slope of the 1PL items
      h_aa <- sum(H[which(pairs[, 1] == 1 & pairs[, 2] == 1), onepl])
      step[1, onepl] <- if (h_aa > 0) sum(G[1, onepl]) / h_aa else 0
    }
    frac <- rep(1, J)
    for (h in 0:10) {
      a_n <- a + frac * step[1, ]; b_n <- b + frac * step[2, ]
      g_n <- g + t(step[3:m, , drop = FALSE]) * frac
      Qnew <- .q_items(a_n, b_n, g_n, x, dat, Theta, q, guess)
      bad <- Qnew < Qold - 1e-10
      if (one) bad[onepl] <- sum(Qnew[onepl]) < sum(Qold[onepl]) - 1e-10
      if (!any(bad) || h == 10) break
      frac[bad] <- frac[bad] / 2
    }
    frac[bad] <- 0                          # give up on items that still decrease
    a <- a + frac * step[1, ]; b <- b + frac * step[2, ]
    g <- g + t(step[3:m, , drop = FALSE]) * frac
    g[1, ] <- 0
    Qold <- .q_items(a, b, g, x, dat, Theta, q, guess)
  }
  list(a = a, b = b, g = g)
}

# Structural M-step on fixed nodes: maximize sum_i sum_l q_il log N(theta_il;
# x_i' beta, exp(x_i' eta)). beta given eta: weighted least squares; eta given
# beta: Newton on a concave objective; alternated.
.mstep_struct <- function(x, Theta, q, beta, eta, n_outer = 3, n_inner = 10, w = NULL) {
  if (is.null(w)) w <- rep(1, nrow(x))
  E1 <- rowSums(q * Theta)
  for (o in seq_len(n_outer)) {
    s2   <- as.vector(exp(x %*% eta))
    beta <- as.vector(solve(crossprod((x * w) / s2, x), crossprod((x * w) / s2, E1)))
    mu   <- as.vector(x %*% beta)
    V    <- rowSums(q * (Theta - mu)^2)
    for (it in seq_len(n_inner)) {
      r    <- V * exp(-as.vector(x %*% eta))
      grad <- crossprod(x, w * 0.5 * (r - 1))
      hess <- crossprod(x * (w * 0.5 * r), x)
      step <- as.vector(solve(hess, grad))
      eta  <- eta + step
      if (max(abs(step)) < 1e-10) break
    }
  }
  list(beta = beta, eta = eta)
}

# EM with adaptive quadrature. Stops when the largest parameter change is
# below tol, or (with stall_ratio) once EM enters its slow linear crawl: after
# min_iter iterations, the change shrank by less than stall_ratio. EM is only a
# warm start for Newton.
# Estimated asymptotes (gest, with Beta prior `prior`) are held at their start
# values for the first `hold_guess` iterations, then updated by .mstep_guess()
# after the item M-step; their change counts on the logit scale.
.em_aq <- function(a, b, g, x, dat, beta, eta, n_nodes = 21, tol = 0.005,
                   max_iter = 500, stall_ratio = NULL, min_iter = 3, verbose = FALSE, w = NULL, onepl = NULL,
                   guess = NULL, gest = NULL, prior = NULL, hold_guess = 2) {
  t0 <- proc.time()[3]
  J <- ncol(dat); K <- ncol(x)
  g <- if (is.null(dim(g))) matrix(g, J, K) else g
  g[1, ] <- 0
  est_g <- !is.null(gest) && any(gest)
  gl <- function() if (est_g) stats::qlogis(guess[gest]) else NULL
  mode <- NULL; prev_change <- Inf; stop_reason <- "max_iter"
  for (it in seq_len(max_iter)) {
    old <- c(a, b, g, beta, eta, gl())
    es  <- .estep_aq(a, b, g, x, dat, beta, eta, n_nodes, start = mode, w = w, guess = guess)
    mode <- es$mode
    ip  <- .mstep_items(a, b, g, x, dat, es$q, es$Theta, w = w, onepl = onepl, guess = guess)
    st  <- .mstep_struct(x, es$Theta, es$q, beta, eta, w = w)
    a <- ip$a; b <- ip$b; g <- ip$g; beta <- st$beta; eta <- st$eta
    if (est_g && it > hold_guess)
      guess <- .mstep_guess(a, b, g, x, dat, es$q, es$Theta, guess, gest, prior, w = w)
    change <- max(abs(c(a, b, g, beta, eta, gl()) - old))
    if (est_g && it <= hold_guess) change <- max(change, tol)       # not converged while held
    if (verbose) message(sprintf("  EM %3d: loglik %.4f  max change %.2e  (%.1f s)",
                                 it, es$loglik, change, proc.time()[3] - t0))
    if (change < tol) { stop_reason <- "tol"; break }
    if (!is.null(stall_ratio) && it >= min_iter + (if (est_g) hold_guess else 0) &&
        change > stall_ratio * prev_change) {
      stop_reason <- "stalled"; break
    }
    prev_change <- change
  }
  list(beta = beta, eta = eta, alpha.vec = a, beta.vec = b, gamma.mat = g, guess = guess,
       iterations = it, stop_reason = stop_reason, mode = mode)
}
