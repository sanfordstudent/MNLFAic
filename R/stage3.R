# Stage 3: bootstrap inference through the generalized ML1 step.
#
# Chen et al.'s (2023) Algorithm 2, a parametric bootstrap, with Stage 2
# replaced by .ml1_itemcov():
#   1. draw M perturbations Z_m of the impact, slopes and DIF in centered
#      difficulty coordinates phi (below), from N(0, A V A'), A the Jacobian
#      of phi and V = I^{-1} (or the cluster-robust covariance; then a
#      multivariate t with G - 1 df by default), or, with
#      cluster_method = "wild", by mapping the score wild cluster bootstrap
#      (.wild_cluster_draws()) or its replicate-weight analogue
#      (.wild_replicate_draws()) with A. Chen et al. draw the anchored
#      Stage-1 parameters themselves, which makes the results depend
#      (slightly) on the anchor; draws = "anchored" keeps that for
#      reproducing their algorithm;
#   2. apply Stage 2 to center + Z_m;
#   3. e_m = G(center + Z_m) - G(center) for every output quantity G;
#   4. intervals, p-values and SEs from the e_m.
# center = "threshold" (default): the estimates, except that residual DIF
#   smaller than threshold_z bootstrap SEs (from a pilot of estimate-centered
#   draws) is moved exactly onto the fitted plane (Fang & Santos's selection
#   estimator of the directional derivative).
# center = "estimate": the estimates (Chen et al.'s paper).
# center = "null": DIF centered at zero for every item (Chen et al.'s code).
# Interval rule: est - (upper, lower) quantiles of e for "estimate"/"threshold";
# est + (lower, upper) for "null". p-value: mean(|e| >= |est|): a draw exactly
# as extreme counts, e.g. one in which a residual is exactly 0 (Stage 2 sets
# residuals on the fitted plane to exactly 0), so an estimate of 0 has p = 1.

# Apply Stage 2 to every draw. Returns a list of M-row matrices.
.stage2_on_draws <- function(noise, nu_center, lambda_center, alpha_center, W, metric, J, K, anchor = 1) {
  ix <- .stage1_index(J, K)
  M  <- nrow(noise)
  out <- NULL
  n_nonunique <- 0
  for (m in seq_len(M)) {
    nu_m <- nu_center
    nu_m[-anchor, ] <- nu_m[-anchor, ] + matrix(noise[m, ix$g], J - 1, K, byrow = TRUE)   # anchor fixed
    lam_m <- lambda_center + noise[m, ix$a]
    al_m  <- alpha_center + noise[m, ix$beta]
    r <- .ml1_itemcov(nu_m, lam_m, al_m, W, metric)
    g_flat <- unlist(r$gamma, use.names = TRUE)
    if (is.null(out)) {
      out <- list(eps = matrix(0, M, J * K), nu_total = matrix(0, M, J * K),
                  gamma = matrix(0, M, length(g_flat), dimnames = list(NULL, names(g_flat))),
                  delta = matrix(0, M, K), alpha = matrix(0, M, K))
      if (metric == "difficulty") out$eps_logit <- out$total_logit <- matrix(0, M, J * K)
    }
    out$eps[m, ]      <- as.vector(r$eps)        # column-major: items within covariate
    out$nu_total[m, ] <- as.vector(r$nu_total)
    if (metric == "difficulty") {                # the same on the logit scale, for p-values
      out$eps_logit[m, ]   <- as.vector(-lam_m * r$eps)
      out$total_logit[m, ] <- as.vector(-lam_m * r$nu_total)
    }
    out$gamma[m, ] <- g_flat
    out$delta[m, ] <- r$delta
    out$alpha[m, ] <- r$alpha
    n_nonunique <- n_nonunique + any(r$nonunique)
  }
  out$nonunique_rate <- n_nonunique / M
  out
}

# ── Draws in centered difficulty coordinates ───────────────────────────────
# The anchored Stage-1 parameters (beta, lambda, nu) change nonlinearly with
# the anchor: nu_j -> nu_j - lambda_j nu_b / lambda_b. On the difficulty scale,
# d_jc = -nu_jc / lambda_j, a change of anchor is a translation, d -> d - d_b
# and beta -> beta - d_b, which Stage 2 removes. Centering d over items
# (and moving beta with it) removes the anchor altogether:
#   phi = (beta~, lambda, d~),  d~_jc = d_jc - mean_i d_ic,  beta~_c = beta_c - mean_i d_ic,
# with d~ stored column-major (items within covariate). Draws are made for phi,
# so the bootstrap is the same, seed for seed, whichever item anchors Stage 1.

# phi from anchored values (nu J x K with the anchor row 0).
.phi_of <- function(beta, lambda, nu) {
  d <- -as.matrix(nu) / lambda
  m <- colMeans(d)
  c(beta - m, lambda, as.vector(d - rep(1, nrow(d)) %o% m))
}

.phi_index <- function(J, K) list(beta = 1:K, a = K + (1:J), d = K + J + seq_len(J * K))

# Jacobian of phi with respect to the full Stage-1 parameter vector (D
# columns, as in .stage1_index(), including any appended asymptotes), at
# slopes lambda and anchored DIF nu.
.phi_jacobian <- function(lambda, nu, anchor, D) {
  J <- length(lambda); K <- ncol(as.matrix(nu))
  ix <- .stage1_index(J, K)
  d <- -as.matrix(nu) / lambda
  B <- matrix(0, J * K, D)                     # rows: d_jc (column-major); d_anchor = 0
  others <- setdiff(seq_len(J), anchor)
  for (c in seq_len(K)) for (i in seq_along(others)) {
    j <- others[i]; r <- (c - 1) * J + j
    B[r, ix$g[(i - 1) * K + c]] <- -1 / lambda[j]
    B[r, ix$a[j]] <- -d[j, c] / lambda[j]
  }
  avg <- kronecker(diag(K), matrix(1 / J, 1, J))   # K x JK: mean over items per covariate
  Eb <- matrix(0, K, D); Eb[cbind(seq_len(K), ix$beta)] <- 1
  Ea <- matrix(0, J, D); Ea[cbind(seq_len(J), ix$a)] <- 1
  rbind(Eb - avg %*% B, Ea, B - kronecker(diag(K), matrix(1, J, 1)) %*% (avg %*% B))
}

# Symmetric square root of a covariance of phi, with the K directions removed
# by the centering (a constant added to one covariate's d~) projected out
# exactly. The symmetric root depends only on the matrix (not on eigenvector
# signs), so equal covariances give equal draws.
.phi_sqrt <- function(V, J, K) {
  V <- (V + t(V)) / 2
  e <- eigen(V, symmetric = TRUE)
  S <- e$vectors %*% (sqrt(pmax(e$values, 0)) * t(e$vectors))
  P <- diag(K + J + J * K)
  pd <- .phi_index(J, K)$d
  P[pd, pd] <- kronecker(diag(K), diag(J) - matrix(1 / J, J, J))
  P %*% S %*% P
}

# Apply Stage 2 to every draw phi_center + Z[m, ]. onepl: items whose slopes
# are tied (the 1PL); their slopes are set exactly equal in each draw, so ties
# stay ties.
.stage2_on_phi <- function(Z, phi_center, W, metric, J, K, onepl = NULL) {
  ip <- .phi_index(J, K)
  tied <- if (!is.null(onepl) && sum(onepl) > 1) which(onepl) else NULL
  M <- nrow(Z)
  out <- NULL
  n_nonunique <- 0
  for (m in seq_len(M)) {
    ph <- phi_center + Z[m, ]
    lam_m <- ph[ip$a]
    if (!is.null(tied)) lam_m[tied] <- mean(lam_m[tied])
    nu_m <- -lam_m * matrix(ph[ip$d], J, K)
    al_m <- ph[ip$beta]
    r <- .ml1_itemcov(nu_m, lam_m, al_m, W, metric)
    g_flat <- unlist(r$gamma, use.names = TRUE)
    if (is.null(out)) {
      out <- list(eps = matrix(0, M, J * K), nu_total = matrix(0, M, J * K),
                  gamma = matrix(0, M, length(g_flat), dimnames = list(NULL, names(g_flat))),
                  delta = matrix(0, M, K), alpha = matrix(0, M, K))
      if (metric == "difficulty") out$eps_logit <- out$total_logit <- matrix(0, M, J * K)
    }
    out$eps[m, ]      <- as.vector(r$eps)
    out$nu_total[m, ] <- as.vector(r$nu_total)
    if (metric == "difficulty") {
      out$eps_logit[m, ]   <- as.vector(-lam_m * r$eps)
      out$total_logit[m, ] <- as.vector(-lam_m * r$nu_total)
    }
    out$gamma[m, ] <- g_flat
    out$delta[m, ] <- r$delta
    out$alpha[m, ] <- r$alpha
    n_nonunique <- n_nonunique + any(r$nonunique)
  }
  out$nonunique_rate <- n_nonunique / M
  out
}

.summarise_draws <- function(est, e, sig, ci_rule, shape = c("equal", "symmetric")) {
  shape <- match.arg(shape)
  lo <- apply(e, 2, stats::quantile, sig / 2, names = FALSE)
  hi <- apply(e, 2, stats::quantile, 1 - sig / 2, names = FALSE)
  qa <- apply(abs(e), 2, stats::quantile, 1 - sig, names = FALSE)    # symmetric (Hong & Li, 2018)
  out <- data.frame(
    est     = est,
    se      = apply(e, 2, stats::sd),
    ci_low  = NA_real_,
    ci_high = NA_real_,
    ci_eq_low   = if (ci_rule == "null") est + lo else est - hi,
    ci_eq_high  = if (ci_rule == "null") est + hi else est - lo,
    ci_sym_low  = est - qa,
    ci_sym_high = est + qa,
    p       = colMeans(abs(e) >= rep(1, nrow(e)) %o% (abs(est) * (1 - 1e-12))))
  out$ci_low  <- if (shape == "equal") out$ci_eq_low  else out$ci_sym_low
  out$ci_high <- if (shape == "equal") out$ci_eq_high else out$ci_sym_high
  out
}

# Score wild cluster bootstrap draws (unrestricted, no refits):
#   Z_m = sqrt(G / (G - 1)) * I^{-1} sum_g w_mg S_g,
# with S_g the cluster sums of the per-person scores (G x D) and w_mg
# independent weights with mean 0 and variance 1. Over the weights,
# Cov(Z_m) is exactly the CR1 sandwich. Weights: Rademacher (+-1), or Webb's
# six-point weights when 2^G < M (too few clusters for M distinct Rademacher
# draws). `weights`: optional M x G weight matrix (for tests).
.wild_weight_type <- function(G, M) if (2^G < M) "webb" else "rademacher"

.wild_weights <- function(M, G) {
  vals <- switch(.wild_weight_type(G, M),
                 rademacher = c(-1, 1),
                 webb = c(-sqrt(3 / 2), -1, -sqrt(1 / 2), sqrt(1 / 2), 1, sqrt(3 / 2)))
  matrix(vals[sample.int(length(vals), M * G, replace = TRUE)], M, G)
}

.wild_cluster_draws <- function(cluster_scores, info, M, weights = NULL, Tm = NULL) {
  G <- nrow(cluster_scores)
  if (is.null(weights)) weights <- .wild_weights(M, G)
  Vm <- .inv_info(info, Tm); Vm <- (Vm + t(Vm)) / 2
  sqrt(G / (G - 1)) * (weights %*% cluster_scores) %*% Vm
}

# Wild bootstrap with replicate weights: Z_m = sqrt(c) sum_u w_mu B_u, with B
# from .replicate_contributions() (one row per independent replicate unit,
# e.g. per JK2 zone) and c the replication constant, so that over the weights
# Cov(Z_m) = c B'B, the replicate covariance.
.wild_replicate_draws <- function(B, scale, M, weights = NULL) {
  if (is.null(weights)) weights <- .wild_weights(M, nrow(B))
  sqrt(scale) * (weights %*% B)
}

# Threshold (in bootstrap SEs) for threshold centering: a number, or a rule.
#   "sqrt2loglogN": sqrt(2 log log N)  (default; grows with N as the Fang-Santos
#                   rate conditions require; ~2.0 at N = 1190)
#   "sqrtlogN"    : sqrt(log N)
#   "bonferroni"  : sqrt(2 log(J K))
.resolve_threshold <- function(threshold_z, N, J, K) {
  if (is.numeric(threshold_z)) return(threshold_z)
  switch(threshold_z,
         sqrt2loglogN = sqrt(2 * log(log(N))),
         sqrtlogN     = sqrt(log(N)),
         bonferroni   = sqrt(2 * log(J * K)),
         stop("Unknown threshold rule: ", threshold_z, call. = FALSE))
}

# fit       : Stage-1 fit (.fit_stage1()); needs beta, alpha.vec, gamma.mat, info
# W         : NULL, J x M item-covariate matrix, or list of length C
# design    : optional .build_item_design() output (shared W): adds implied
#             omitted-category effects, joint tests per categorical variable,
#             and (difficulty metric) category-specific impacts
# M, sig    : number of draws, interval level 1 - sig
# seed      : if not NULL, the draws use this seed and the caller's RNG state
#             is restored afterwards
# vcov      : "auto" (fit$vcov when the fit is cluster-robust, else I^{-1}) or
#             "model" (always I^{-1})
# cluster_t : with a cluster-robust vcov, multivariate t draws with G - 1 df
# cluster_method : with a cluster-robust vcov, "sandwich" (multivariate normal
#             or t draws from the CR1 sandwich) or "wild" (score wild cluster
#             bootstrap; then the variance impact and slopes also get bootstrap
#             tables, $variance and $slopes)
# fdr       : Benjamini-Hochberg level for flagging residual DIF (all J x C tests)
# ci_shape_effects : interval shape for impact and item-covariate effects
# ci_shape_dif     : interval shape for residual and total DIF
.dif_inference_itemcov <- function(fit, W = NULL, design = NULL,
                                   metric = c("difficulty", "logit"),
                                   center = c("threshold", "estimate", "null"),
                                   M = 10000, sig = 0.05, seed = NULL,
                                   threshold_z = "sqrt2loglogN", n_pilot = 2000, fdr = 0.05,
                                   ci_shape_effects = c("symmetric", "equal"),
                                   ci_shape_dif = c("symmetric", "equal"),
                                   N = NULL, keep_draws = FALSE, vcov = c("auto", "model"),
                                   cluster_t = TRUE, cluster_method = c("sandwich", "wild"),
                                   draws = c("centered", "anchored")) {
  draws <- match.arg(draws)
  vcov <- match.arg(vcov)
  cluster_method <- match.arg(cluster_method)
  metric <- match.arg(metric)
  center <- match.arg(center)
  ci_shape_effects <- match.arg(ci_shape_effects)
  ci_shape_dif     <- match.arg(ci_shape_dif)
  J <- length(fit$alpha.vec); K <- ncol(as.matrix(fit$gamma.mat))
  if (is.null(fit$info)) stop("The Stage-1 fit has no information matrix.", call. = FALSE)
  if (!is.null(design) && !is.matrix(W)) stop("`design` can only be used with a single shared W.", call. = FALSE)
  cov_names <- if (!is.null(colnames(fit$gamma.mat))) colnames(fit$gamma.mat) else paste0("x", 1:K)

  anchor <- if (!is.null(fit$anchor)) fit$anchor else 1L
  # design-based covariance: "cluster" (CR1) or "replicate" (replicate weights)
  design_type <- if (is.null(fit$vcov_type)) "model" else fit$vcov_type
  use_cluster <- vcov == "auto" && design_type %in% c("cluster", "replicate")
  varian <- if (use_cluster) fit$vcov else .cov_inverse(fit$info, .fit_T(fit))
  if (anyNA(varian))
    stop("No bootstrap inference: the Stage-1 information matrix is singular (see the warning given when the ",
         "model was fitted).", call. = FALSE)
  vcov_type <- if (use_cluster) design_type else "model"
  wild <- use_cluster && cluster_method == "wild"
  if (wild && vcov_type == "cluster" && is.null(fit$cluster_scores))
    stop("The fit has no cluster score sums for the wild bootstrap.", call. = FALSE)
  n_units <- if (vcov_type == "cluster") fit$n_clusters else if (vcov_type == "replicate") fit$replicate$n_units else NA
  t_df <- if (!is.null(fit$t_df)) fit$t_df else fit$n_clusters - 1
  est <- .ml1_itemcov(fit$gamma.mat, fit$alpha.vec, fit$beta, W, metric)

  draw_df <- NA
  centered <- draws == "centered"
  if (centered) {
    A <- .phi_jacobian(fit$alpha.vec, fit$gamma.mat, anchor, nrow(varian))
    onepl <- fit$onepl
  }
  noise <- .with_seed(seed, {
    # (the expression is evaluated in this function's frame: no return() here)
    nz <- if (wild && vcov_type == "cluster") .wild_cluster_draws(fit$cluster_scores, fit$info, M, Tm = .fit_T(fit)) else
      if (wild) .wild_replicate_draws(fit$replicate$B, fit$rep_scale, M) else
      if (centered) {
        S <- .phi_sqrt(A %*% varian %*% t(A), J, K)
        matrix(stats::rnorm(M * nrow(S)), M, nrow(S)) %*% S
      } else MASS::mvrnorm(n = M, mu = rep(0, nrow(varian)), Sigma = varian)
    if (use_cluster && cluster_t && !wild) {              # multivariate t (after the normals)
      draw_df <- t_df
      nz <- nz / sqrt(stats::rchisq(M, draw_df) / draw_df)
    }
    nz
  })
  # Z: the draws Stage 2 uses (phi coordinates, or anchored for "anchored");
  # noise: Stage-1 coordinates, for the wild-bootstrap tables below
  Z <- if (centered && wild) noise %*% t(A) else noise
  on_draws <- function(Zs, nu_center, alpha_center)
    if (centered) .stage2_on_phi(Zs, .phi_of(alpha_center, fit$alpha.vec, nu_center), W, metric, J, K, onepl) else
      .stage2_on_draws(Zs, nu_center, fit$alpha.vec, alpha_center, W, metric, J, K, anchor)

  # ── center ──────────────────────────────────────────────────────────────
  nu_c <- fit$gamma.mat; alpha_c <- fit$beta
  n_zeroed <- NA_integer_; z_thr <- NA_real_
  if (center == "null") {
    nu_c <- matrix(0, J, K)
  } else if (center == "threshold") {
    pilot <- on_draws(Z[seq_len(min(n_pilot, M)), , drop = FALSE], fit$gamma.mat, fit$beta)
    eps_hat <- as.vector(est$eps)
    e_pilot <- pilot$eps - rep(1, nrow(pilot$eps)) %o% eps_hat
    se_eps  <- apply(e_pilot, 2, stats::sd)
    if (is.null(N)) N <- if (!is.null(fit$post)) nrow(fit$post) else if (!is.null(fit$N)) fit$N else NA
    if (is.character(threshold_z) && threshold_z %in% c("sqrt2loglogN", "sqrtlogN") && is.na(N))
      stop("threshold_z = '", threshold_z, "' needs the number of persons: pass N = ...", call. = FALSE)
    z_thr <- .resolve_threshold(threshold_z, N, J, K)
    small <- abs(eps_hat) < z_thr * se_eps
    # move small residuals onto the fitted plane (on the logit scale: a
    # difficulty residual e is -lambda * e in logits); Stage 2 is unchanged
    to_logit <- if (metric == "difficulty") -rep(fit$alpha.vec, K) else 1
    nu_c <- fit$gamma.mat - matrix(ifelse(small, eps_hat * to_logit, 0), J, K)
    n_zeroed <- sum(small)
  }
  # Stage 2 at the center is written down, not solved: the centers are
  # degenerate LAD problems on which the simplex solver can cycle forever.
  g_center <- est
  if (center == "null") {
    g_center$delta[] <- 0
    g_center$gamma   <- lapply(est$gamma, function(g) 0 * g)
    g_center$eps[]   <- 0
    g_center$nu_total[] <- 0
    g_center$alpha   <- alpha_c
  } else if (center == "threshold") {
    moved <- matrix(ifelse(small, eps_hat, 0), J, K)
    g_center$eps      <- est$eps - moved
    g_center$nu_total <- est$nu_total - moved
  }

  # ── draws ───────────────────────────────────────────────────────────────
  d <- on_draws(Z, nu_c, alpha_c)
  dev <- function(draws, at) draws - rep(1, M) %o% at
  e_eps   <- dev(d$eps, as.vector(g_center$eps))
  e_nu    <- dev(d$nu_total, as.vector(g_center$nu_total))
  e_gamma <- dev(d$gamma, unlist(g_center$gamma))
  e_alpha <- dev(d$alpha, g_center$alpha)
  ci_rule <- if (center == "null") "null" else "paper"

  # Difficulty metric: estimates and intervals in difficulty units, but
  # "DIF = 0" is tested on the logit scale (the same null hypothesis). This
  # was chosen when the draws were made in logit coordinates, where
  # difficulty-scale draws were ratios with heavy tails; with the draws now
  # made in difficulty coordinates, the logit-scale draws are the products
  # (slope x difficulty). The difficulty-scale p-values are also returned
  # ($p_difficulty, not used for flags) so that the two can be compared.
  lam_cell <- rep(fit$alpha.vec, K)
  p_logit <- function(draws_logit, center_vals, est_vals)
    colMeans(abs(dev(draws_logit, -lam_cell * as.vector(center_vals))) >=
             rep(1, M) %o% (abs(-lam_cell * as.vector(est_vals)) * (1 - 1e-12)))
  item_df <- function(est_mat, e, p = NULL) {
    s <- .summarise_draws(as.vector(est_mat), e, sig, ci_rule, ci_shape_dif)
    if (!is.null(p)) s$p <- p
    cbind(data.frame(item = rep(seq_len(J), K), covariate = rep(cov_names, each = J)), s)
  }
  logit_p <- metric == "difficulty"
  residual <- item_df(est$eps, e_eps, if (logit_p) p_logit(d$eps_logit, g_center$eps, est$eps))
  # residuals that are zero by construction cannot be estimated: NA, and left
  # out of the Benjamini-Hochberg adjustment
  structural <- .structural_zero(fit$alpha.vec, W, K, metric)
  dimnames(structural) <- list(NULL, cov_names)
  num <- setdiff(names(residual), c("item", "covariate"))
  residual[as.vector(structural), num] <- NA
  residual$p_bh <- stats::p.adjust(residual$p, "BH")
  residual$flag <- !is.na(residual$p_bh) & residual$p_bh < fdr
  total <- item_df(est$nu_total, e_nu, if (logit_p) p_logit(d$total_logit, g_center$nu_total, est$nu_total))
  # difficulty-scale p-values (difficulty metric only; same rule, from the
  # difficulty-scale deviations), in the row order of residual and total
  p_difficulty <- if (logit_p) {
    p_d <- function(e, est_vals) colMeans(abs(e) >= rep(1, M) %o% (abs(as.vector(est_vals)) * (1 - 1e-12)))
    pr <- p_d(e_eps, est$eps); pr[as.vector(structural)] <- NA
    list(residual = pr, total = p_d(e_nu, est$nu_total))
  } else NULL
  impact <- cbind(data.frame(covariate = cov_names),
                  .summarise_draws(est$alpha, e_alpha, sig, ci_rule, ci_shape_effects))

  gamma <- NULL; category_effects <- NULL; joint <- NULL; impact_by_category <- NULL
  g_est <- unlist(est$gamma)
  if (length(g_est) > 0) {
    gamma <- cbind(data.frame(term = names(g_est)), .summarise_draws(g_est, e_gamma, sig, ci_rule, ci_shape_effects))
    if (!is.null(design)) {
      # linear map from one covariate's gamma to all effects, incl. implied categories
      cols <- colnames(W)
      Tm <- do.call(cbind, lapply(cols, function(v)
        .full_category_effects(stats::setNames(as.numeric(cols == v), cols), design)))
      colnames(Tm) <- cols
      ce <- list(); jt <- list(); ic <- list()
      cat_terms <- unlist(lapply(names(design$coding), function(v) {
        cd <- design$coding[[v]]
        if (cd$type == "categorical") paste0(v, "_", cd$levels) else NULL }))
      for (c in seq_len(K)) {
        idx <- (c - 1) * length(cols) + seq_along(cols)
        est_full <- as.vector(Tm %*% g_est[idx])
        e_full   <- e_gamma[, idx, drop = FALSE] %*% t(Tm)
        ce[[c]]  <- cbind(data.frame(covariate = cov_names[c], term = rownames(Tm)),
                          .summarise_draws(est_full, e_full, sig, ci_rule, ci_shape_effects))
        # Impact for an item with no residual DIF in each category (difficulty
        # metric): alpha_c - gamma_c,level, latent-SD units. Effect coding makes
        # the unweighted mean over a variable's levels equal alpha_c.
        if (metric == "difficulty" && length(cat_terms) > 0) {
          k <- match(cat_terms, rownames(Tm))
          ic[[c]] <- cbind(data.frame(covariate = cov_names[c], term = cat_terms),
                           .summarise_draws(est$alpha[c] - est_full[k], e_alpha[, c] - e_full[, k, drop = FALSE],
                                            sig, ci_rule, ci_shape_effects))
        }
        for (v in names(design$coding)) {          # joint Wald test per categorical variable
          cd <- design$coding[[v]]
          if (cd$type != "categorical") next
          jdx <- idx[match(cd$columns, cols)]
          Vi  <- solve(stats::cov(e_gamma[, jdx, drop = FALSE]))
          stat   <- drop(t(g_est[jdx]) %*% Vi %*% g_est[jdx])
          stat_m <- rowSums((e_gamma[, jdx, drop = FALSE] %*% Vi) * e_gamma[, jdx, drop = FALSE])
          jt[[length(jt) + 1]] <- data.frame(covariate = cov_names[c], variable = v, df = length(jdx),
                                             stat = stat, p_boot = mean(stat_m >= stat),
                                             p_chisq = stats::pchisq(stat, length(jdx), lower.tail = FALSE))
        }
      }
      category_effects <- do.call(rbind, ce)
      joint <- if (length(jt) > 0) do.call(rbind, jt) else NULL
      impact_by_category <- if (length(ic) > 0) do.call(rbind, ic) else NULL
    }
  }

  # Wild bootstrap: the variance impact, the slopes and the estimated
  # asymptotes (not changed by Stage 2) also from the draws, so a fit uses one
  # method throughout.
  variance <- slopes <- guessing <- NULL
  if (wild) {
    ix <- .stage1_index(J, K)
    variance <- cbind(data.frame(covariate = cov_names),
                      .summarise_draws(unname(fit$eta), noise[, ix$eta, drop = FALSE], sig, "paper", ci_shape_effects))
    slopes <- cbind(data.frame(item = seq_len(J)),
                    .summarise_draws(unname(fit$alpha.vec), noise[, ix$a, drop = FALSE], sig, "paper", ci_shape_effects))
    if (!is.null(fit$guess_est) && any(fit$guess_est)) {   # estimated asymptotes: on the logit scale
      je <- which(fit$guess_est)
      cp <- 2 * K + 2 * J + (J - 1) * K + seq_along(je)
      cj <- unname(fit$guess[je])
      gs <- .summarise_draws(stats::qlogis(cj), noise[, cp, drop = FALSE], sig, "paper", ci_shape_effects)
      guessing <- data.frame(item = je, est = cj, se = gs$se * cj * (1 - cj),
                             ci_low = stats::plogis(gs$ci_low), ci_high = stats::plogis(gs$ci_high))
    }
  }

  out <- list(
    residual = residual, total = total, gamma = gamma, variance = variance, slopes = slopes, guessing = guessing,
    category_effects = category_effects, joint = joint, impact = impact,
    impact_by_category = impact_by_category, point = est, structural_zero = structural,
    p_difficulty = p_difficulty,
    # cells the threshold centering kept off the fitted plane (J x K logical;
    # NULL for other centers)
    off_plane = if (center == "threshold") matrix(!small, J, K, dimnames = list(NULL, cov_names)) else NULL,
    settings = list(center = center, metric = metric, M = M, sig = sig, seed = seed, draws = draws,
                    threshold_z = if (center == "threshold") threshold_z else NA,
                    threshold_value = z_thr,
                    ci_shape_effects = ci_shape_effects, ci_shape_dif = ci_shape_dif,
                    n_residuals_zeroed = n_zeroed, fdr = fdr,
                    nonunique_rate = d$nonunique_rate, vcov_type = vcov_type, draw_df = draw_df,
                    cluster_method = if (use_cluster) cluster_method else NA,
                    wild_weights = if (wild) .wild_weight_type(n_units, M) else NA,
                    n_clusters = if (vcov_type == "cluster") fit$n_clusters else NA,
                    n_units = n_units, t_df = if (use_cluster) t_df else NA,
                    replicate_method = if (vcov_type == "replicate") fit$rep_method else NA))
  if (keep_draws) out$draws <- list(e_eps = e_eps, e_nu = e_nu, e_gamma = e_gamma,
                                    e_alpha = e_alpha, noise = Z)
  out
}
