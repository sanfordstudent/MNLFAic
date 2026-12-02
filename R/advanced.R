# Stage functions for advanced use (thin wrappers around the engine, with
# matrix inputs). Most users need only mnlfa_ic().

#' Stage functions for advanced use
#'
#' The three stages of [mnlfa_ic()] and the identification diagnostics, with
#' matrix inputs. Useful for simulation studies and for reusing fits.
#'
#' * `mnlfa_fit()`: Stage 1, marginal maximum likelihood with every item's DIF
#'   free except one item's DIF fixed at 0 for bookkeeping. Returns the fit,
#'   including the information `info` and covariance `vcov`. The internal
#'   names follow the scheme: `alpha.vec` = slopes, `beta.vec` = intercepts,
#'   `gamma.mat` = DIF relative to the bookkeeping item, `beta` = impact on the
#'   latent mean, `eta` = impact on the latent log-variance. These internal
#'   names are subject to change in future versions. Item covariates play no
#'   role in Stage 1, so `mnlfa_fit()` has no `W` argument.
#' * `ml1_transform()`: Stage 2, the weighted median regression that chooses,
#'   among the solutions that fit equally well, the one satisfying the
#'   sparsity assumption.
#' * `ml1_inference()`: Stage 3, the bootstrap.
#' * `ml1_condition_check()`: whether a hypothesized residual-DIF pattern
#'   would be identified, and its margin rho (rho < 1 required).
#' * `ml1_tolerance_table()`: how many same-signed residual-DIF items each
#'   group of items can absorb.
#'
#' @param responses For `mnlfa_fit()`: N x J matrix or data frame of 0/1/NA.
#' @param x For `mnlfa_fit()`: N x K numeric matrix of person covariates (no
#'   intercept).
#' @param start For `mnlfa_fit()`: optional starting values (see
#'   [mnlfa_ic()]).
#' @param cluster For `mnlfa_fit()`: optional cluster identifier (currently an
#'   experimental feature).
#' @param itemtype,guessing For `mnlfa_fit()`: item types and the lower
#'   asymptotes of 3PL items (experimental), as in [mnlfa_ic()].
#' @param weights,replicates For `mnlfa_fit()`: optional sampling weights (one
#'   per person) and replicate weights (N x R matrix), used as given (no senate
#'   or house rescaling; experimental). See [mnlfa_ic()].
#' @param control Settings from [mnlfa_control()]. For `ml1_inference()`, the
#'   form is taken from `control` (`mnlfa_control(form = )`), not from a `form`
#'   argument.
#' @param fit For `ml1_inference()`: a fit from `mnlfa_fit()`.
#' @param dif For `ml1_transform()`: J x K matrix of DIF estimates relative to
#'   the bookkeeping item, on the logit scale (e.g. `fit$gamma.mat`).
#' @param slopes Item slopes (length J).
#' @param impact For `ml1_transform()`: optional impact on the latent mean
#'   relative to the bookkeeping item (length K; e.g. `fit$beta`).
#' @param W `NULL`, a J x M item-covariate matrix, or a list of such matrices
#'   (one per person covariate), which lets each person covariate have its own
#'   item covariates.
#' @param design For `ml1_inference()`: optional item design (as stored in an
#'   `mnlfa_ic` fit, `fit$coding$design`) for implied category effects and
#'   joint tests.
#' @param form `"difficulty"` or `"slope-intercept"`.
#' @param support For `ml1_condition_check()`: items with residual DIF
#'   (logical vector or indices).
#' @param signs For `ml1_condition_check()`: signs (+1/-1) of their residual
#'   DIF.
#' @param margin For `ml1_condition_check()`: also compute the margin rho.
#' @param groups For `ml1_tolerance_table()`: named list of item-index vectors.
#' @param sign For `ml1_tolerance_table()`: sign of the added residual DIF (+1
#'   or -1).
#' @param n_random,seed For `ml1_tolerance_table()`: number of random orders,
#'   and their seed.
#' @return
#' * `mnlfa_fit()`: the Stage-1 fit, a list described above.
#' * `ml1_transform()`: a list with `alpha` (impact on the latent mean),
#'   `gamma` (item-covariate effects, one vector per person covariate), `eps`
#'   (residual DIF), `nu_total` (total DIF), `delta` (the amount added to
#'   impact, and to every item's difficulty DIF, to move from the bookkeeping
#'   solution to the identified one), `nonunique` (per person covariate,
#'   whether the weighted median regression had more than one solution, as
#'   with tied slopes; the midpoint of the solutions is then used) and
#'   `metric` (the internal name of the form: `"difficulty"`, or `"logit"` for
#'   `form = "slope-intercept"`). `gamma`, `eps` and `nu_total` are in the
#'   units of `form` (difficulty units by default), although `dif` is on the
#'   logit scale.
#' * `ml1_inference()`: the inference tables that an `mnlfa_ic` fit stores in
#'   `fit$inference` (`impact`, `category_effects`, `residual`, `total`,
#'   `joint`, ...). Residual- and total-DIF p-values are computed on the logit
#'   scale; in the difficulty form, `p_difficulty` also gives them on the
#'   difficulty scale (a list with vectors `residual` and `total`, in the row
#'   order of those tables), for comparison only: flags use the logit scale.
#' * `ml1_condition_check()`: a list with `holds`, `rho` and `reason`.
#' * `ml1_tolerance_table()`: a data frame, as in [diagnose()].
#' @examples
#' sim <- simulate_mnlfa_ic(
#'   person_data = data.frame(el = rep(0:1, 150)), person = ~ el,
#'   item_data = data.frame(domain = rep(c("number", "geometry", "data"), length.out = 16)),
#'   item = ~ domain, slopes = rep(1.2, 16), intercepts = seq(-1, 1, length.out = 16),
#'   impact = -0.3, residual_dif = matrix(replace(numeric(16), 4, 1)), seed = 6)
#' # Stage 1, with matrix inputs
#' s1 <- mnlfa_fit(sim$responses, sim$x)
#' # Stage 2: impact and item-covariate effects at the identified solution
#' s2 <- ml1_transform(s1$gamma.mat, s1$alpha.vec, s1$beta, sim$W)
#' s2$alpha
#' # Stage 3
#' s3 <- ml1_inference(s1, sim$W, control = mnlfa_control(M = 200, n_pilot = 100, seed = 1))
#' s3$impact
#' # Would identification hold if items 1 and 4 had positive residual DIF?
#' ml1_condition_check(s1$alpha.vec, sim$W, support = c(1, 4), signs = 1)
#' # How many same-signed residual-DIF items could the number items absorb?
#' ml1_tolerance_table(s1$alpha.vec, sim$W, groups = list(number = c(1, 4, 7, 10, 13, 16)),
#'                     n_random = 50)
#' @name stage-functions
NULL

#' @rdname stage-functions
#' @export
mnlfa_fit <- function(responses, x, start = NULL, cluster = NULL, weights = NULL, replicates = NULL,
                      itemtype = "2PL", guessing = NULL, control = mnlfa_control()) {
  dat <- .prepare_responses(responses); attr(dat, "named") <- NULL; x <- as.matrix(x)
  if (nrow(x) != nrow(dat)) stop("`x` must have one row per person.", call. = FALSE)
  if (is.null(colnames(x))) colnames(x) <- paste0("x", seq_len(ncol(x)))
  ity <- .prepare_itemtype(itemtype, if (is.null(colnames(dat))) seq_len(ncol(dat)) else colnames(dat), guessing)
  g0 <- ity$guess; if (!is.null(ity$gest)) g0[ity$gest] <- .guess_start(control$guessing_prior)
  if (is.null(start)) start <- .default_start(dat, ncol(x), g0)
  fit <- .fit_stage1(dat, x, start, anchor = control$anchor, cluster = cluster, weights = weights,
                     replicates = replicates, replicate_method = control$replicate_method, fay = control$fay,
                     onepl = ity$onepl, guess = g0, guess_est = ity$gest, guess_prior = control$guessing_prior,
                     em_tol = control$em_tol, em_stall = control$em_stall, newton_tol = control$newton_tol,
                     max_newton = control$max_newton, n_nodes = control$n_nodes,
                     max_fallback = control$max_fallback, fallback_em_iter = control$fallback_em_iter,
                     verbose = control$verbose)
  colnames(fit$gamma.mat) <- colnames(x)
  fit$N <- nrow(dat)
  fit
}

#' @rdname stage-functions
#' @export
ml1_transform <- function(dif, slopes, impact = NULL, W = NULL, form = c("difficulty", "slope-intercept")) {
  .ml1_itemcov(dif, slopes, impact, W, .form_metric(match.arg(form)))
}

#' @rdname stage-functions
#' @export
ml1_inference <- function(fit, W = NULL, design = NULL, control = mnlfa_control()) {
  fit <- .prepare_stage3_fit(fit, control, !is.null(fit$weights))
  .dif_inference_itemcov(fit, W = W, design = design, metric = .form_metric(control$form),
                         center = control$center, M = control$M, sig = 1 - control$level, seed = control$seed,
                         threshold_z = control$threshold, n_pilot = min(control$n_pilot, control$M), fdr = control$fdr,
                         ci_shape_effects = control$ci_effects, ci_shape_dif = control$ci_dif,
                         vcov = control$vcov, cluster_t = control$cluster_t,
                         cluster_method = control$cluster_method)
}

#' @rdname stage-functions
#' @export
ml1_condition_check <- function(slopes, W = NULL, support, signs = 1, form = c("difficulty", "slope-intercept"),
                                margin = TRUE) {
  .ml1_condition_check(slopes, W, support, signs, .form_metric(match.arg(form)), margin)
}

#' @rdname stage-functions
#' @export
ml1_tolerance_table <- function(slopes, W = NULL, groups, sign = 1, form = c("difficulty", "slope-intercept"),
                                n_random = 200, seed = 1) {
  .ml1_tolerance_table(slopes, W, groups, sign, .form_metric(match.arg(form)), n_random, seed)
}
