#' Anchor-free DIF analysis with item covariates (MNLFA-IC)
#'
#' Fits a two-parameter logistic moderated nonlinear factor analysis in which
#' person covariates affect the latent mean (impact), the latent log-variance,
#' and every item's difficulty (uniform DIF), and in which each item's DIF is
#' decomposed into a part explained by item covariates and an item-specific
#' residual. No pre-specified anchor items are needed: the model is identified
#' by assuming that residual DIF is sparse (the slope-weighted total residual
#' DIF is minimal, separately for each person covariate), generalizing Chen et
#' al. (2023). Inference uses a threshold-centered parametric bootstrap.
#'
#' The analysis has three stages: (1) marginal maximum likelihood of the model
#' with free DIF for every item and one item's DIF fixed at 0 for bookkeeping;
#' (2) a weighted median regression that picks, among the solutions that fit
#' equally well, the one satisfying the sparsity assumption; (3) a parametric
#' bootstrap that repeats Stage 2 on each draw.
#'
#' @param responses N x J matrix or data frame of 0/1 responses. Missing
#'   responses (`NA`) are allowed; estimation uses full-information maximum
#'   likelihood.
#' @param person_data Data frame with one row per person, in the order of the
#'   rows of `responses`, with the person covariates as columns.
#' @param person One-sided formula with no intercept consisting of person
#'   covariates, e.g. `~ el + grade`. Factors are automatically converted to
#'   0/1 dummies (first level as reference), and `a * b` adds the product of
#'   two covariates. Continuous covariates are not rescaled automatically. The
#'   person with every covariate at 0 is the reference (latent mean 0,
#'   variance 1), so it may be advisable to rescale continuous person
#'   covariates so that 0 has a meaningful value (e.g., centering or
#'   standardizing). The sparsity assumption applies to each column
#'   separately, so the coding of person covariates is part of the identifying
#'   assumption.
#' @param item_data Data frame with one row per item, in the order of the
#'   columns of `responses`. If it has an `item` column (or row names), they
#'   must match the column names of `responses`.
#' @param item One-sided formula of item covariates, e.g. `~ reading + domain`.
#'   Numeric variables are centered at their unweighted mean over items (and
#'   standardized by default); factors and character variables are
#'   effect-coded (see [mnlfa_control()]). Interactions are not supported in
#'   the formula; interaction terms should be created manually as columns of
#'   `item_data`. `NULL` (default): no item
#'   covariates; the analysis is then Chen et al.'s anchor-free method extended
#'   to an arbitrary number of continuous or categorical person covariates.
#' @param itemtype Item response model: `"2PL"` (default; every item has its
#'   own slope) or `"1PL"` (one slope shared by all items and estimated, so
#'   the latent metric is unchanged), or a vector with one entry per item, in
#'   the order of the columns of `responses` or named by item, in which case
#'   all `"1PL"` items share one slope and the `"2PL"` items have their own.
#'   With only 1PL items, the difficulty and slope-intercept forms (see
#'   [mnlfa_control()]) differ only by the common slope. `"3PL"`
#'   (experimental): a 2PL item with a lower asymptote (guessing), fixed or
#'   estimated (see `guessing` and Details).
#' @param guessing Lower asymptotes of the 3PL items (experimental): `NULL`
#'   (default; every 3PL item's asymptote is estimated), one number for all
#'   3PL items (fixed at that value, e.g. 1 / (number of response options)), or
#'   one value per item (in the order of the columns of `responses`, or named
#'   by item): a number fixes the asymptote, `NA` means it is estimated (and
#'   is required for items that are not 3PL). Estimated asymptotes have the
#'   prior set by `guessing_prior` in [mnlfa_control()].
#' @param cluster Optional cluster identifier (vector with one value per
#'   person, or the name of a column of `person_data`). Adds a cluster-robust
#'   covariance for inference, or, with
#'   `mnlfa_control(cluster_method = "wild")`, a score wild cluster bootstrap.
#'   This is currently an experimental feature.
#' @param weights Optional sampling weights (vector with one value per
#'   person, or the name of a column of `person_data`), e.g. the total student
#'   weight of an international assessment. Experimental; see Details.
#' @param weight_by Optional groups within which the weights are rescaled
#'   (vector or column name), usually countries; see `weight_scale` in
#'   [mnlfa_control()]. Experimental.
#' @param replicate_weights Optional replicate weights for the variance: a
#'   matrix or data frame with one row per person, or the names of columns of
#'   `person_data`. Needs `weights`; the replication method is set by
#'   `replicate_method` in [mnlfa_control()]. For TIMSS and PIRLS, which
#'   provide jackknife zones rather than replicate weights, see
#'   [ilsa_replicates()]. Experimental.
#' @param control Settings from [mnlfa_control()].
#' @param inference Run the bootstrap inference (Stage 3). If `FALSE`, only
#'   point estimates are computed; use [infer()] later.
#' @param start Optional starting values (advanced): a list with `a` (slopes),
#'   `b` (intercepts), `g` (J x K DIF), `beta` (impact), `eta` (log-variance
#'   impact). Default: slopes 1, intercepts from the item proportions correct,
#'   everything else 0.
#' @param na_action What to do with persons who have missing person covariates
#'   (or cluster): `"fail"` (default) or `"omit"`.
#'
#' @details **Sampling weights (experimental).** With `weights`, Stage 1
#'   maximizes the weighted (pseudo-) log-likelihood, so the estimates refer to
#'   the population the weights describe. The model-based covariance is not
#'   valid with sampling weights, so the inference uses a design-based one:
#'   * with `replicate_weights`: the replicate-weight covariance. Each
#'     replicate's estimates are approximated by one Newton step from the
#'     full-sample estimates, so no refitting is needed;
#'   * with `cluster` (e.g., schools): the weighted cluster-robust covariance,
#'     which ignores stratification and is therefore conservative;
#'   * otherwise: a weighted robust covariance, with each person as a cluster.
#'
#'   The weights are first rescaled within the `weight_by` groups (senate or
#'   house; see [mnlfa_control()]), and the replicate weights by the same
#'   factors. When groups are pooled, as with countries in an international
#'   assessment, replicate r perturbs zone r in every group at once, as in the
#'   IEA's pooled analyses; this is valid because the groups are independent
#'   samples.
#'
#'   **3PL items (experimental).** A 3PL item's probability of a correct
#'   response is \eqn{c_j + (1 - c_j)} times the 2PL probability, with the
#'   lower asymptote \eqn{c_j}, fixed at its value in `guessing` or estimated.
#'   DIF and item-covariate effects remain shifts in difficulty (or
#'   intercepts), and the asymptotes have no DIF. The identification of DIF is
#'   unchanged: the asymptotes are not affected by shifts of the latent mean.
#'   If guessing differs between groups of persons, that difference appears as
#'   difficulty DIF, mostly for hard items.
#'
#'   Estimated asymptotes are notoriously unstable by maximum likelihood, so by
#'   default they have a Beta(5, 17) prior (mode 0.2; see `guessing_prior` in
#'   [mnlfa_control()]): Stage 1 then maximizes the log-likelihood plus the log
#'   prior, and its covariance (model-based, cluster-robust or replicate)
#'   includes the prior's curvature. The prior's influence vanishes as the
#'   sample grows. Estimating asymptotes needs many responses from persons of
#'   low ability; without a prior, an estimate can approach 0, and a warning
#'   says so. Use [confint()] with `"guessing"` for their intervals.
#'
#' @return An object of class `mnlfa_ic`; see [summary.mnlfa_ic()],
#'   [dif_table()], [coef.mnlfa_ic()], [confint.mnlfa_ic()], [diagnose()] and
#'   [infer()].
#' @references Chen, Y., Li, C., Ouyang, J., & Xu, G. (2023). DIF statistical
#'   inference without knowing anchoring items. *Psychometrika, 88*, 1097-1122.
#'   \doi{10.1007/s11336-023-09930-9}
#' @example man-roxygen/example-fit.R
#' @examples
#' fit
#' summary(fit)
#' @export
mnlfa_ic <- function(responses, person_data, person, item_data = NULL, item = NULL, itemtype = "2PL",
                     guessing = NULL, cluster = NULL,
                     weights = NULL, weight_by = NULL, replicate_weights = NULL,
                     control = mnlfa_control(), inference = TRUE, start = NULL,
                     na_action = c("fail", "omit")) {
  cl_call <- match.call()
  na_action <- match.arg(na_action)
  if (!inherits(control, "mnlfa_control")) stop("`control` must come from mnlfa_control().", call. = FALSE)
  t0 <- proc.time()[3]
  prep <- .prepare_all(responses, person_data, person, item_data, item, cluster, control, na_action,
                       weights, weight_by, replicate_weights)
  weighted <- !is.null(prep$weights)
  if (weighted && control$vcov == "model")
    stop("The model-based covariance is not valid with sampling weights; use vcov = \"auto\".", call. = FALSE)
  # weights without cluster or replicates: each person is a cluster (robust)
  cl_fit <- if (weighted && is.null(prep$cluster) && is.null(prep$replicates)) seq_len(nrow(prep$dat)) else prep$cluster
  dat <- prep$dat; x <- prep$x; J <- ncol(dat); K <- ncol(x)
  ity <- .prepare_itemtype(itemtype, colnames(dat), guessing)
  g0 <- ity$guess; if (!is.null(ity$gest)) g0[ity$gest] <- .guess_start(control$guessing_prior)
  if (is.null(start)) start <- .default_start(dat, K, g0)

  fit <- .fit_stage1(dat, x, start, anchor = control$anchor, cluster = cl_fit, weights = prep$weights,
                     replicates = prep$replicates, replicate_method = control$replicate_method, fay = control$fay,
                     onepl = ity$onepl, guess = g0, guess_est = ity$gest, guess_prior = control$guessing_prior,
                     em_tol = control$em_tol, em_stall = control$em_stall, newton_tol = control$newton_tol,
                     max_newton = control$max_newton, n_nodes = control$n_nodes,
                     max_fallback = control$max_fallback, fallback_em_iter = control$fallback_em_iter,
                     verbose = control$verbose)
  colnames(fit$gamma.mat) <- colnames(x); rownames(fit$gamma.mat) <- colnames(dat)
  names(fit$alpha.vec) <- names(fit$beta.vec) <- colnames(dat)
  if (!is.null(fit$guess)) names(fit$guess) <- colnames(dat)
  names(fit$beta) <- names(fit$eta) <- colnames(x)
  fit$N <- nrow(dat)
  fit$cluster_is_person <- weighted && is.null(prep$cluster) && is.null(prep$replicates)
  t1 <- proc.time()[3]

  obj <- structure(list(
    call = cl_call,
    data = list(N = nrow(dat), J = J, K = K, items = colnames(dat), covariates = colnames(x),
                responses = dat, x = x, cluster = prep$cluster, weights = prep$weights, weight_by = prep$weight_by,
                kept = prep$kept, N_input = prep$N_input),
    coding = list(person_terms = prep$person_terms, person_levels = prep$person_levels, design = prep$design,
                  itemtype = ity$types,
                  form = control$form),
    stage1 = fit, stage2 = NULL, inference = NULL, control = control,
    timing = c(stage1 = unname(t1 - t0))), class = "mnlfa_ic")
  obj$stage2 <- .run_stage2(obj)
  sz <- rowSums(.structural_zero_of(obj)) > 0
  if (any(sz))
    warning("The residual DIF of ", paste(colnames(dat)[sz], collapse = ", "), " cannot be estimated: the item ",
            "covariates fit it exactly (e.g., the only item in a category of an item covariate). It is reported ",
            "as NA.", call. = FALSE)
  if (inference && !.vcov_singular(fit)) obj <- .run_stage3(obj)   # singular: warned in Stage 1
  obj
}

# Residual-DIF cells that are zero by construction (J x K; .structural_zero()).
.structural_zero_of <- function(object)
  .structural_zero(object$stage1$alpha.vec, .W_of(object), object$data$K, .form_metric(object$control$form))

.W_of <- function(object) if (is.null(object$coding$design)) NULL else object$coding$design$W

.run_stage2 <- function(object) {
  f <- object$stage1
  .ml1_itemcov(f$gamma.mat, f$alpha.vec, f$beta, .W_of(object), .form_metric(object$control$form))
}

# Stage-1 fit as Stage 3 needs it under the control settings: the replicate
# covariance with the current replication method and Fay factor, and no
# model-based covariance with sampling weights. Shared by mnlfa_ic(), infer()
# and ml1_inference().
.prepare_stage3_fit <- function(fit, ctl, weighted) {
  if (identical(fit$vcov_type, "replicate"))       # replication constant may have changed
    fit <- .set_replicate_vcov(fit, ctl$replicate_method, ctl$fay)
  if (weighted && ctl$vcov == "model")
    stop("The model-based covariance is not valid with sampling weights; use vcov = \"auto\".", call. = FALSE)
  fit
}

.run_stage3 <- function(object) {
  ctl <- object$control; t0 <- proc.time()[3]
  object$stage1 <- .prepare_stage3_fit(object$stage1, ctl, !is.null(object$data$weights))
  if (ctl$verbose) message("Stage 3: ", ctl$M, " bootstrap draws")
  object$inference <- .dif_inference_itemcov(
    object$stage1, W = .W_of(object), design = object$coding$design, metric = .form_metric(ctl$form),
    center = ctl$center, M = ctl$M, sig = 1 - ctl$level, seed = ctl$seed, threshold_z = ctl$threshold,
    n_pilot = min(ctl$n_pilot, ctl$M), fdr = ctl$fdr, ci_shape_effects = ctl$ci_effects,
    ci_shape_dif = ctl$ci_dif, N = object$data$N, vcov = ctl$vcov, cluster_t = ctl$cluster_t,
    cluster_method = ctl$cluster_method)
  object$timing["stage3"] <- unname(proc.time()[3] - t0)
  object
}

#' Rerun the bootstrap inference without refitting
#'
#' Runs Stage 3 (and Stage 2, if the parameterization changes) again with some
#' settings changed, reusing the Stage-1 fit. Use it to run the inference after
#' `mnlfa_ic(..., inference = FALSE)`, or to change the number of draws, the
#' confidence level, the centering or the seed without repeating the Stage-1
#' fit.
#'
#' @param object An `mnlfa_ic` fit.
#' @param ... Arguments of [mnlfa_control()] to change, e.g. `M = 5000`,
#'   `center = "estimate"`, `seed = 2`. `item_omit`, `item_standardize`,
#'   `weight_scale`, `anchor` and the Stage-1 numerical settings (`n_nodes` through
#'   `fallback_em_iter`) cannot be changed here; they need a new call to
#'   [mnlfa_ic()].
#' @return The updated `mnlfa_ic` object.
#' @example man-roxygen/example-fit.R
#' @examples
#' # 90% intervals and a different seed, without refitting Stage 1
#' fit90 <- infer(fit, level = 0.9, seed = 2)
#' confint(fit90)
#' @export
infer <- function(object, ...) {
  if (!inherits(object, "mnlfa_ic")) stop("`object` must be an mnlfa_ic fit.", call. = FALSE)
  changes <- list(...)
  fixed <- c("item_omit", "item_standardize", "weight_scale", "guessing_prior", "anchor", "n_nodes", "em_tol",
             "em_stall", "newton_tol",
             "max_newton", "max_fallback", "fallback_em_iter")
  if (any(names(changes) %in% fixed))
    stop("These settings need a new fit with mnlfa_ic(): ", paste(intersect(names(changes), fixed), collapse = ", "),
         ".", call. = FALSE)
  old <- object$control
  object$control <- do.call(mnlfa_control, utils::modifyList(unclass(old), changes))
  object$coding$form <- object$control$form
  if (!identical(old$form, object$control$form)) object$stage2 <- .run_stage2(object)
  .run_stage3(object)
}
