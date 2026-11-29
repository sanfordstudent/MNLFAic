#' Settings for mnlfa_ic()
#'
#' The settings for estimation (Stage 1), the identification step
#' (Stage 2) and the bootstrap inference (Stage 3). The defaults are
#' recommended for most analyses.
#'
#' @param form Parameterization of DIF: `"difficulty"` (default; DIF and
#'   item-covariate effects are shifts in item difficulty in latent-SD units,
#'   positive = harder) or `"slope-intercept"` (shifts in the logit intercept,
#'   positive = easier). With item covariates the two define different models
#'   (see Details), except when every item is 1PL (`itemtype = "1PL"` in
#'   [mnlfa_ic()]): then they differ only by the common slope.
#' @param item_omit Named list giving, for categorical item covariates, the
#'   level whose effect is implied (effect coding), e.g.
#'   `list(domain = "number")`. Default: the first level. The choice changes
#'   only which category's effect is reported as implied; all category effects,
#'   residual DIF and flags are the same.
#' @param item_standardize Standardize continuous item covariates over items
#'   (effects per SD of the item covariate). Default `TRUE`.
#' @param anchor Item whose DIF is fixed at 0 for bookkeeping in Stage 1:
#'   `"auto"` (default) or an item number. Results do not depend on it; it only
#'   affects numerical stability.
#' @param n_nodes Number of adaptive Gauss-Hermite quadrature nodes. This and
#'   the Stage-1 numerical settings that follow (`em_tol` through
#'   `fallback_em_iter`) rarely need to be changed.
#' @param em_tol,em_stall EM tolerance and stall ratio before switching to
#'   Newton steps.
#' @param newton_tol Convergence criterion: every Newton step smaller than this
#'   many standard errors.
#' @param max_newton,max_fallback,fallback_em_iter Newton iterations per round,
#'   and the EM fallback used when Newton fails.
#' @param M Number of bootstrap draws.
#' @param n_pilot Number of draws used to estimate the standard errors that set
#'   the threshold for threshold centering.
#' @param center Centering of the bootstrap: `"threshold"` (default; threshold
#'   centering, recommended), `"estimate"` (centered at the point estimates, the
#'   standard parametric bootstrap; conservative for item-covariate effects in
#'   simulations) or `"null"` (residual DIF centered at 0; intervals for
#'   item-covariate effects were too narrow in simulations).
#' @param threshold Threshold rule for threshold centering, in standard errors:
#'   `"sqrt2loglogN"` (default; \eqn{\sqrt{2 \log \log N}}{sqrt(2 log log N)}),
#'   `"sqrtlogN"` (\eqn{\sqrt{\log N}}{sqrt(log N)}), `"bonferroni"`
#'   (\eqn{\sqrt{2 \log(JK)}}{sqrt(2 log(JK))}), or a number.
#' @param level Confidence level of the intervals.
#' @param fdr Benjamini-Hochberg false discovery rate for flagging residual DIF.
#' @param ci_effects,ci_dif Interval shape, `"symmetric"` (default) or `"equal"`
#'   (equal-tailed): `ci_effects` for impact and item-covariate effects, `ci_dif`
#'   for residual and total DIF. A symmetric interval
#'   is the estimate plus or minus a quantile of the absolute bootstrap
#'   deviations, so it is centered on the estimate; an equal-tailed interval
#'   uses the lower and upper quantiles of the deviations separately (e.g.,
#'   2.5% and 97.5%), so it can be asymmetric around the estimate.
#' @param vcov Covariance used for the bootstrap draws: `"auto"` (cluster-robust
#'   if a cluster was given, otherwise model-based) or `"model"`. Used only with
#'   `cluster`, an experimental feature.
#' @param cluster_t With a cluster-robust covariance, draw from a multivariate
#'   t distribution with G - 1 degrees of freedom (default `TRUE`). Used only
#'   with `cluster`, an experimental feature, and `cluster_method = "sandwich"`.
#' @param cluster_method How the bootstrap draws are made with a cluster-robust
#'   covariance: `"sandwich"` (default; multivariate normal or, with
#'   `cluster_t`, t draws from the cluster-robust covariance) or `"wild"` (score
#'   wild cluster bootstrap; see Details). Used only with `cluster`, an
#'   experimental feature.
#' @param replicate_method,fay Replication method of the replicate weights
#'   given to [mnlfa_ic()] (experimental): `"JK2"` (default; jackknife with
#'   both halves of every zone, as in IEA studies from 2015 onward, e.g.
#'   TIMSS 2015-2023 and PIRLS 2016-2021; variance factor 1/2), `"JK2-half"`
#'   (one replicate per zone, as in earlier IEA cycles; factor 1) or `"BRR"`
#'   (Fay's balanced repeated replication with factor `fay`, as in PISA with
#'   `fay = 0.5`; variance factor \eqn{1 / (R (1 - k)^2)}{1 / (R (1 - k)^2)}).
#'   Choosing the wrong method doubles or halves the variance. Used only with
#'   replicate weights.
#' @param weight_scale Rescaling of sampling weights within the groups given
#'   by `weight_by` in [mnlfa_ic()] (usually countries; experimental):
#'   `"senate"` (default; every group has the same total weight, so groups
#'   contribute equally to parameters shared across them, such as the item
#'   slopes) or `"house"` (every group's weights sum to its sample size, so
#'   groups contribute in proportion to their samples). The terms follow the
#'   IEA's student senate and house weights. The overall total is always the
#'   number of persons. Without `weight_by` the two are identical. Cannot be
#'   changed with [infer()].
#' @param guessing_prior Prior for estimated lower asymptotes of 3PL items
#'   (`guessing` `NA` in [mnlfa_ic()]; experimental): `c(alpha, beta)` of a
#'   Beta prior, both at least 1 (default `c(5, 17)`, with mode 0.2), or `NULL`
#'   for none (plain maximum likelihood, the same as `c(1, 1)`). With a prior,
#'   Stage 1 maximizes the log-likelihood plus the log prior (the posterior
#'   mode), and the covariance includes the prior's curvature. Without one,
#'   estimates can approach 0, where the standard errors are unreliable (a
#'   warning says so). Cannot be changed with [infer()].
#' @param seed Optional seed for the bootstrap draws. The caller's random-number
#'   stream is left unchanged. A seed reproduces results exactly on the same
#'   machine; across platforms the multivariate normal draws can differ at the
#'   level of bootstrap noise (the wild cluster bootstrap draws do not).
#' @param verbose Print progress messages.
#'
#' @details With item covariates, the difficulty and slope-intercept forms are
#'   not reparameterizations of each other: a common effect of an item covariate
#'   is a common shift in latent-SD units in one and a common shift in logits in
#'   the other.
#'
#'   The score wild cluster bootstrap (`cluster_method = "wild"`, experimental)
#'   makes each draw from the clusters' contributions to the Stage-1 score: the
#'   cluster totals are multiplied by independent random weights with mean 0
#'   and variance 1, summed, and converted to a shift of the Stage-1 parameters
#'   with the model-based covariance, scaled by \eqn{\sqrt{G/(G-1)}}{sqrt(G/(G-1))}
#'   so that the draws have the cluster-robust (CR1) covariance. The weights
#'   are \eqn{\pm 1}{+-1} (Rademacher), or Webb's six-point weights when there
#'   are too few clusters for `M` distinct Rademacher draws
#'   (\eqn{2^G < M}{2^G < M}). The bootstrap is unrestricted and needs no
#'   refits. With it, the intervals for the variance impact and the item slopes
#'   also come from the draws, so every interval of a fit uses the same method.
#'
#' @return A list of class `mnlfa_control`.
#' @examples
#' mnlfa_control(M = 2000, seed = 1)
#' @export
mnlfa_control <- function(form = c("difficulty", "slope-intercept"), item_omit = NULL,
                          item_standardize = TRUE, anchor = "auto",
                          n_nodes = 21, em_tol = 0.005, em_stall = 0.5, newton_tol = 1e-4,
                          max_newton = 25, max_fallback = 3, fallback_em_iter = 50,
                          M = 10000, n_pilot = 2000, center = c("threshold", "estimate", "null"),
                          threshold = "sqrt2loglogN", level = 0.95, fdr = 0.05,
                          ci_effects = c("symmetric", "equal"), ci_dif = c("symmetric", "equal"),
                          vcov = c("auto", "model"), cluster_t = TRUE, cluster_method = c("sandwich", "wild"),
                          replicate_method = c("JK2", "JK2-half", "BRR"), fay = 0.5,
                          weight_scale = c("senate", "house"), guessing_prior = c(5, 17),
                          seed = NULL, verbose = FALSE) {
  weight_scale <- match.arg(weight_scale)
  form <- match.arg(form); center <- match.arg(center)
  ci_effects <- match.arg(ci_effects); ci_dif <- match.arg(ci_dif); vcov <- match.arg(vcov)
  cluster_method <- match.arg(cluster_method); replicate_method <- match.arg(replicate_method)
  if (!is.numeric(fay) || length(fay) != 1 || is.na(fay) || fay < 0 || fay >= 1)
    stop("`fay` must be a number in [0, 1).", call. = FALSE)
  .check_count <- function(v, nm, min = 1) {
    if (!is.numeric(v) || length(v) != 1 || is.na(v) || v < min || v != round(v))
      stop("`", nm, "` must be a whole number >= ", min, ".", call. = FALSE)
  }
  .check_prob <- function(v, nm) {
    if (!is.numeric(v) || length(v) != 1 || is.na(v) || v <= 0 || v >= 1)
      stop("`", nm, "` must be a number strictly between 0 and 1.", call. = FALSE)
  }
  .check_pos <- function(v, nm) {
    if (!is.numeric(v) || length(v) != 1 || is.na(v) || v <= 0)
      stop("`", nm, "` must be a positive number.", call. = FALSE)
  }
  .check_count(n_nodes, "n_nodes"); .check_count(max_newton, "max_newton")
  .check_count(max_fallback, "max_fallback", 0); .check_count(fallback_em_iter, "fallback_em_iter")
  .check_count(M, "M", 10); .check_count(n_pilot, "n_pilot", 10)
  .check_pos(em_tol, "em_tol"); .check_pos(newton_tol, "newton_tol")
  .check_prob(em_stall, "em_stall"); .check_prob(level, "level"); .check_prob(fdr, "fdr")
  if (!(identical(anchor, "auto") || (is.numeric(anchor) && length(anchor) == 1 && anchor >= 1 && anchor == round(anchor))))
    stop("`anchor` must be \"auto\" or an item number.", call. = FALSE)
  if (!(is.numeric(threshold) && length(threshold) == 1 && threshold > 0) &&
      !(is.character(threshold) && length(threshold) == 1 && threshold %in% c("sqrt2loglogN", "sqrtlogN", "bonferroni")))
    stop("`threshold` must be \"sqrt2loglogN\", \"sqrtlogN\", \"bonferroni\" or a positive number.", call. = FALSE)
  if (!is.null(item_omit) && (!is.list(item_omit) || is.null(names(item_omit))))
    stop("`item_omit` must be a named list, e.g. list(pos = \"noun\").", call. = FALSE)
  if (!is.logical(item_standardize) || length(item_standardize) != 1) stop("`item_standardize` must be TRUE or FALSE.", call. = FALSE)
  if (!is.logical(cluster_t) || length(cluster_t) != 1) stop("`cluster_t` must be TRUE or FALSE.", call. = FALSE)
  if (!is.logical(verbose) || length(verbose) != 1) stop("`verbose` must be TRUE or FALSE.", call. = FALSE)
  if (!is.null(guessing_prior) && (!is.numeric(guessing_prior) || length(guessing_prior) != 2 ||
                                 anyNA(guessing_prior) || any(guessing_prior < 1)))
    stop("`guessing_prior` must be NULL or two numbers >= 1 (Beta prior alpha and beta).", call. = FALSE)
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1)) stop("`seed` must be NULL or a number.", call. = FALSE)
  structure(list(form = form, item_omit = item_omit, item_standardize = item_standardize, anchor = anchor,
                 n_nodes = n_nodes, em_tol = em_tol, em_stall = em_stall, newton_tol = newton_tol,
                 max_newton = max_newton, max_fallback = max_fallback, fallback_em_iter = fallback_em_iter,
                 M = M, n_pilot = n_pilot, center = center, threshold = threshold, level = level, fdr = fdr,
                 ci_effects = ci_effects, ci_dif = ci_dif, vcov = vcov, cluster_t = cluster_t,
                 cluster_method = cluster_method, replicate_method = replicate_method, fay = fay,
                 weight_scale = weight_scale, guessing_prior = guessing_prior, seed = seed,
                 verbose = verbose),
            class = "mnlfa_control")
}

# Engine metric name for a form.
.form_metric <- function(form) if (identical(form, "slope-intercept")) "logit" else "difficulty"

#' @export
print.mnlfa_control <- function(x, ...) {
  cat("mnlfa_ic settings\n")
  utils::str(unclass(x), give.head = FALSE, no.list = TRUE)
  invisible(x)
}
