# Methods and helpers for mnlfa_ic objects.

.units <- function(object) {
  if (identical(object$control$form, "slope-intercept")) "logits; + = easier for higher values of the person covariate"
  else "latent SD; + = harder for higher values of the person covariate"
}

# Covariance the reported inference uses: "cluster", "replicate" or "model". From the
# Stage-3 settings when there is inference; otherwise what infer() would use
# (the Stage-1 covariance, unless mnlfa_control(vcov = "model") overrides it).
.vcov_used <- function(object) {
  used <- object$inference$settings$vcov_type
  if (!is.null(used)) return(used)
  type <- object$stage1$vcov_type
  if (!is.null(type) && type %in% c("cluster", "replicate") && !identical(object$control$vcov, "model")) type else "model"
}

.need_inference <- function(object) {
  if (is.null(object$inference)) {
    if (.vcov_singular(object$stage1))
      stop("No inference: the Stage-1 information matrix is singular, so the covariance is NA (see the warning ",
           "given when the model was fitted).", call. = FALSE)
    stop("No inference yet: run infer(object) or mnlfa_ic(..., inference = TRUE).", call. = FALSE)
  }
}

# With a design-based (cluster-robust or replicate) covariance: "sandwich" or
# "wild" (from the Stage-3 settings, else what infer() would use); NA otherwise.
.cluster_method_used <- function(object) {
  if (.vcov_used(object) == "model") return(NA_character_)
  used <- object$inference$settings$cluster_method
  if (!is.null(used)) return(used)
  if (is.null(object$control$cluster_method)) "sandwich" else object$control$cluster_method
}

.is_wild <- function(object) identical(.cluster_method_used(object), "wild")

# Short label of the design-based inference for print() and summary(), e.g.
# "cluster-robust, wild cluster bootstrap (30 clusters)" or
# "replicate weights, JK2 (75 zones)"; "" for model-based inference.
.cluster_label <- function(object) {
  type <- .vcov_used(object); f <- object$stage1
  if (type == "model") return("")
  wild <- .is_wild(object)
  if (type == "cluster" && isTRUE(f$cluster_is_person))
    return(sprintf("robust%s", if (wild) ", wild bootstrap" else ""))
  if (type == "cluster")
    return(sprintf("cluster-robust%s (%d clusters)", if (wild) ", wild cluster bootstrap" else "", f$n_clusters))
  units <- if (f$rep_method == "BRR") sprintf("%d replicates", f$replicate$n_replicates) else
    sprintf("%d zones", f$replicate$n_units)
  sprintf("replicate weights, %s%s (%s)", f$rep_method, if (wild) ", wild bootstrap" else "", units)
}

# Variance-impact or slope table from the wild bootstrap draws.
.wild_table <- function(object, which, level) {
  .need_inference(object)
  if (!isTRUE(all.equal(level, object$control$level)))
    stop("With the wild bootstrap, intervals are available only at the inference level (",
         object$control$level, "); use infer(object, level = ", level, ").", call. = FALSE)
  tab <- object$inference[[which]]
  tab[, intersect(c("est", "se", "ci_low", "ci_high", "p"), names(tab))]
}

# Wald inference for Stage-1 parameters that Stage 2 leaves unchanged (variance
# impact, slopes): estimate, SE, interval and p-value (H0: 0) from the Stage-1
# covariance the inference uses; t when it is design-based (G - 1 df for
# clusters, the replicate df for replicate weights).
# idx indexes .stage1_index().
.stage1_wald <- function(object, est, idx, level = object$control$level) {
  f <- object$stage1
  cluster <- .vcov_used(object) != "model"
  V <- .stage1_vcov(f, if (cluster) "auto" else "model")
  df <- if (!is.null(f$t_df)) f$t_df else f$n_clusters - 1
  se <- sqrt(diag(V)[idx])
  est <- unname(est)
  crit <- if (cluster) stats::qt(1 - (1 - level) / 2, df) else stats::qnorm(1 - (1 - level) / 2)
  p <- if (cluster) 2 * stats::pt(-abs(est / se), df) else 2 * stats::pnorm(-abs(est / se))
  data.frame(est = est, se = se, ci_low = est - crit * se, ci_high = est + crit * se, p = p, row.names = NULL)
}

# Variance impact (log-variance coefficients) with Wald intervals from Stage 1
# (bootstrap intervals with the wild cluster bootstrap).
.variance_table <- function(object, level = object$control$level) {
  ix <- .stage1_index(object$data$J, object$data$K)
  cbind(covariate = object$data$covariates,
        if (.is_wild(object)) .wild_table(object, "variance", level) else
          .stage1_wald(object, object$stage1$eta, ix$eta, level))
}

# Item slopes with Wald intervals from Stage 1 (bootstrap intervals with the
# wild cluster bootstrap).
.slope_table <- function(object, level = object$control$level) {
  ix <- .stage1_index(object$data$J, object$data$K)
  cbind(item = object$data$items,
        if (.is_wild(object)) .wild_table(object, "slopes", level) else
          .stage1_wald(object, object$stage1$alpha.vec, ix$a, level))
}

# Lower asymptotes of the 3PL items: fixed ones as given (no SE); estimated
# ones with Wald intervals computed on the logit scale and mapped back (SE by
# the delta method), or with the wild bootstrap from its draws.
.guess_table <- function(object, level = object$control$level) {
  f <- object$stage1; d <- object$data
  it <- object$coding$itemtype
  if (is.null(it) || !any(it == "3PL")) stop("The fit has no 3PL items.", call. = FALSE)
  j3 <- which(it == "3PL")
  gest <- if (is.null(f$guess_est)) rep(FALSE, d$J) else f$guess_est
  out <- data.frame(item = d$items[j3], estimated = gest[j3], est = unname(f$guess[j3]),
                    se = NA_real_, ci_low = NA_real_, ci_high = NA_real_)
  if (any(gest)) {
    je <- which(gest); rows <- match(je, j3)
    if (.is_wild(object)) {
      w <- .wild_table(object, "guessing", level)
      out[rows, c("se", "ci_low", "ci_high")] <- w[, c("se", "ci_low", "ci_high")]
    } else {
      cp <- 2 * d$K + 2 * d$J + (d$J - 1) * d$K + seq_along(je)
      gl <- .stage1_wald(object, stats::qlogis(f$guess[je]), cp, level)
      cj <- unname(f$guess[je])
      out$se[rows] <- gl$se * cj * (1 - cj)
      out$ci_low[rows] <- stats::plogis(gl$ci_low); out$ci_high[rows] <- stats::plogis(gl$ci_high)
    }
  }
  out
}

# Item types of a fit for print() and summary(), e.g. "item types: 20 2PL, 30
# 3PL (estimated guessing, Beta(5, 17) prior; experimental)"; NULL when every
# item is 2PL.
.itemtype_label <- function(object) {
  it <- object$coding$itemtype; f <- object$stage1
  if (is.null(it) || all(it == "2PL")) return(NULL)
  n_est <- sum(f$guess_est); n3 <- sum(it == "3PL")
  pr <- if (n_est == 0) "" else if (is.null(f$guess_prior)) ", no prior" else
    sprintf(", Beta(%s, %s) prior", format(f$guess_prior[1]), format(f$guess_prior[2]))
  g3 <- if (n_est == 0) "fixed guessing" else if (n_est == n3) paste0("estimated guessing", pr) else
    sprintf("guessing %d estimated%s, %d fixed", n_est, pr, n3 - n_est)
  lab <- c(`1PL` = "1PL (one common slope)", `2PL` = "2PL", `3PL` = paste0("3PL (", g3, "; experimental)"))
  n_t <- table(factor(it, levels = names(lab)))
  n_t <- n_t[n_t > 0]
  if (length(n_t) == 1) paste0("item type: ", lab[names(n_t)]) else
    paste0("item types: ", paste(n_t, lab[names(n_t)], collapse = ", "))
}

# Person covariates whose Stage-2 solution was not unique (tied slopes, as in
# the 1PL); the midpoint of the set of solutions is used (.lad_fit()).
.stage2_ties <- function(object) {
  nu <- object$stage2$nonunique
  if (is.null(nu) || !any(nu)) NULL else names(nu)[nu]
}

.print_stage2_ties <- function(ties) {
  if (length(ties) > 0)
    cat("Note: the Stage-2 solution was not unique for ", paste(ties, collapse = ", "),
        " (tied slopes); the midpoint of the set of solutions is used.\n", sep = "")
}

#' @export
print.mnlfa_ic <- function(x, digits = 3, ...) {
  d <- x$data; f <- x$stage1
  cat("MNLFA-IC: anchor-free DIF analysis\n")
  cat(sprintf("  %d persons, %d items; person covariates: %s\n", d$N, d$J, paste(d$covariates, collapse = ", ")))
  des <- x$coding$design
  cat("  item covariates:", if (is.null(des)) "none" else paste(names(des$coding), collapse = ", "), "\n")
  lab <- .itemtype_label(x)
  if (!is.null(lab)) cat("  ", lab, "\n", sep = "")
  if (!is.null(d$weights))
    cat("  sampling weights", if (is.null(d$weight_by)) "" else
          sprintf("(%s scaling within %d groups)", x$control$weight_scale, length(unique(d$weight_by))), "\n")
  cat(sprintf("  form: %s; Stage 1 %s (%d Newton steps, %d EM fallbacks)%s\n", x$control$form,
              if (f$convergence$converged) "converged" else "DID NOT CONVERGE",
              f$convergence$newton_iterations, f$convergence$em_fallbacks,
              if (.vcov_used(x) != "model") paste0("; ", .cluster_label(x)) else ""))
  .print_stage2_ties(.stage2_ties(x))
  cat("\nImpact on the latent mean (latent SD per unit):\n")
  if (is.null(x$inference)) {
    print(round(x$stage2$alpha, digits))
    cat(if (.vcov_singular(f)) "\nNo inference: the Stage-1 information matrix is singular (covariance NA).\n" else
          "\nNo inference yet: run infer(fit).\n")
  } else {
    im <- x$inference$impact
    tab <- data.frame(estimate = im$est, ci_low = im$ci_low, ci_high = im$ci_high, p = im$p, row.names = im$covariate)
    print(round(tab, digits))
    fl <- tapply(x$inference$residual$flag, factor(x$inference$residual$covariate, levels = d$covariates), sum)
    cat(sprintf("\nResidual DIF flagged (BH %g%%): %s\n", 100 * x$control$fdr,
                paste(sprintf("%s %d", names(fl), fl), collapse = ", ")))
  }
  cat("Use summary(), dif_table(), diagnose() for more.\n")
  invisible(x)
}

#' Summarize an mnlfa_ic fit
#'
#' The main results of an analysis: impact on the latent mean and
#' log-variance, item-covariate effects on DIF, joint tests for categorical
#' item covariates, impact for an item of each category, and flagged residual
#' DIF. See `vignette("MNLFAic")` for how to read each table.
#'
#' @param object An `mnlfa_ic` fit.
#' @param ... Unused.
#' @return An object of class `summary.mnlfa_ic` with tables `impact`,
#'   `variance`, `effects` (item-covariate effects, including implied
#'   categories), `joint` (joint tests per categorical item covariate),
#'   `category_impact` (impact for an item of each category with no residual
#'   DIF) and `flagged` (residual DIF flagged by Benjamini-Hochberg), and
#'   with 3PL items `guessing` (their lower asymptotes, as in [confint()]).
#' @example man-roxygen/example-fit.R
#' @examples
#' s <- summary(fit)
#' s
#' s$effects
#' @export
summary.mnlfa_ic <- function(object, ...) {
  .need_inference(object)
  inf <- object$inference
  sel <- function(df, cols) if (is.null(df)) NULL else df[, intersect(cols, names(df)), drop = FALSE]
  cols <- c("covariate", "term", "est", "se", "ci_low", "ci_high", "p")
  effects <- if (!is.null(inf$category_effects)) inf$category_effects else
             if (!is.null(inf$gamma)) cbind(covariate = rep(object$data$covariates, each = nrow(inf$gamma) / object$data$K), inf$gamma) else NULL
  flagged <- dif_table(object, flagged_only = TRUE)
  structure(list(call = object$call, data = object$data[c("N", "J", "K", "items", "covariates")],
                 form = object$control$form, units = .units(object), level = object$control$level,
                 fdr = object$control$fdr, convergence = object$stage1$convergence,
                 vcov_type = .vcov_used(object), cluster_method = .cluster_method_used(object),
                 cluster_label = .cluster_label(object),
                 impact = sel(inf$impact, cols), variance = .variance_table(object),
                 effects = sel(effects, cols), joint = inf$joint, category_impact = sel(inf$impact_by_category, cols),
                 flagged = flagged, itemtype_label = .itemtype_label(object), stage2_ties = .stage2_ties(object),
                 guessing = if (any(object$coding$itemtype == "3PL")) .guess_table(object) else NULL),
            class = "summary.mnlfa_ic")
}

#' @export
print.summary.mnlfa_ic <- function(x, digits = 3, ...) {
  rnd <- function(df) { if (is.null(df)) return(NULL); num <- vapply(df, is.numeric, logical(1)); df[num] <- lapply(df[num], round, digits); df }
  cat("MNLFA-IC: anchor-free DIF analysis\n")
  cat(sprintf("%d persons, %d items, %d person covariate(s); form: %s; %g%% intervals%s\n", x$data$N, x$data$J,
              x$data$K, x$form, 100 * x$level,
              if (!identical(x$vcov_type, "model")) paste0("; ", x$cluster_label) else ""))
  if (!is.null(x$itemtype_label)) cat(toupper(substr(x$itemtype_label, 1, 1)), substring(x$itemtype_label, 2), "\n", sep = "")
  if (!x$convergence$converged) cat("WARNING: Stage 1 did not converge (", x$convergence$stop_reason, ").\n", sep = "")
  .print_stage2_ties(x$stage2_ties)
  cat("\nImpact on the latent mean (latent SD per unit of the covariate):\n"); print(rnd(x$impact), row.names = FALSE)
  cat(sprintf("\nImpact on the latent log-variance (%s):\n", if (identical(x$cluster_method, "wild")) "bootstrap" else "Wald"))
  print(rnd(x$variance), row.names = FALSE)
  if (!is.null(x$effects)) {
    cat("\nItem-covariate effects on DIF (", x$units, "):\n", sep = ""); print(rnd(x$effects), row.names = FALSE)
  }
  if (!is.null(x$joint)) { cat("\nJoint tests for categorical item covariates:\n"); print(rnd(x$joint), row.names = FALSE) }
  if (!is.null(x$category_impact)) {
    cat("\nImpact for an item of each category with no residual DIF (latent SD):\n")
    print(rnd(x$category_impact), row.names = FALSE)
  }
  if (!is.null(x$guessing)) {
    g <- x$guessing
    if (any(g$estimated)) {
      cat(sprintf("\nEstimated lower asymptotes (guessing) of 3PL items (%s; intervals from logit(c)):\n",
                  if (identical(x$cluster_method, "wild")) "bootstrap" else "Wald"))
      print(rnd(g[g$estimated, c("item", "est", "se", "ci_low", "ci_high")]), row.names = FALSE)
    }
    if (any(!g$estimated)) {
      fx <- g[!g$estimated, ]
      vals <- unique(fx$est)
      cat(sprintf("\nFixed lower asymptotes: %d item(s), %s\n", nrow(fx),
                  if (length(vals) == 1) paste("all", format(vals)) else
                    paste0("from ", format(min(vals)), " to ", format(max(vals)))))
    }
  }
  cat(sprintf("\nResidual DIF flagged (Benjamini-Hochberg, FDR %g%%; %s):\n", 100 * x$fdr, x$units))
  if (nrow(x$flagged) == 0) cat("  none\n") else
    print(rnd(x$flagged[, c("item", "covariate", "est", "ci_low", "ci_high", "p_bh", "total")]), row.names = FALSE)
  invisible(x)
}

#' Coefficients of an mnlfa_ic fit
#'
#' Point estimates from an `mnlfa_ic` fit, one type of parameter at a time.
#'
#' @param object An `mnlfa_ic` fit.
#' @param type `"mean"` (default; impact on the latent
#'   mean), `"variance"` (impact on the latent log-variance), `"effects"`
#'   (item-covariate effects on DIF, with implied categories), `"residual"` or
#'   `"total"` (residual and total DIF, items in rows and person covariates in
#'   columns; residual DIF is `NA` where the item covariates fit an item
#'   exactly, e.g. the only item in a category), `"slopes"` or `"intercepts"`
#'   (baseline item parameters, for the
#'   reference person with all covariates at 0), or `"guessing"` (the lower
#'   asymptotes of 3PL items, fixed or estimated; `NA` for other items).
#' @param ... Unused.
#' @return A named vector, or a matrix for `"residual"` and `"total"`.
#' @example man-roxygen/example-fit.R
#' @examples
#' coef(fit)              # impact on the latent mean
#' coef(fit, "effects")   # item-covariate effects on DIF
#' coef(fit, "residual")  # residual DIF, items x person covariates
#' @export
coef.mnlfa_ic <- function(object, type = c("mean", "variance", "effects", "residual", "total", "slopes", "intercepts",
                                         "guessing"), ...) {
  type <- match.arg(type)
  s2 <- object$stage2; f <- object$stage1
  switch(type,
    mean = s2$alpha,
    variance = f$eta,
    effects = {
      des <- object$coding$design
      if (is.null(des)) return(numeric(0))
      out <- unlist(lapply(object$data$covariates, function(c) {
        e <- .full_category_effects(s2$gamma[[c]], des); stats::setNames(e, paste(c, names(e), sep = ":")) }))
      out
    },
    residual = { e <- s2$eps; e[.structural_zero_of(object)] <- NA; e },
    total = s2$nu_total,
    slopes = f$alpha.vec,
    intercepts = f$beta.vec,
    guessing = if (is.null(f$guess)) stats::setNames(rep(NA_real_, length(f$alpha.vec)), names(f$alpha.vec)) else f$guess)
}

#' Confidence intervals for an mnlfa_ic fit
#'
#' Confidence intervals from an `mnlfa_ic` fit, one type of parameter at a
#' time.
#'
#' @param object An `mnlfa_ic` fit with inference.
#' @param parm `"mean"` (default; impact on the latent mean),
#'   `"variance"` (impact on the latent log-variance), `"effects"`
#'   (item-covariate effects on DIF, with implied categories), `"residual"` or
#'   `"total"` (residual and total DIF, one row per item and person
#'   covariate), `"slopes"` (baseline item slopes, one row per item), or
#'   `"guessing"` (lower asymptotes of 3PL items, one row per 3PL item;
#'   experimental).
#' @param level Confidence level. The bootstrap intervals are computed when the
#'   model is fitted, at the level set by `mnlfa_control(level = )` (default
#'   0.95), so `level` must equal that value. For intervals at a different
#'   level, rerun the bootstrap with `infer(object, level = )`, which reuses the
#'   Stage-1 fit. The Wald intervals for `"variance"`, `"slopes"` and
#'   `"guessing"` can be
#'   computed at any level. As a result, `level` can only be changed here for
#'   these, and not with the wild cluster bootstrap.
#' @param ... Unused.
#' @details The variance impact and the slopes are not changed by the
#'   identifying (Stage-2) step, so their intervals are Wald intervals from the
#'   Stage-1 covariance rather than bootstrap intervals. With `cluster =`, that
#'   covariance is cluster-robust and the intervals use a t distribution with
#'   G - 1 degrees of freedom (unless the inference was run with
#'   `vcov = "model"`). These two types do not need the bootstrap inference.
#'   The exception is the wild cluster bootstrap
#'   (`mnlfa_control(cluster_method = "wild")`, experimental): then their
#'   intervals also come from the bootstrap draws, so they need the inference
#'   and are available only at its level. Estimated lower asymptotes are
#'   treated the same way; their intervals are computed for logit(c) and
#'   mapped back, so they stay within (0, 1), and the standard error is by the
#'   delta method. With a prior (`mnlfa_control(guessing_prior = )`), the
#'   covariance includes the prior's curvature.
#' @return A data frame with the covariate (and the term or item, where
#'   relevant), the estimate `est`, and the confidence limits `ci_low` and
#'   `ci_high`. For `"slopes"`, also the standard error `se`. For
#'   `"guessing"`, the item, `estimated` (`FALSE` for fixed values, which have
#'   no standard error or interval), `est`, `se`, `ci_low` and `ci_high`.
#' @example man-roxygen/example-fit.R
#' @examples
#' confint(fit)                            # impact on the latent mean
#' confint(fit, "effects")
#' confint(fit, "variance", level = 0.9)   # Wald intervals, any level
#' confint(fit, "slopes")                  # item slopes, with standard errors
#' @export
confint.mnlfa_ic <- function(object, parm = c("mean", "variance", "effects", "residual", "total", "slopes",
                                              "guessing"),
                             level = object$control$level, ...) {
  parm <- match.arg(parm)
  if (parm == "variance") return(.variance_table(object, level)[, c("covariate", "est", "ci_low", "ci_high")])
  if (parm == "slopes") return(.slope_table(object, level)[, c("item", "est", "se", "ci_low", "ci_high")])
  if (parm == "guessing") return(.guess_table(object, level))
  .need_inference(object)
  if (!isTRUE(all.equal(level, object$control$level)))
    stop("The inference was run at level ", object$control$level, "; use infer(object, level = ", level, ").", call. = FALSE)
  inf <- object$inference
  out <- switch(parm,
    mean = inf$impact[, c("covariate", "est", "ci_low", "ci_high")],
    effects = if (!is.null(inf$category_effects)) inf$category_effects[, c("covariate", "term", "est", "ci_low", "ci_high")] else
              if (!is.null(inf$gamma)) inf$gamma[, c("term", "est", "ci_low", "ci_high")] else NULL,
    residual = dif_table(object)[, c("item", "covariate", "est", "ci_low", "ci_high")],
    total = dif_table(object, type = "total")[, c("item", "covariate", "est", "ci_low", "ci_high")])
  if (!is.null(out)) rownames(out) <- NULL
  out
}

#' Covariance of the Stage-1 estimates
#'
#' The covariance of the Stage-1 parameters that the inference uses
#' (model-based, cluster-robust or replicate-weight).
#'
#' Stage 1 fixes the DIF of one item (the anchor) at 0 for bookkeeping, so its
#' impact and DIF parameters, labeled `stage1_impact:` and `stage1_dif:`
#' (logits, relative to the anchor; the anchor has no row), are not the
#' reported impact and DIF. Their uncertainty comes from the bootstrap: see
#' [confint()] and [dif_table()]. The blocks for the log-variance
#' (`logvar:`), the slopes (`slope:`), the intercepts (`intercept:`) and the
#' logits of estimated lower asymptotes (`logit_guessing:`) do not depend on
#' the anchor.
#'
#' @param object An `mnlfa_ic` fit.
#' @param ... Unused.
#' @return A named covariance matrix.
#' @export
vcov.mnlfa_ic <- function(object, ...) {
  f <- object$stage1; d <- object$data
  V <- .stage1_vcov(f, if (.vcov_used(object) != "model") "auto" else "model")
  others <- setdiff(seq_len(d$J), f$anchor)
  nm <- c(paste0("stage1_impact:", d$covariates), paste0("logvar:", d$covariates), paste0("slope:", d$items),
          paste0("intercept:", d$items),
          as.vector(t(outer(d$items[others], d$covariates, function(i, c) paste0("stage1_dif:", i, ":", c)))),
          if (!is.null(f$guess_est)) paste0("logit_guessing:", d$items[f$guess_est]))
  dimnames(V) <- list(nm, nm)
  V
}

#' Item-level DIF table
#'
#' One row per item and person covariate, with residual (item-specific) DIF or
#' total DIF, its confidence interval and tests, and the part explained by the
#' item covariates.
#'
#' @param object An `mnlfa_ic` fit with inference.
#' @param type `"residual"` (default) or `"total"` DIF for the estimates,
#'   confidence intervals and p-values. The `flag` column always refers to
#'   residual DIF.
#' @param flagged_only Only rows flagged by Benjamini-Hochberg (residual DIF).
#' @return A data frame with one row per item and person covariate and columns:
#'   * `item`, `covariate`: the item and the person covariate;
#'   * `est`, `se`, `ci_low`, `ci_high`, `p`: estimate, bootstrap standard
#'     error, confidence interval and p-value of the DIF chosen by `type`;
#'   * `p_bh` (residual DIF only): Benjamini-Hochberg-adjusted p-value;
#'   * `flag`: residual DIF flagged at the false discovery rate set in
#'     [mnlfa_control()];
#'   * `total`, `explained`, `residual`: point estimates of total DIF and its
#'     two parts (total = explained + residual);
#'   * the item covariates of each item (if any).
#' @example man-roxygen/example-fit.R
#' @examples
#' dif_table(fit)
#' dif_table(fit, type = "total")
#' dif_table(fit, flagged_only = TRUE)
#' @export
dif_table <- function(object, type = c("residual", "total"), flagged_only = FALSE) {
  type <- match.arg(type)
  .need_inference(object)
  inf <- object$inference; d <- object$data
  r <- inf$residual; t <- inf$total
  src <- if (type == "residual") r else t
  out <- data.frame(item = d$items[src$item], covariate = src$covariate, est = src$est, se = src$se,
                    ci_low = src$ci_low, ci_high = src$ci_high, p = src$p, stringsAsFactors = FALSE)
  if (type == "residual") out$p_bh <- r$p_bh
  out$flag <- r$flag
  out$total <- t$est; out$residual <- r$est; out$explained <- t$est - r$est
  des <- object$coding$design
  if (!is.null(des)) out <- cbind(out, des$data[src$item, , drop = FALSE], row.names = NULL)
  if (flagged_only) out <- out[out$flag, , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Identification diagnostics
#'
#' Two descriptions of how much residual DIF the identification can absorb,
#' computed from the estimated slopes and the item covariates: a tolerance
#' table (how many same-signed residual-DIF items each group of items could
#' contain before identification fails) and a report on the Stage-2 design.
#'
#' Neither uses the estimated residual DIF. The sparsity assumption concerns
#' the true, unknown pattern of residual DIF, and cannot be tested from the
#' data. To check whether a hypothesized pattern of residual DIF would be
#' identified, and by what margin, use [ml1_condition_check()].
#'
#' @param object An `mnlfa_ic` fit.
#' @param groups Named list of item-index vectors for the tolerance table.
#'   Default: the levels of each categorical item covariate and the lowest and
#'   highest 10% of each continuous one.
#' @param tolerance Compute the tolerance table.
#' @param n_random Number of random orders in the tolerance table.
#' @return A list of class `mnlfa_ic_diagnostics` with
#'   * `tolerance` (or `NULL` without item covariates or with
#'     `tolerance = FALSE`): a data frame with, per group of items, the number
#'     of items (`n_items`) and the number of same-signed residual-DIF items
#'     the group could absorb when they are added in order of decreasing slope
#'     (`by_lambda`, typically the worst case) and over random orders (median
#'     `random_median` and 5th percentile `random_p05`);
#'   * `design`: a list with the correlations of the slopes with the item
#'     covariates, the condition number and the highest-leverage items.
#' @example man-roxygen/example-fit.R
#' @examples
#' dg <- diagnose(fit, n_random = 50)
#' dg
#' dg$tolerance
#' @export
diagnose <- function(object, groups = NULL, tolerance = TRUE, n_random = 200) {
  d <- object$data; f <- object$stage1
  W <- .W_of(object); metric <- .form_metric(object$control$form)
  tol <- NULL
  if (tolerance && !is.null(W)) {
    if (is.null(groups)) {
      groups <- list(); des <- object$coding$design
      for (v in names(des$coding)) {
        cd <- des$coding[[v]]; xv <- des$data[[v]]
        if (cd$type == "categorical") {
          for (lv in cd$levels) groups[[paste0(v, "=", lv)]] <- which(as.character(xv) == lv)
        } else {
          q <- stats::quantile(xv, c(0.1, 0.9))
          groups[[paste0(v, " lowest 10%")]] <- which(xv <= q[1])
          groups[[paste0(v, " highest 10%")]] <- which(xv >= q[2])
        }
      }
    }
    tol <- .ml1_tolerance_table(f$alpha.vec, W, groups, sign = 1, metric = metric, n_random = n_random)
  }
  design <- .ml1_design_report(f$alpha.vec, W, metric)
  design$leverage_top$item <- d$items[design$leverage_top$item]
  rownames(design$leverage_top) <- NULL
  structure(list(tolerance = tol, design = design), class = "mnlfa_ic_diagnostics")
}

#' @export
print.mnlfa_ic_diagnostics <- function(x, digits = 3, ...) {
  if (!is.null(x$tolerance)) {
    cat("Tolerance: same-signed residual-DIF items each group could absorb before identification fails\n",
        "(by_lambda: highest-slope items first; random_median / random_p05: over random orders):\n", sep = "")
    print(x$tolerance, row.names = FALSE)
    cat("\n")
  }
  ds <- x$design
  cat(sprintf("Stage-2 design: %d items, %d columns; condition number %.2f\n", ds$J, ds$p, ds$condition_number))
  if (!is.null(ds$cor_slope_with_W)) {
    cat("Correlation of slopes with item covariates:\n")
    print(round(ds$cor_slope_with_W, digits))
  }
  cat(sprintf("Highest-leverage items (mean leverage %.3f):\n", ds$leverage_mean))
  lt <- ds$leverage_top; lt$leverage <- round(lt$leverage, digits)
  print(lt, row.names = FALSE)
  invisible(x)
}
