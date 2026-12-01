# MNLFAic (development version)

* Stage-3 results no longer depend on the Stage-1 anchor. The bootstrap drew
  the anchored Stage-1 parameters (slope-intercept form), in which a change of
  anchor is nonlinear, so draws made with different anchors were not
  equivalent; residual-DIF standard errors could differ by several percent,
  enough to change a flag. The draws are now made for the impact, slopes and
  difficulty DIF centered over items, where the anchor does not appear: the
  same seed gives the same results for any anchor, and the draws use the
  symmetric square root of their covariance. Stage-3 results therefore differ
  from earlier versions for a given seed. Stages 1 and 2 are unchanged.
* When Stage 2 has more than one solution, as with tied slopes (a 1PL with an
  even number of items, for example), it now uses the midpoint of the set of
  solutions: the average of the quantile-regression solutions just below and
  just above the median. Previously the solver returned one end of the set,
  which one depending on the Stage-1 anchor. Fits with a unique Stage-2
  solution are unchanged. `print()` and `summary()` note a tie. In the
  slope-intercept form, whose Stage-2 design has unweighted columns for
  categorical item covariates, ties also occur in some bootstrap draws with
  2PL items.
* Residual-DIF p-values now count a bootstrap draw exactly as extreme as the
  estimate: p = mean(|e| >= |est|), where it was mean(|e| > |est|). Residuals
  on the fitted plane were 0 only up to round-off, so such ties, mainly draws
  in which a residual is 0, were counted or not by round-off (and could
  depend on the anchor). Stage 2 now sets them to exactly 0. A residual
  estimated as 0 now has p = 1 (it could get a small p-value, and a flag,
  before). With the default threshold centering, other p-values rise by at
  most a few draws' share; with `center = "estimate"`, where draws often
  return a residual to 0, they can rise considerably.
* A residual whose item is fit exactly by the item covariates, such as the
  only item in a category of a categorical item covariate, cannot be
  estimated. `mnlfa_ic()` now warns, and its residual DIF is reported as `NA`
  and left out of the Benjamini-Hochberg adjustment (previously an estimate of
  0 with a meaningless p-value).
* `vcov()` labels the anchored Stage-1 impact and DIF parameters
  `stage1_impact:` and `stage1_dif:` (previously `impact:` and `dif:`), since
  they are not the reported impact and DIF, and now has a help page saying
  which blocks do not depend on the anchor.
* A `guessing_prior` with alpha = 1 or beta = 1 (allowed, but with its mode at
  0 or 1) no longer stops the fit: the asymptotes start at the prior mean.
* When the Stage-1 information matrix is singular (typically an estimated
  lower asymptote at 0 under maximum likelihood or a prior with alpha = 1),
  `mnlfa_ic()` now returns the fit with its estimates, an `NA` covariance and
  no bootstrap inference, with a warning, instead of stopping with an error
  from `solve()`. `print()`, `summary()` and `infer()` say why there is no
  inference.
* `ml1_inference()` now uses the replication method and Fay factor in its
  `control`, and rejects `vcov = "model"` for weighted fits, as `mnlfa_ic()`
  and `infer()` do.

* New `itemtype` argument of `mnlfa_ic()` (and `mnlfa_fit()`): `"2PL"`
  (default), `"1PL"` (one slope shared by all items and estimated; the latent
  metric is unchanged), or one entry per item, in which case the 1PL items
  share one slope. The 1PL is fitted as a linear restriction of the 2PL, so
  its score and information follow from the 2PL ones; standard errors, the
  cluster-robust and replicate covariances and the wild bootstrap all work
  with it.
* Experimental: 3PL items, `itemtype = "3PL"`, with lower asymptotes
  (guessing) that are estimated or fixed at values given in the new
  `guessing` argument of `mnlfa_ic()` and `mnlfa_fit()` (`NA`, or no
  `guessing`, means estimated). Estimated asymptotes have a Beta(5, 17) prior
  by default, set by `mnlfa_control(guessing_prior = )`; `NULL` gives plain
  maximum likelihood, with a warning when an estimate comes within 0.01 of 0
  or 1. DIF stays on difficulty or intercepts, and its identification is
  unchanged. The score and Louis information use the 3PL's non-canonical
  link; every covariance option works with it, with the prior's curvature
  included. `coef(fit, "guessing")` returns the asymptotes,
  `confint(fit, "guessing")` gives Wald intervals for the estimated ones
  (computed for logit(c); from the draws with the wild bootstrap), and
  `summary()` lists them. `simulate()` uses them, and `simulate_mnlfa_ic()`
  has a new `guessing` argument for simulating 3PL items.

* Experimental: sampling weights and replicate-weight variance, for
  international assessments such as TIMSS, PIRLS and PISA. New arguments of
  `mnlfa_ic()`: `weights`, `weight_by` (groups, usually countries, within
  which the weights are rescaled; `mnlfa_control(weight_scale = )` chooses
  senate (default) or house scaling) and `replicate_weights`
  (`mnlfa_control(replicate_method = c("JK2", "JK2-half", "BRR"), fay = )`).
  Stage 1 maximizes the weighted log-likelihood; the replicate covariance
  uses a one-step approximation, so replicates are not refitted. Without
  replicate weights, the covariance is weighted cluster-robust (with
  `cluster =`) or weighted robust. `ilsa_replicates()` builds TIMSS/PIRLS
  jackknife replicate weights from the zone variables. The wild bootstrap
  (`cluster_method = "wild"`) also works with replicate weights.
* `mnlfa_ic()` now stops when an item has no responses among persons with a
  nonzero value of a person covariate (e.g., an item not administered in a
  country), whose DIF cannot be estimated.

* Experimental: score wild cluster bootstrap for clustered data,
  `mnlfa_control(cluster_method = "wild")`, also available without refitting
  through `infer(fit, cluster_method = "wild")`. Each draw combines the
  clusters' Stage-1 score totals with random weights (Rademacher, or Webb's
  six-point weights with few clusters), so the draws have the cluster-robust
  covariance without assuming its shape, need no refits, and are identical
  across platforms for a given seed. With it, the intervals for the variance
  impact and the item slopes also come from the draws. The default is
  unchanged (`"sandwich"`).

* `confint(fit, "slopes")` gives Wald standard errors and intervals for the
  item slopes, from the Stage-1 covariance (cluster-robust with `cluster =`).
  Like the variance impact, the slopes are not changed by the identifying
  step, so they do not need the bootstrap, and any `level` can be used
  (except with the wild cluster bootstrap, below).
* `vcov()` now returns the covariance that the inference uses: the
  model-based one after `infer(fit, vcov = "model")` on a clustered fit,
  instead of always the cluster-robust one.

* `print()` and `summary()` now label the covariance that the inference
  actually used. Previously, a fit with `cluster =` was labeled
  "cluster-robust" even after `infer(fit, vcov = "model")`, which reruns the
  inference with the model-based covariance. The estimates, intervals and
  p-values were not affected.

# MNLFAic 0.1.1

* First CRAN submission. No changes to the package code: a test that
  reproduces bootstrap draws made on one platform is skipped on CRAN, since
  `MASS::mvrnorm()` gives platform-dependent draws.

# MNLFAic 0.1.0

* First release: anchor-free inference for uniform (i.e., difficulty, or
  optionally, intercept) DIF in moderated nonlinear factor analysis with
  person and item covariates (`mnlfa_ic()`), with summaries, item-level
  tables, simulation from chosen values or from a
  fitted model, diagnostics, stage functions for advanced use, and two vignettes.
* The cluster-robust covariance (`cluster =`) is experimental.
