# =======================================================================
# aiDIF 0.3.0 -- responses.R
#
# Response-level workflow. Up to 0.2.0 every entry point took item
# parameter estimates that the user had to calibrate elsewhere, and the
# paired design required a cross-condition covariance matrix that no
# standard calibration produces. This file adds:
#
#   simulate_aidif_responses()  paired human/AI item scores with known
#                               DIF and DASB, for method evaluation
#   paired_cross_cov()          respondent-level bootstrap estimate of
#                               Cov(theta_hat^H, theta_hat^A) per group
#   fit_aidif_responses()       calibrate both conditions in mirt, build
#                               the cross-condition covariance, and run
#                               fit_aidif() in one call
#
# mirt stays in Suggests. Every function here checks for it at call time.
# =======================================================================


# -----------------------------------------------------------------------
#' Simulate paired human and AI item scores
#'
#' Generates item responses for two groups of examinees, each response
#' scored twice: once by human raters and once by an AI scoring engine.
#' Both scoring conditions follow a unidimensional logistic graded response
#' model (a two-parameter logistic model when \code{n_cat = 2}). The two
#' scores of the same response are linked through a Gaussian copula, so
#' each condition's marginal model is exactly the stated IRT model while
#' \code{agreement} controls how closely the AI score tracks the human
#' score.
#'
#' @section Data-generating model:
#' For examinee \eqn{p} in group \eqn{g} with trait
#' \eqn{\theta_p \sim N(\mu_g, 1)} (\eqn{\mu_R = 0}, \eqn{\mu_F =}
#' \code{impact}), the score of item \eqn{i} under condition \eqn{s} has
#' \deqn{P(Y_{pis} \ge k) = \mathrm{logit}^{-1}(a_{is}\theta_p + d_{igsk}).}
#' Intercepts are built as
#' \deqn{d_{igsk} = d_{ik} + \mathrm{DIF}_i[g = F] +
#'   \mathrm{drift}[s = A] + \mathrm{DASB}_i[g = F, s = A],}
#' and AI slopes are \eqn{a_{iA} = } \code{ai_slope} \eqn{\times a_{iH}}.
#' With \code{ai_slope = 1} the true DASB of item \eqn{i} on the intercept
#' metric is \code{dasb_mag} for items in \code{dasb_items} and zero
#' otherwise.
#'
#' The two scores share a pair of uniform variates
#' \eqn{(U^H, U^A)} drawn from a Gaussian copula with correlation
#' \code{agreement}; each score is obtained by inverting its own
#' cumulative category probabilities at its uniform. \code{agreement = 1}
#' gives the strongest dependence the two marginal models allow;
#' \code{agreement = 0} gives conditionally independent scores, which is
#' also the right model for an independent design in which different
#' responses are scored by each source.
#'
#' @param n_per_group Number of examinees per group. Default \code{500}.
#' @param n_items Number of items. Default \code{10}.
#' @param n_cat Number of score categories per item (\eqn{\ge 2}).
#'   Default \code{2}.
#' @param impact Focal-group trait mean (reference mean is 0). Default
#'   \code{0.5}.
#' @param dif_items,dif_mag Items with intrinsic DIF (present under both
#'   scoring conditions) and its size on the intercept metric.
#' @param dasb_items,dasb_mag Items with Differential AI Scoring Bias
#'   (focal-group intercept shift under AI scoring only) and its size.
#'   Use \code{integer(0)} for the null.
#' @param ai_drift Uniform intercept shift added under AI scoring to all
#'   items in both groups. Default \code{0.1}.
#' @param ai_slope Multiplier for AI slopes relative to human slopes.
#'   Default \code{1}.
#' @param agreement Copula correlation between the human and AI scores of
#'   the same response, in \eqn{[0, 1)}. Default \code{0.8}.
#' @param seed Random seed, or \code{NULL}. Default \code{NULL}.
#'
#' @return A list of class \code{"aidif_responses"} with \code{human} and
#'   \code{ai} (data frames of integer scores \code{0, ..., n_cat - 1},
#'   one row per examinee, same row order), \code{group} (a factor with
#'   levels \code{"reference"} and \code{"focal"}), \code{theta}, and
#'   \code{truth}, a list holding the generating parameters and the true
#'   item-level DASB.
#'
#' @examples
#' sim <- simulate_aidif_responses(n_per_group = 200, n_items = 6,
#'                                 n_cat = 3, dasb_items = 2, seed = 1)
#' table(sim$human[, 2], sim$ai[, 2])
#' sim$truth$dasb
#'
#' @seealso \code{\link{fit_aidif_responses}}
#' @export
# -----------------------------------------------------------------------
simulate_aidif_responses <- function(n_per_group = 500L,
                                     n_items     = 10L,
                                     n_cat       = 2L,
                                     impact      = 0.5,
                                     dif_items   = 1L,
                                     dif_mag     = 0.5,
                                     dasb_items  = 3L,
                                     dasb_mag    = 0.5,
                                     ai_drift    = 0.1,
                                     ai_slope    = 1,
                                     agreement   = 0.8,
                                     seed        = NULL) {
  
  .check_count(n_per_group, "n_per_group", min = 10L)
  .check_count(n_items, "n_items", min = 3L)
  .check_count(n_cat, "n_cat", min = 2L)
  .check_scalar(impact, "impact")
  .check_scalar(dif_mag, "dif_mag")
  .check_scalar(dasb_mag, "dasb_mag")
  .check_scalar(ai_drift, "ai_drift")
  .check_scalar(ai_slope, "ai_slope")
  if (ai_slope <= 0) stop("`ai_slope` must be positive.", call. = FALSE)
  .check_scalar(agreement, "agreement")
  if (agreement < 0 || agreement >= 1) {
    stop("`agreement` must be in [0, 1).", call. = FALSE)
  }
  .check_items(dif_items, n_items, "dif_items")
  .check_items(dasb_items, n_items, "dasb_items")
  
  if (!is.null(seed)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
      on.exit(assign(".Random.seed", old_seed, envir = globalenv()),
              add = TRUE)
    } else {
      on.exit(rm(".Random.seed", envir = globalenv()), add = TRUE)
    }
    set.seed(seed)
  }
  
  n_items <- as.integer(n_items)
  n_cat   <- as.integer(n_cat)
  n_thr   <- n_cat - 1L
  N       <- 2L * as.integer(n_per_group)
  
  # Item parameters on the human metric.
  a_h <- stats::runif(n_items, 0.8, 1.8)
  base_thr <- if (n_thr == 1L) 0 else seq(1.5, -1.5, length.out = n_thr)
  loc <- stats::runif(n_items, -0.5, 0.5)
  d_base <- outer(loc, base_thr, `+`)           # n_items x n_thr, decreasing
  a_a <- ai_slope * a_h
  
  dif_vec  <- numeric(n_items); dif_vec[dif_items]   <- dif_mag
  dasb_vec <- numeric(n_items); dasb_vec[dasb_items] <- dasb_mag
  
  group <- factor(rep(c("reference", "focal"), each = n_per_group),
                  levels = c("reference", "focal"))
  foc   <- group == "focal"
  theta <- stats::rnorm(N, mean = ifelse(foc, impact, 0), sd = 1)
  
  # Gaussian copula: correlated uniforms per (examinee, item).
  z_h <- matrix(stats::rnorm(N * n_items), N, n_items)
  z_e <- matrix(stats::rnorm(N * n_items), N, n_items)
  z_a <- agreement * z_h + sqrt(1 - agreement^2) * z_e
  u_h <- stats::pnorm(z_h)
  u_a <- stats::pnorm(z_a)
  
  draw <- function(a, d_mat, u) {
    # d_mat: N x n_thr intercepts for this item, per examinee.
    # Y = number of thresholds k with U < P(Y >= k).
    eta <- a * theta + d_mat
    p_ge <- stats::plogis(eta)
    rowSums(u < p_ge)
  }
  
  human <- ai <- matrix(0L, N, n_items)
  for (i in seq_len(n_items)) {
    d_h <- matrix(d_base[i, ], N, n_thr, byrow = TRUE) + dif_vec[i] * foc
    d_a <- d_h + ai_drift + dasb_vec[i] * foc
    human[, i] <- as.integer(draw(a_h[i], d_h, u_h[, i]))
    ai[, i]    <- as.integer(draw(a_a[i], d_a, u_a[, i]))
  }
  
  nm <- paste0("item", seq_len(n_items))
  human <- as.data.frame(human); names(human) <- nm
  ai    <- as.data.frame(ai);    names(ai)    <- nm
  
  dasb_true <- stats::setNames(dasb_vec, nm)
  if (ai_slope != 1) {
    attr(dasb_true, "note") <- paste(
      "ai_slope != 1: true DASB on the intercept metric is given for the",
      "common theta scale; per-group standardised calibrations add",
      "(ai_slope - 1) * a_i * impact to each item.")
  }
  
  structure(
    list(human = human,
         ai    = ai,
         group = group,
         theta = theta,
         truth = list(a_human = stats::setNames(a_h, nm),
                      a_ai    = stats::setNames(a_a, nm),
                      d_base  = d_base,
                      dif     = stats::setNames(dif_vec, nm),
                      dasb    = dasb_true,
                      impact  = impact, ai_drift = ai_drift,
                      ai_slope = ai_slope, agreement = agreement,
                      n_cat = n_cat)),
    class = "aidif_responses")
}


#' @export
print.aidif_responses <- function(x, ...) {
  tab <- table(x$group)
  cat("Simulated paired human/AI scores\n")
  cat(sprintf("  Examinees: %d reference, %d focal   Items: %d   Categories: %d\n",
              tab[["reference"]], tab[["focal"]], ncol(x$human),
              x$truth$n_cat))
  cat(sprintf("  Exact human-AI agreement: %.3f\n",
              mean(as.matrix(x$human) == as.matrix(x$ai))))
  dasb <- x$truth$dasb
  cat("  True DASB items: ",
      if (any(dasb != 0)) paste(names(dasb)[dasb != 0], collapse = ", ")
      else "none", "\n", sep = "")
  invisible(x)
}


# -----------------------------------------------------------------------
#' Bootstrap cross-condition covariance for paired scoring designs
#'
#' In a paired design the same responses are scored by humans and by an AI
#' engine, so the two calibrations are correlated and
#' \code{scoring_bias_test(design = "paired")} needs
#' \eqn{\mathrm{Cov}(\hat\theta^H, \hat\theta^A)} within each group. No
#' single calibration produces this matrix. \code{paired_cross_cov()}
#' estimates it by resampling examinees within group, refitting both
#' calibrations on the same resample, and correlating the two parameter
#' vectors across replicates.
#'
#' @section Estimator:
#' With \code{type = "correlation"} (default), the bootstrap supplies only
#' the cross-condition correlation matrix \eqn{\hat R_g}, which is rescaled
#' by the model-based standard errors:
#' \eqn{\widehat{\mathrm{Cov}}_g = S^H_g \hat R_g S^A_g}, with \eqn{S}
#' the diagonal matrices of model-based standard errors. Because
#' \eqn{|\hat r| \le 1}, the paired variance of every DASB contrast is then
#' guaranteed non-negative, and the result is on the same footing as the
#' marginal variances \code{scoring_bias_test()} already uses.
#' \code{type = "covariance"} returns the raw bootstrap cross-covariance.
#'
#' @param human_resp,ai_resp Data frames or matrices of item scores, one
#'   row per examinee, with identical dimensions, column names, and row
#'   order (row \eqn{p} of each holds the two scores of the same response).
#' @param group Vector of length \code{nrow(human_resp)} with exactly two
#'   distinct values.
#' @param groups Character vector of length two: reference and focal group
#'   labels, in that order. Defaults to the factor levels (or sorted unique
#'   values) of \code{group}.
#' @param itemtype Passed to \code{\link[mirt]{multipleGroup}}. Default
#'   \code{NULL} uses \code{"2PL"} for dichotomous and \code{"graded"} for
#'   polytomous items.
#' @param n_boot Number of bootstrap replicates. Default \code{200}.
#' @param type \code{"correlation"} (default) or \code{"covariance"}. See
#'   Estimator.
#' @param fits Optional list with elements \code{human} and \code{ai}:
#'   full-sample \code{MultipleGroupClass} fits with \code{SE = TRUE}. Used
#'   for the model-based standard errors and as bootstrap starting values.
#'   Fitted internally when \code{NULL}.
#' @param cores Number of worker processes. Default \code{1}. Values above
#'   one use a PSOCK cluster from \pkg{parallel}, which works on all
#'   platforms.
#' @param seed Random seed for the resampling, or \code{NULL}.
#' @param verbose Print progress. Default \code{FALSE}.
#'
#' @return A list of class \code{"aidif_cross_cov"} with elements
#'   \code{group.1} and \code{group.2} (cross-covariance matrices in the
#'   parameter order of \code{\link{as_aidif}}), suitable as the
#'   \code{cross_cov} argument of \code{\link{scoring_bias_test}} and
#'   \code{\link{fit_aidif}}. Attributes: \code{type}, \code{n_boot},
#'   \code{n_ok} (replicates that converged with a usable structure),
#'   \code{correlation} (the bootstrap correlation matrices), and
#'   \code{replicates} (the bootstrap parameter draws).
#'
#' @examples
#' # The bootstrap refits both calibrations n_boot times, so it is run
#' # only in interactive sessions here. Use n_boot >= 200 in practice.
#' if (interactive() && requireNamespace("mirt", quietly = TRUE)) {
#'   sim <- simulate_aidif_responses(n_per_group = 300, n_items = 6,
#'                                   seed = 2)
#'   cc  <- paired_cross_cov(sim$human, sim$ai, sim$group,
#'                           groups = c("reference", "focal"),
#'                           n_boot = 50, seed = 1)
#'   cc
#'   round(diag(attr(cc, "correlation")$group.1), 2)
#' }
#'
#' @seealso \code{\link{fit_aidif_responses}}, \code{\link{scoring_bias_test}}
#' @export
# -----------------------------------------------------------------------
paired_cross_cov <- function(human_resp,
                             ai_resp,
                             group,
                             groups   = NULL,
                             itemtype = NULL,
                             n_boot   = 200L,
                             type     = c("correlation", "covariance"),
                             fits     = NULL,
                             cores    = 1L,
                             seed     = NULL,
                             verbose  = FALSE) {
  
  type <- match.arg(type)
  .need_mirt()
  inp <- .check_responses(human_resp, ai_resp, group, groups)
  .check_count(n_boot, "n_boot", min = 10L)
  .check_count(cores, "cores", min = 1L)
  if (is.null(itemtype)) itemtype <- .default_itemtype(inp$human, inp$ai)
  
  if (is.null(fits)) {
    fits <- list(
      human = .calibrate(inp$human, inp$group, itemtype, SE = TRUE),
      ai    = .calibrate(inp$ai,    inp$group, itemtype, SE = TRUE))
  }
  mle_h <- as_aidif(fits$human, groups = inp$groups)
  mle_a <- as_aidif(fits$ai,    groups = inp$groups)
  check_compatible_mles(mle_h, mle_a)
  par_order <- names(mle_h$est$group.1)
  items     <- rownames(mle_h$est$group.1)
  
  boot <- .bootstrap_params(inp, itemtype, fits, par_order, items,
                            n_boot = n_boot, cores = cores, seed = seed,
                            verbose = verbose)
  
  out  <- list()
  cors <- list()
  for (g in c("group.1", "group.2")) {
    Bh <- boot$human[[g]]
    Ba <- boot$ai[[g]]
    R  <- suppressWarnings(stats::cor(Bh, Ba))
    R[!is.finite(R)] <- 0
    if (type == "correlation") {
      se_h <- sqrt(pmax(diag(mle_h$var.cov[[g]]), 0))
      se_a <- sqrt(pmax(diag(mle_a$var.cov[[g]]), 0))
      C <- (se_h * R) * rep(se_a, each = length(se_h))
    } else {
      C <- stats::cov(Bh, Ba)
    }
    lab <- rownames(mle_h$var.cov[[g]])
    dimnames(C) <- dimnames(R) <- list(lab, lab)
    out[[g]]  <- C
    cors[[g]] <- R
  }
  
  structure(out,
            class       = "aidif_cross_cov",
            type        = type,
            n_boot      = as.integer(n_boot),
            n_ok        = boot$n_ok,
            correlation = cors,
            replicates  = boot)
}


#' @export
print.aidif_cross_cov <- function(x, digits = 3, ...) {
  cat("Cross-condition covariance (paired design)\n")
  cat(sprintf("  Type: %s   Bootstrap replicates used: %d of %d\n",
              attr(x, "type"), attr(x, "n_ok"), attr(x, "n_boot")))
  r <- attr(x, "correlation")
  for (g in c("group.1", "group.2")) {
    dg <- diag(r[[g]])
    cat(sprintf("  %s: human-AI correlation of matching parameters, median %.*f (range %.*f to %.*f)\n",
                g, digits, stats::median(dg), digits, min(dg), digits, max(dg)))
  }
  invisible(x)
}


# -----------------------------------------------------------------------
#' Fit the AI-DIF model from item scores
#'
#' One-call workflow from raw item scores. Calibrates a two-group
#' unidimensional IRT model in \pkg{mirt} separately for the human and AI
#' scoring conditions (item parameters free in both groups, each group's
#' trait standardised), converts both fits with \code{\link{as_aidif}},
#' estimates the cross-condition covariance by bootstrap when the design is
#' paired, and passes everything to \code{\link{fit_aidif}}.
#'
#' @section Metric:
#' Unlike \code{\link{fit_aidif}}, this function defaults to
#' \code{metric = "linked"}. Both conditions are calibrated with each
#' group's trait standardised, so an AI engine that compresses or stretches
#' item slopes shifts every item's raw DASB when the groups differ in mean
#' trait. In simulations with AI slopes at 0.8 times the human slopes and an
#' impact of 0.5 SD, raw (\code{"common"}) DASB rejected a true null about
#' 16\% of the time at \eqn{\alpha = .05}, while the linked metric held
#' the nominal rate. The linked metric removes this shift when it is roughly
#' common across items, that is, when slopes vary modestly. Use
#' \code{metric = "common"} only when the four calibrations are known to be
#' on one metric.
#'
#' @section Bootstrap standard errors:
#' With \code{se = "bootstrap"} (paired design only), the DASB standard
#' errors are the standard deviations of the bootstrap DASB replicates,
#' computed on the same resamples used for \code{cross_cov}. For
#' \code{metric = "linked"} the item-common offset is re-estimated in each
#' replicate, so the standard error reflects the randomness of the
#' bi-square weights, which the analytic linked-metric variance ignores.
#'
#' @param human_resp,ai_resp Data frames or matrices of item scores (see
#'   \code{\link{paired_cross_cov}}). For \code{design = "independent"},
#'   rows of \code{human_resp} and \code{ai_resp} refer to different
#'   examinees and may differ in number; supply \code{ai_group}.
#' @param group Group membership for \code{human_resp} (and for
#'   \code{ai_resp} when paired).
#' @param groups Reference and focal labels, in that order.
#' @param design \code{"paired"} (default) or \code{"independent"}.
#' @param ai_group Group membership for \code{ai_resp} when
#'   \code{design = "independent"}. Defaults to \code{group}.
#' @param itemtype Passed to \code{\link[mirt]{multipleGroup}}; see
#'   \code{\link{paired_cross_cov}}.
#' @param n_boot Bootstrap replicates for the paired design. Default
#'   \code{200}.
#' @param metric \code{"linked"} (default) or \code{"common"}. See Metric
#'   and \code{\link{scoring_bias_test}}.
#' @param se \code{"model"} (default) or \code{"bootstrap"}. See Bootstrap
#'   standard errors.
#' @param cores,seed,verbose Passed to \code{\link{paired_cross_cov}}.
#' @param ... Further arguments passed to \code{\link{fit_aidif}}
#'   (\code{alpha}, \code{scale_by}, \code{adjust},
#'   \code{tol}, \code{maxit}).
#'
#' @return An object of class \code{"aidif"} as from
#'   \code{\link{fit_aidif}}, with additional components \code{calibration}
#'   (the two \pkg{mirt} fits), \code{cross_cov} (paired designs), and
#'   \code{se_type}.
#'
#' @examples
#' \donttest{
#' if (requireNamespace("mirt", quietly = TRUE)) {
#'   sim <- simulate_aidif_responses(n_per_group = 300, n_items = 6,
#'                                   dasb_items = 3, dasb_mag = 0.6,
#'                                   seed = 3)
#'
#'   # Independent-design analysis: two calibrations, no bootstrap.
#'   fit_ind <- fit_aidif_responses(sim$human, sim$ai, sim$group,
#'                                  groups = c("reference", "focal"),
#'                                  design = "independent")
#'   fit_ind$scoring_bias
#'
#'   # Paired analysis (the right one for these data): adds the bootstrap
#'   # cross-condition covariance. Run interactively; use n_boot >= 200.
#'   if (interactive()) {
#'     fit <- fit_aidif_responses(sim$human, sim$ai, sim$group,
#'                                groups = c("reference", "focal"),
#'                                n_boot = 50, seed = 1)
#'     fit$scoring_bias
#'   }
#' }
#' }
#'
#' @seealso \code{\link{simulate_aidif_responses}},
#'   \code{\link{paired_cross_cov}}, \code{\link{fit_aidif}}
#' @export
# -----------------------------------------------------------------------
fit_aidif_responses <- function(human_resp,
                                ai_resp,
                                group,
                                groups   = NULL,
                                design   = c("paired", "independent"),
                                ai_group = NULL,
                                itemtype = NULL,
                                n_boot   = 200L,
                                metric   = c("linked", "common"),
                                se       = c("model", "bootstrap"),
                                cores    = 1L,
                                seed     = NULL,
                                verbose  = FALSE,
                                ...) {
  
  design <- match.arg(design)
  se     <- match.arg(se)
  metric <- match.arg(metric)
  .need_mirt()
  dots <- list(...)
  bad  <- intersect(names(dots), c("human_mle", "ai_mle", "design",
                                   "cross_cov"))
  if (length(bad)) {
    stop("Do not pass ", paste(sQuote(bad), collapse = ", "),
         " to fit_aidif_responses(); they are built from the responses.",
         call. = FALSE)
  }
  if (se == "bootstrap" && design == "independent") {
    stop("`se = \"bootstrap\"` is available for the paired design only.",
         call. = FALSE)
  }
  
  if (design == "paired") {
    if (!is.null(ai_group)) {
      warning("`ai_group` is ignored for the paired design; `group` is ",
              "used for both conditions.", call. = FALSE)
    }
    inp <- .check_responses(human_resp, ai_resp, group, groups)
    if (is.null(itemtype)) itemtype <- .default_itemtype(inp$human, inp$ai)
    fits <- list(
      human = .calibrate(inp$human, inp$group, itemtype, SE = TRUE),
      ai    = .calibrate(inp$ai,    inp$group, itemtype, SE = TRUE))
    cc <- paired_cross_cov(inp$human, inp$ai, inp$group,
                           groups = inp$groups, itemtype = itemtype,
                           n_boot = n_boot, fits = fits, cores = cores,
                           seed = seed, verbose = verbose)
    mle_h <- as_aidif(fits$human, groups = inp$groups)
    mle_a <- as_aidif(fits$ai,    groups = inp$groups)
    fit <- do.call(fit_aidif,
                   c(list(human_mle = mle_h, ai_mle = mle_a,
                          design = "paired",
                          cross_cov = unclass_cc(cc),
                          metric = metric), dots))
    fit$cross_cov <- cc
    
    if (se == "bootstrap") {
      fit$scoring_bias <- .bootstrap_dasb_se(fit$scoring_bias, cc, mle_h,
                                             mle_a)
    }
  } else {
    if (is.null(ai_group)) ai_group <- group
    inp_h <- .check_one_response(human_resp, group, groups, "human_resp")
    inp_a <- .check_one_response(ai_resp, ai_group, inp_h$groups, "ai_resp")
    if (!identical(colnames(inp_h$resp), colnames(inp_a$resp))) {
      stop("`human_resp` and `ai_resp` must have the same columns in the ",
           "same order.", call. = FALSE)
    }
    if (is.null(itemtype)) itemtype <- .default_itemtype(inp_h$resp,
                                                         inp_a$resp)
    fits <- list(
      human = .calibrate(inp_h$resp, inp_h$group, itemtype, SE = TRUE),
      ai    = .calibrate(inp_a$resp, inp_a$group, itemtype, SE = TRUE))
    mle_h <- as_aidif(fits$human, groups = inp_h$groups)
    mle_a <- as_aidif(fits$ai,    groups = inp_h$groups)
    fit <- do.call(fit_aidif,
                   c(list(human_mle = mle_h, ai_mle = mle_a,
                          design = "independent",
                          metric = metric), dots))
  }
  
  fit$calibration <- fits
  fit$se_type     <- se
  fit
}


# =======================================================================
# Internal helpers
# =======================================================================

unclass_cc <- function(cc) {
  list(group.1 = cc$group.1, group.2 = cc$group.2)
}

.need_mirt <- function() {
  if (!requireNamespace("mirt", quietly = TRUE)) {
    stop("Package 'mirt' is required for response-level functions. ",
         "Install it with install.packages(\"mirt\").", call. = FALSE)
  }
}

.check_count <- function(x, nm, min = 1L) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x != round(x) ||
      x < min) {
    stop(sprintf("`%s` must be a single whole number >= %d.", nm, min),
         call. = FALSE)
  }
}

.check_scalar <- function(x, nm) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x)) {
    stop(sprintf("`%s` must be a single finite number.", nm), call. = FALSE)
  }
}

.check_items <- function(x, n_items, nm) {
  if (!length(x)) return(invisible())
  if (!is.numeric(x) || any(!is.finite(x)) || any(x != round(x)) ||
      any(x < 1) || any(x > n_items) || anyDuplicated(x)) {
    stop(sprintf("`%s` must be distinct item indices between 1 and %d.",
                 nm, n_items), call. = FALSE)
  }
}

.resolve_groups <- function(group, groups) {
  lev <- if (is.factor(group)) levels(droplevels(group)) else
    sort(unique(as.character(group)))
  if (length(lev) != 2L) {
    stop("`group` must have exactly two distinct values; found ",
         length(lev), ".", call. = FALSE)
  }
  if (is.null(groups)) {
    groups <- lev
    message("Using ", sQuote(groups[1]), " as reference and ",
            sQuote(groups[2]), " as focal group. Pass `groups` to set the ",
            "direction explicitly.")
  }
  groups <- as.character(groups)
  if (length(groups) != 2L || !all(groups %in% lev) ||
      groups[1] == groups[2]) {
    stop("`groups` must name the two values of `group` (reference, focal). ",
         "Values present: ", paste(lev, collapse = ", "), ".", call. = FALSE)
  }
  groups
}

.as_score_matrix <- function(x, nm) {
  if (!is.data.frame(x) && !is.matrix(x)) {
    stop(sprintf("`%s` must be a data frame or matrix.", nm), call. = FALSE)
  }
  x <- as.data.frame(x)
  if (ncol(x) < 3L) {
    stop(sprintf("`%s` needs at least three items.", nm), call. = FALSE)
  }
  if (is.null(names(x)) || anyDuplicated(names(x)) || any(names(x) == "")) {
    stop(sprintf("`%s` must have unique, non-empty column (item) names.", nm),
         call. = FALSE)
  }
  ok <- vapply(x, function(v) is.numeric(v) &&
                 all(is.na(v) | v == round(v)), logical(1))
  if (!all(ok)) {
    stop(sprintf("All columns of `%s` must hold integer item scores. ",
                 nm), "Problem column(s): ",
         paste(names(x)[!ok], collapse = ", "), ".", call. = FALSE)
  }
  x
}

.check_one_response <- function(resp, group, groups, nm) {
  resp <- .as_score_matrix(resp, nm)
  if (length(group) != nrow(resp)) {
    stop(sprintf("`group` has length %d but `%s` has %d rows.",
                 length(group), nm, nrow(resp)), call. = FALSE)
  }
  if (anyNA(group)) stop("`group` contains missing values.", call. = FALSE)
  groups <- .resolve_groups(group, groups)
  keep <- as.character(group) %in% groups
  list(resp = resp[keep, , drop = FALSE],
       group = as.character(group)[keep], groups = groups)
}

.check_responses <- function(human_resp, ai_resp, group, groups) {
  h <- .as_score_matrix(human_resp, "human_resp")
  a <- .as_score_matrix(ai_resp, "ai_resp")
  if (!identical(dim(h), dim(a))) {
    stop("For a paired design `human_resp` and `ai_resp` must have the same ",
         "dimensions: each row holds two scores of the same response.",
         call. = FALSE)
  }
  if (!identical(names(h), names(a))) {
    stop("`human_resp` and `ai_resp` must have the same item names in the ",
         "same order.", call. = FALSE)
  }
  if (length(group) != nrow(h)) {
    stop(sprintf("`group` has length %d but the score data have %d rows.",
                 length(group), nrow(h)), call. = FALSE)
  }
  if (anyNA(group)) stop("`group` contains missing values.", call. = FALSE)
  groups <- .resolve_groups(group, groups)
  keep <- as.character(group) %in% groups
  g <- as.character(group)[keep]
  h <- h[keep, , drop = FALSE]
  a <- a[keep, , drop = FALSE]
  
  # Each item must have the same set of observed categories in every
  # group x condition cell; otherwise the four calibrations have different
  # parameter structures and no contrast is defined.
  for (j in names(h)) {
    cats <- lapply(list(h[g == groups[1], j], h[g == groups[2], j],
                        a[g == groups[1], j], a[g == groups[2], j]),
                   function(v) sort(unique(v[!is.na(v)])))
    if (length(unique(vapply(cats, paste, character(1), collapse = ","))) > 1L) {
      stop("Item ", sQuote(j), " does not use the same score categories in ",
           "every group and scoring condition (",
           paste(vapply(cats, paste, character(1), collapse = "/"),
                 collapse = "; "),
           "). Collapse sparse categories before fitting.", call. = FALSE)
    }
  }
  ncat <- vapply(h, function(v) length(unique(v[!is.na(v)])), integer(1))
  if (length(unique(ncat)) > 1L) {
    stop("All items must have the same number of score categories ",
         "(found ", paste(sort(unique(ncat)), collapse = ", "), "). ",
         "aiDIF's contrasts are defined per threshold position.",
         call. = FALSE)
  }
  list(human = h, ai = a, group = g, groups = groups)
}

.default_itemtype <- function(...) {
  mats <- list(...)
  ncat <- max(vapply(mats, function(m)
    max(vapply(m, function(v) length(unique(v[!is.na(v)])), integer(1))),
    integer(1)))
  if (ncat <= 2L) "2PL" else "graded"
}

.calibrate <- function(resp, group, itemtype, SE = TRUE, pars = NULL) {
  args <- list(data = resp, model = 1, group = group, itemtype = itemtype,
               SE = SE, verbose = FALSE)
  if (!is.null(pars)) args$pars <- pars
  fit <- tryCatch(do.call(mirt::multipleGroup, args),
                  error = function(e) {
                    stop("mirt calibration failed: ", conditionMessage(e),
                         call. = FALSE)
                  })
  if (SE) {
    vc <- tryCatch(mirt::extract.mirt(fit, "vcov"), error = function(e) NULL)
    if (is.null(vc) || anyNA(vc)) {
      warning("The mirt information matrix could not be inverted for this ",
              "calibration; standard errors are unavailable or unreliable. ",
              "Check for sparse score categories.", call. = FALSE)
    }
  }
  fit
}

# Parameter vectors (item-major, a1 then d1..dK) per group, from a fit
# without standard errors.
.param_vectors <- function(fit, groups, par_order, items) {
  pv <- mirt::mod2values(fit)
  pv$name <- as.character(pv$name)
  pv$name[pv$name == "d"] <- "d1"
  out <- list()
  for (g in seq_along(groups)) {
    pg  <- pv[pv$group == groups[g], , drop = FALSE]
    key <- paste(pg$item, pg$name, sep = "\r")
    want <- paste(rep(items, each = length(par_order)),
                  rep(par_order, times = length(items)), sep = "\r")
    hit <- match(want, key)
    if (anyNA(hit)) return(NULL)
    out[[paste0("group.", g)]] <- pg$value[hit]
  }
  out
}

.one_boot <- function(b, idx_list, inp, itemtype, start_h, start_a,
                      par_order, items) {
  idx <- idx_list[[b]]
  h <- inp$human[idx, , drop = FALSE]
  a <- inp$ai[idx, , drop = FALSE]
  g <- inp$group[idx]
  # A resample can lose a sparse category, which changes the parameter
  # structure; such replicates are discarded rather than misaligned.
  fit_or_null <- function(resp, start) {
    f <- tryCatch(
      suppressWarnings(mirt::multipleGroup(resp, 1, group = g,
                                           itemtype = itemtype,
                                           SE = FALSE, verbose = FALSE,
                                           pars = start)),
      error = function(e) NULL)
    if (is.null(f)) {
      f <- tryCatch(
        suppressWarnings(mirt::multipleGroup(resp, 1, group = g,
                                             itemtype = itemtype,
                                             SE = FALSE, verbose = FALSE)),
        error = function(e) NULL)
    }
    if (is.null(f) || !isTRUE(mirt::extract.mirt(f, "converged"))) return(NULL)
    f
  }
  fh <- fit_or_null(h, start_h)
  fa <- fit_or_null(a, start_a)
  if (is.null(fh) || is.null(fa)) return(NULL)
  vh <- .param_vectors(fh, inp$groups, par_order, items)
  va <- .param_vectors(fa, inp$groups, par_order, items)
  if (is.null(vh) || is.null(va)) return(NULL)
  list(human = vh, ai = va)
}

.bootstrap_params <- function(inp, itemtype, fits, par_order, items,
                              n_boot, cores, seed, verbose) {
  if (!is.null(seed)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
      on.exit(assign(".Random.seed", old_seed, envir = globalenv()),
              add = TRUE)
    } else {
      on.exit(rm(".Random.seed", envir = globalenv()), add = TRUE)
    }
    set.seed(seed)
  }
  rows <- lapply(inp$groups, function(gg) which(inp$group == gg))
  idx_list <- lapply(seq_len(n_boot), function(b)
    unlist(lapply(rows, function(r) r[sample.int(length(r), replace = TRUE)])))
  
  start_h <- mirt::mod2values(fits$human)
  start_a <- mirt::mod2values(fits$ai)
  
  if (cores > 1L) {
    cl <- parallel::makePSOCKcluster(cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, requireNamespace("mirt", quietly = TRUE))
    res <- parallel::parLapply(cl, seq_len(n_boot), .one_boot,
                               idx_list = idx_list, inp = inp,
                               itemtype = itemtype, start_h = start_h,
                               start_a = start_a, par_order = par_order,
                               items = items)
  } else {
    res <- vector("list", n_boot)
    for (b in seq_len(n_boot)) {
      res[[b]] <- .one_boot(b, idx_list, inp, itemtype, start_h, start_a,
                            par_order, items)
      if (verbose && b %% 10L == 0L) {
        message(sprintf("  bootstrap %d / %d", b, n_boot))
      }
    }
  }
  
  ok <- !vapply(res, is.null, logical(1))
  n_ok <- sum(ok)
  if (n_ok < max(10L, ceiling(0.5 * n_boot))) {
    stop("Only ", n_ok, " of ", n_boot, " bootstrap replicates produced ",
         "usable calibrations. This usually means sparse score categories ",
         "or very small groups.", call. = FALSE)
  }
  if (n_ok < n_boot) {
    warning(n_boot - n_ok, " of ", n_boot, " bootstrap replicates were ",
            "discarded (non-convergence or a lost score category).",
            call. = FALSE)
  }
  res <- res[ok]
  pick <- function(cond, g) do.call(rbind, lapply(res, function(r) r[[cond]][[g]]))
  lab <- as.vector(t(outer(items, par_order, paste, sep = ".")))
  mk <- function(cond) {
    l <- list(group.1 = pick(cond, "group.1"), group.2 = pick(cond, "group.2"))
    lapply(l, function(m) { colnames(m) <- lab; m })
  }
  list(human = mk("human"), ai = mk("ai"), n_ok = n_ok,
       par_order = par_order, items = items)
}

# Replace DASB standard errors with bootstrap SDs, using the replicates
# stored on the cross-covariance object.
.bootstrap_dasb_se <- function(dasb, cc, mle_h, mle_a) {
  boot <- attr(cc, "replicates")
  par_order <- boot$par_order
  items <- boot$items
  n_thr <- length(par_order) - 1L
  d_cols <- as.vector(t(outer(items, par_order[-1], paste, sep = ".")))
  
  raw <- (boot$ai$group.2[, d_cols, drop = FALSE] -
            boot$human$group.2[, d_cols, drop = FALSE]) -
    (boot$ai$group.1[, d_cols, drop = FALSE] -
       boot$human$group.1[, d_cols, drop = FALSE])
  
  metric <- attr(dasb, "metric")
  if (identical(metric, "linked")) {
    tune <- stats::qnorm(1 - attr(dasb, "alpha") / 2)
    # Analytic per-item SE of raw DASB is used for standardisation inside
    # each replicate, as in the full-sample estimator.
    se_raw <- sqrt(.raw_dasb_var(mle_h, mle_a, cc))
    raw <- t(apply(raw, 1, function(x) {
      x - robust_dasb_offset(x, se_raw, tune = tune)$offset
    }))
  }
  se_b <- apply(raw, 2, stats::sd)
  
  alpha  <- attr(dasb, "alpha")
  z_crit <- stats::qnorm(1 - alpha / 2)
  dasb$se    <- unname(se_b)
  dasb$lower <- dasb$DASB - z_crit * dasb$se
  dasb$upper <- dasb$DASB + z_crit * dasb$se
  dasb$z     <- dasb$DASB / dasb$se
  dasb$p_val <- 2 * stats::pnorm(-abs(dasb$z))
  adj <- attr(dasb, "adjust")
  if (!identical(adj, "none")) dasb$p_adj <- stats::p.adjust(dasb$p_val, adj)
  attr(dasb, "se_type") <- "bootstrap"
  attr(dasb, "n_boot")  <- nrow(raw)
  dasb
}

.raw_dasb_var <- function(mle_h, mle_a, cc) {
  pos <- function(m) {
    n_thr <- ncol(m$est$group.1) - 1L
    n_items <- nrow(m$est$group.1)
    unlist(lapply(seq_len(n_items), function(i)
      (i - 1L) * (n_thr + 1L) + 1L + seq_len(n_thr)))
  }
  p <- pos(mle_h)
  dg <- function(M) diag(as.matrix(M))[p]
  (dg(mle_h$var.cov$group.1) + dg(mle_a$var.cov$group.1) -
      2 * dg(cc$group.1)) +
    (dg(mle_h$var.cov$group.2) + dg(mle_a$var.cov$group.2) -
       2 * dg(cc$group.2))
}