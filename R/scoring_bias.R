# =======================================================================
# aiDIF 0.2.0 -- scoring_bias.R
#
# Changes relative to 0.1.0:
#   * `fun` argument removed (it was validated and then ignored).
#   * `design` argument: "independent" (default, = 0.1.0 behaviour) or
#     "paired", which accepts cross-condition covariance information.
#   * `metric` argument: "common" (raw DASB) or "linked" (robust
#     centering of the DASB vector, removing the group-by-condition
#     metric offset that raw DASB cannot identify).
#   * Multiplicity adjustment via `adjust`.
#   * Confidence intervals returned alongside estimates.
#   * NOTHING is rounded in the returned object. Rounding happens in
#     print methods only.
#   * p-values computed as 2 * pnorm(-|z|) rather than 2 * (1 - pnorm(|z|)),
#     which underflowed to exactly 0 for |z| > ~8.3.
# =======================================================================


# -----------------------------------------------------------------------
#' Differential AI Scoring Bias (DASB) test
#'
#' For each item, computes the change in item intercept from human to AI
#' scoring within each group, then tests whether that scoring shift differs
#' across groups. A nonzero DASB indicates that the move from human to AI
#' scoring changed the group contrast for that item, over and above any
#' uniform recalibration that affects both groups equally.
#'
#' @section Estimand:
#' Let \eqn{d_{igs}} denote the intercept for item \eqn{i}, group
#' \eqn{g \in \{R, F\}}, under scoring condition \eqn{s \in \{H, A\}}.
#' The within-group scoring shift is
#' \deqn{\delta_{ig} = d_{igA} - d_{igH}}
#' and
#' \deqn{DASB_i = \delta_{iF} - \delta_{iR} = DIF_i^A - DIF_i^H.}
#'
#' @section Identification:
#' If the four calibrations each carry their own arbitrary metric origin
#' \eqn{c_{gs}}, those constants contribute
#' \eqn{(c_{FA} - c_{FH} - c_{RA} + c_{RH})} to \emph{every} item's DASB.
#' Raw DASB is therefore identified only up to an item-common additive
#' offset, which is perfectly confounded with a uniform DASB affecting all
#' items equally. Two options:
#' \describe{
#'   \item{\code{metric = "common"}}{Assumes the four calibrations are
#'     already on a commensurate metric, so the offset is zero. This is the
#'     0.1.0 behaviour and is appropriate only when linking was established
#'     upstream.}
#'   \item{\code{metric = "linked"}}{Estimates the offset from the data with
#'     the same bi-square M-estimator the package uses for within-condition
#'     robust scaling, and reports DASB relative to it. This assumes the
#'     majority of items have no scoring-condition-by-group effect --- the
#'     same majority assumption that underlies robust DIF scaling.}
#' }
#'
#' @section Inference:
#' With \code{design = "independent"} the variance is the sum of the four
#' marginal variances. This is the 0.1.0 formula. It is appropriate when the
#' human and AI calibrations come from disjoint respondent samples.
#'
#' With \code{design = "paired"} --- the same responses scored twice --- the
#' cross-condition covariance within each group is subtracted:
#' \deqn{\mathrm{Var}(DASB_i) = \sum_{g,s} \mathrm{Var}(d_{igs})
#'   - 2\mathrm{Cov}(d_{iFH}, d_{iFA}) - 2\mathrm{Cov}(d_{iRH}, d_{iRA}).}
#' Cross-\emph{group} covariances are taken to be zero, since the reference
#' and focal groups comprise disjoint respondents.
#'
#' Because that cross-condition covariance is typically positive, the
#' independence variance is an \emph{upper bound} in paired designs: using
#' \code{design = "independent"} on paired data yields conservative
#' (too large) p-values, not anti-conservative ones.
#'
#' @param human_mle An mle list for the human scoring condition.
#' @param ai_mle An mle list for the AI scoring condition, with the same
#'   item and group structure.
#' @param design Either \code{"independent"} (default) or \code{"paired"}.
#'   \code{"paired"} requires \code{cross_cov}.
#' @param cross_cov Optional list with elements \code{group.1} and
#'   \code{group.2}, each a matrix of cross-condition covariances
#'   \eqn{\mathrm{Cov}(\hat\theta^H, \hat\theta^A)} for that group, with the
#'   same dimension and parameter ordering as the entries of
#'   \code{human_mle$var.cov}. Only the diagonal is used. Estimate it from
#'   raw item scores with \code{\link{paired_cross_cov}}, or let
#'   \code{\link{fit_aidif_responses}} do so. Ignored when
#'   \code{design = "independent"}.
#' @param metric Either \code{"common"} (default) or \code{"linked"}.
#'   See Identification.
#' @param adjust Multiplicity adjustment applied across items within this
#'   DASB analysis. Any method accepted by \code{\link[stats]{p.adjust}},
#'   or \code{"none"} (default). The adjustment family is the set of items
#'   in this call; it does not span the human-DIF and AI-DIF tests.
#' @param alpha Confidence level complement for the returned intervals.
#'   Default \code{0.05}.
#' @param tune Bi-square tuning constant used when \code{metric = "linked"}.
#'   Defaults to \code{qnorm(1 - alpha/2)}, matching the convention used by
#'   \code{\link{estimate_robust_scale}} for within-condition scaling, so that
#'   both robust steps downweight on the same scale. Do not change this
#'   without changing the engine to match.
#'
#' @return A data frame of class \code{"dasb"}, one row per item (per
#'   threshold for polytomous items), with columns \code{shift_g1},
#'   \code{shift_g2}, \code{DASB}, \code{se}, \code{lower}, \code{upper},
#'   \code{z}, \code{p_val}, and --- when \code{adjust != "none"} ---
#'   \code{p_adj}. Values are unrounded. Attributes record \code{design},
#'   \code{metric}, \code{adjust}, \code{alpha}, and, when linked, the
#'   estimated \code{offset} and its bi-square \code{offset_weights}.
#'
#' @examples
#' eg <- make_aidif_eg()
#'
#' # 0.1.0-equivalent behaviour
#' scoring_bias_test(eg$human, eg$ai)
#'
#' # Robustly centred, with Benjamini-Hochberg adjustment
#' scoring_bias_test(eg$human, eg$ai, metric = "linked", adjust = "BH")
#'
#' @seealso \code{\link{fit_aidif}}, \code{\link{ai_effect_summary}}
#' @export
# -----------------------------------------------------------------------
scoring_bias_test <- function(human_mle,
                              ai_mle,
                              design    = c("independent", "paired"),
                              cross_cov = NULL,
                              metric    = c("common", "linked"),
                              adjust    = "none",
                              alpha     = 0.05,
                              tune      = NULL) {

  design <- match.arg(design)
  metric <- match.arg(metric)

  check_aidif_mle(human_mle, label = "human_mle")
  check_aidif_mle(ai_mle,    label = "ai_mle")
  check_compatible_mles(human_mle, ai_mle)
  check_aidif_alpha(alpha)
  check_aidif_adjust(adjust)

  # Match the engine's tuning convention: k = z_{1-alpha/2}, not 4.685.
  if (is.null(tune)) tune <- stats::qnorm(1 - alpha / 2)

  if (design == "paired" && is.null(cross_cov)) {
    stop("`design = \"paired\"` requires `cross_cov`. Supply the ",
         "cross-condition covariance for each group, or use ",
         "`design = \"independent\"`, which is conservative for paired data.",
         call. = FALSE)
  }
  if (design == "independent" && !is.null(cross_cov)) {
    warning("`cross_cov` is ignored when `design = \"independent\"`.",
            call. = FALSE)
  }
  if (design == "paired") {
    check_cross_cov(cross_cov, human_mle)
  }

  hg1 <- human_mle$est$group.1
  hg2 <- human_mle$est$group.2
  ag1 <- ai_mle$est$group.1
  ag2 <- ai_mle$est$group.2

  n_items      <- nrow(hg1)
  n_thresholds <- ncol(hg1) - 1L

  var_h1 <- as.numeric(Matrix::diag(human_mle$var.cov$group.1))
  var_h2 <- as.numeric(Matrix::diag(human_mle$var.cov$group.2))
  var_a1 <- as.numeric(Matrix::diag(ai_mle$var.cov$group.1))
  var_a2 <- as.numeric(Matrix::diag(ai_mle$var.cov$group.2))

  if (design == "paired") {
    cov_1 <- as.numeric(Matrix::diag(cross_cov$group.1))
    cov_2 <- as.numeric(Matrix::diag(cross_cov$group.2))
  } else {
    cov_1 <- numeric(length(var_h1))
    cov_2 <- numeric(length(var_h2))
  }

  n_rows    <- n_items * n_thresholds
  shift_g1  <- numeric(n_rows)
  shift_g2  <- numeric(n_rows)
  var_dasb  <- numeric(n_rows)
  row_names <- character(n_rows)

  k <- 1L
  for (i in seq_len(n_items)) {
    for (j in seq_len(n_thresholds)) {
      col_name  <- paste0("d", j)
      item_name <- rownames(hg1)[i]

      shift_g1[k] <- ag1[i, col_name] - hg1[i, col_name]
      shift_g2[k] <- ag2[i, col_name] - hg2[i, col_name]

      par_pos <- (i - 1L) * (n_thresholds + 1L) + 1L + j

      # Groups are disjoint respondents, so cross-group covariance is 0.
      # Within a group, human and AI estimates covary in a paired design.
      var_dasb[k] <-
        (var_h1[par_pos] + var_a1[par_pos] - 2 * cov_1[par_pos]) +
        (var_h2[par_pos] + var_a2[par_pos] - 2 * cov_2[par_pos])

      row_names[k] <- if (n_thresholds == 1L) item_name else
        paste0(item_name, "_d", j)
      k <- k + 1L
    }
  }

  if (any(var_dasb <= 0)) {
    stop("Non-positive DASB variance for ",
         sum(var_dasb <= 0), " item(s). With `design = \"paired\"` this ",
         "usually means `cross_cov` is too large to be consistent with the ",
         "supplied marginal variances. Check the covariance input.",
         call. = FALSE)
  }

  DASB_raw <- shift_g2 - shift_g1
  se       <- sqrt(var_dasb)

  offset    <- 0
  off_w     <- NULL
  se_linked <- se

  if (identical(metric, "linked")) {
    cen  <- robust_dasb_offset(DASB_raw, se, tune = tune)
    offset <- cen$offset
    off_w  <- cen$weights

    # First-order variance of the centred estimate. c_hat is a weighted
    # M-estimator of location over items; to first order
    #   Var(DASB_i - c_hat) = Var(DASB_i) (1 - 2 h_i) + Var(c_hat),
    # where h_i is item i's leverage on c_hat and
    #   Var(c_hat) = sum(h_i^2 Var(DASB_i)).
    # This is an approximation; it ignores the randomness of the weights.
    h        <- cen$leverage
    var_off  <- sum(h^2 * var_dasb)
    var_cen  <- var_dasb * (1 - 2 * h) + var_off
    var_cen[var_cen <= 0] <- var_dasb[var_cen <= 0]   # numerical guard
    se_linked <- sqrt(var_cen)
  }

  DASB <- DASB_raw - offset
  se   <- se_linked

  z <- DASB / se
  p <- 2 * stats::pnorm(-abs(z))          # numerically stable in both tails

  z_crit <- stats::qnorm(1 - alpha / 2)

  out <- data.frame(
    shift_g1 = shift_g1,
    shift_g2 = shift_g2,
    DASB     = DASB,
    se       = se,
    lower    = DASB - z_crit * se,
    upper    = DASB + z_crit * se,
    z        = z,
    p_val    = p,
    row.names = row_names,
    stringsAsFactors = FALSE
  )

  if (!identical(adjust, "none")) {
    out$p_adj <- stats::p.adjust(p, method = adjust)
  }

  attr(out, "design") <- design
  attr(out, "metric") <- metric
  attr(out, "adjust") <- adjust
  attr(out, "alpha")  <- alpha
  attr(out, "offset") <- offset
  attr(out, "offset_weights") <- off_w

  class(out) <- c("dasb", "data.frame")
  out
}


# -----------------------------------------------------------------------
# Robust estimation of the item-common DASB offset.
#
# Same device as the within-condition robust scaling: a bi-square
# M-estimator of location on the standardised DASB residuals, so that a
# minority of items with genuine scoring-condition-by-group effects do not
# drag the estimated offset toward themselves.
#
# Returns the offset, the final bi-square weights, and each item's
# leverage on the offset (weights normalised to sum to one).
# -----------------------------------------------------------------------
robust_dasb_offset <- function(x, se, tune, tol = 1e-8, maxit = 100L) {

  ok <- is.finite(x) & is.finite(se) & se > 0
  if (sum(ok) < 3L) {
    stop("At least three items with finite estimates and positive standard ",
         "errors are required to estimate the DASB metric offset. Use ",
         "`metric = \"common\"` instead.", call. = FALSE)
  }

  # Start from the weighted median, which is already highly resistant.
  c_hat <- stats::median(x[ok])

  w <- rep(0, length(x))
  for (it in seq_len(maxit)) {
    r <- (x - c_hat) / se
    u <- r / tune
    w_new <- ifelse(abs(u) < 1, (1 - u^2)^2, 0)
    w_new[!ok] <- 0

    denom <- sum(w_new / se^2, na.rm = TRUE)
    if (!is.finite(denom) || denom <= 0) {
      warning("All items were downweighted to zero while estimating the DASB ",
              "metric offset; falling back to the median. Inspect the DASB ",
              "estimates before interpreting the linked results.",
              call. = FALSE)
      w <- w_new
      c_hat <- stats::median(x[ok])
      break
    }

    c_new <- sum(w_new * x / se^2, na.rm = TRUE) / denom
    w     <- w_new
    if (is.finite(c_new) && abs(c_new - c_hat) < tol) {
      c_hat <- c_new
      break
    }
    c_hat <- c_new
  }

  h <- (w / se^2)
  hs <- sum(h, na.rm = TRUE)
  h <- if (is.finite(hs) && hs > 0) h / hs else rep(0, length(x))

  list(offset = c_hat, weights = w, leverage = h, n_iter = it)
}


# -----------------------------------------------------------------------
#' @export
print.dasb <- function(x, digits = 4, ...) {
  design <- attr(x, "design")
  metric <- attr(x, "metric")
  adjust <- attr(x, "adjust")
  offset <- attr(x, "offset")

  cat("Differential AI Scoring Bias\n")
  cat(sprintf("  Design: %s   Metric: %s   Adjustment: %s\n",
              design, metric, adjust))
  if (identical(metric, "linked")) {
    cat(sprintf("  Estimated item-common metric offset: %.*f\n",
                digits, offset))
  }
  if (identical(attr(x, "se_type"), "bootstrap")) {
    cat(sprintf("  Standard errors: bootstrap (%d replicates)\n",
                attr(x, "n_boot")))
  }
  if (identical(design, "independent")) {
    cat("  Note: independence variance. Conservative if the same responses\n")
    cat("        were scored under both conditions.\n")
  }
  cat("\n")

  # unclass() alone drops row names (the item labels), so copy explicitly.
  df <- data.frame(unclass(x), row.names = attr(x, "row.names"),
                   check.names = FALSE)
  num <- vapply(df, is.numeric, logical(1))
  df[num] <- lapply(df[num], round, digits = digits)
  print.data.frame(df, ...)
  invisible(x)
}


# -----------------------------------------------------------------------
#' Summarise the effect of AI scoring on DIF flagging
#'
#' Compares the DIF flagging patterns from the human and AI scoring
#' conditions and labels each item \code{"stable_clean"} (not flagged in
#' either), \code{"stable_dif"} (flagged in both, same direction),
#' \code{"introduced"} (flagged only under AI), \code{"masked"} (flagged
#' only under human), or \code{"new_direction"} (flagged in both, opposite
#' directions).
#'
#' @section Interpretation:
#' These labels are \strong{descriptive only}. They are derived from a pair
#' of significance flags, and a difference in significance is not itself a
#' significant difference (Gelman and Stern, 2006). An item can move from
#' "not flagged" to "flagged" through sampling variation alone. Use
#' \code{\link{scoring_bias_test}} to test whether the group contrast
#' actually changed; use these labels to describe the pattern afterwards.
#'
#' @param dif_human A DIF table from \code{\link{fit_aidif}}, or an
#'   \code{aidif} object.
#' @param dif_ai A DIF table from \code{\link{fit_aidif}}, or \code{NULL}
#'   when \code{dif_human} is a complete \code{aidif} object.
#' @param alpha Flagging threshold. Default \code{0.05}.
#'
#' @return A data.frame with columns \code{human_delta}, \code{ai_delta},
#'   \code{human_flag}, \code{ai_flag}, and \code{status}. Values are
#'   unrounded.
#'
#' @references
#' Gelman, A. and Stern, H. (2006). The difference between "significant" and
#' "not significant" is not itself statistically significant.
#' \emph{The American Statistician}, 60(4), 328--331.
#'
#' @examples
#' eg  <- make_aidif_eg()
#' mod <- fit_aidif(eg$human, eg$ai)
#' ai_effect_summary(mod)
#'
#' @seealso \code{\link{scoring_bias_test}}, \code{\link{fit_aidif}}
#' @export
# -----------------------------------------------------------------------
ai_effect_summary <- function(dif_human, dif_ai = NULL, alpha = 0.05) {

  # Single-object convenience form: ai_effect_summary(mod)
  if (inherits(dif_human, "aidif") && is.null(dif_ai)) {
    mod <- dif_human
    if (is.null(mod$dif_ai)) {
      stop("This aidif object has no AI scoring condition, so there is ",
           "nothing to compare. Refit with `ai_mle` supplied.", call. = FALSE)
    }
    dif_ai    <- mod$dif_ai
    dif_human <- mod$dif_human
  }
  if (inherits(dif_human, "aidif")) dif_human <- dif_human$dif_human
  if (inherits(dif_ai,    "aidif")) dif_ai    <- dif_ai$dif_ai
  if (inherits(dif_human, "rdif"))  dif_human <- dif_human$dif_test
  if (inherits(dif_ai,    "rdif"))  dif_ai    <- dif_ai$dif_test

  if (is.null(dif_ai)) {
    stop("`dif_ai` is required unless `dif_human` is a complete aidif object.",
         call. = FALSE)
  }
  check_aidif_alpha(alpha)

  .pcol <- function(df, label) {
    if ("p_val" %in% names(df)) return("p_val")
    if ("p.val" %in% names(df)) return("p.val")
    stop(sprintf("`%s` must have a p-value column named `p_val`.", label),
         call. = FALSE)
  }
  for (nm in c("dif_human", "dif_ai")) {
    d <- get(nm)
    if (!is.data.frame(d) || !"delta" %in% names(d)) {
      stop(sprintf("`%s` must be a data.frame from fit_aidif() with a `delta` column.",
                   nm), call. = FALSE)
    }
  }
  if (nrow(dif_human) != nrow(dif_ai)) {
    stop("`dif_human` and `dif_ai` must have the same number of rows.",
         call. = FALSE)
  }
  if (!identical(rownames(dif_human), rownames(dif_ai))) {
    stop("`dif_human` and `dif_ai` have different row names. The two scoring ",
         "conditions must refer to the same items in the same order.",
         call. = FALSE)
  }

  flag_h <- dif_human[[.pcol(dif_human, "dif_human")]] < alpha
  flag_a <- dif_ai[[.pcol(dif_ai, "dif_ai")]] < alpha
  flag_h[is.na(flag_h)] <- FALSE
  flag_a[is.na(flag_a)] <- FALSE

  same_sign <- sign(dif_human$delta) == sign(dif_ai$delta)

  status <- ifelse(!flag_h & !flag_a, "stable_clean",
            ifelse( flag_h &  flag_a &  same_sign, "stable_dif",
            ifelse( flag_h &  flag_a & !same_sign, "new_direction",
            ifelse(!flag_h &  flag_a, "introduced", "masked"))))

  data.frame(
    human_delta = dif_human$delta,
    ai_delta    = dif_ai$delta,
    human_flag  = flag_h,
    ai_flag     = flag_a,
    status      = status,
    row.names   = rownames(dif_human),
    stringsAsFactors = FALSE
  )
}


# -----------------------------------------------------------------------
#' Anchor item weights from the robust AI-DIF procedure
#'
#' Returns the bi-square weights assigned to each item under each scoring
#' condition. Items with weight near zero are effectively excluded from the
#' robust scaling estimate, indicating likely DIF contamination.
#'
#' @param object An \code{aidif} object from \code{\link{fit_aidif}}.
#'
#' @return A data.frame with column \code{human_weight} and, when AI data
#'   were supplied, \code{ai_weight}. Values are unrounded.
#'
#' @examples
#' eg  <- make_aidif_eg()
#' mod <- fit_aidif(eg$human, eg$ai)
#' anchor_weights(mod)
#'
#' @export
# -----------------------------------------------------------------------
anchor_weights <- function(object) {
  if (!inherits(object, "aidif"))
    stop("`object` must be of class 'aidif'.", call. = FALSE)

  item_names <- rownames(object$dif_human)

  if (!is.null(object$ai_fit)) {
    data.frame(human_weight = object$human_fit$weights,
               ai_weight    = object$ai_fit$weights,
               row.names    = item_names)
  } else {
    data.frame(human_weight = object$human_fit$weights,
               row.names    = item_names)
  }
}
