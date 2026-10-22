# =======================================================================
# aiDIF 0.3.0 -- aidif_core.R
# =======================================================================

# -----------------------------------------------------------------------
#' Fit the AI-DIF model
#'
#' The primary estimation function of \pkg{aiDIF}. Runs the robust DIF
#' procedure under both human and AI scoring using the built-in IRLS engine
#' (\code{\link{estimate_robust_scale}}), then tests for Differential AI
#' Scoring Bias (DASB).
#'
#' @param human_mle A validated mle list for the human scoring condition, or
#'   an \code{aidif_data} object from \code{\link{read_ai_scored}} (in which
#'   case \code{ai_mle} is taken from it and must not be supplied).
#' @param ai_mle A validated mle list for the AI scoring condition, or
#'   \code{NULL} to fit the human condition only.
#' @param alpha Significance level. Default \code{0.05}.
#' @param scale_by Denominator for standardising intercept differences:
#'   \code{"pooled"} (default), \code{"ref"}, or \code{"focal"}.
#' @param design Passed to \code{\link{scoring_bias_test}}: either
#'   \code{"independent"} (default) or \code{"paired"}.
#' @param cross_cov Cross-condition covariance list, required when
#'   \code{design = "paired"}. See \code{\link{scoring_bias_test}}.
#' @param metric Passed to \code{\link{scoring_bias_test}}: \code{"common"}
#'   (default) or \code{"linked"}.
#' @param adjust Multiplicity adjustment across items for the DASB tests.
#'   Any \code{\link[stats]{p.adjust}} method, or \code{"none"} (default).
#' @param tol IRLS convergence tolerance. Default \code{1e-7}.
#' @param maxit Maximum IRLS iterations. Default \code{100}.
#'
#' @return An object of class \code{"aidif"}, a list with components
#'   \code{human_fit} and \code{ai_fit} (objects of class \code{rdif}),
#'   \code{dif_human} and \code{dif_ai} (Wald DIF tables),
#'   \code{scoring_bias} (a \code{dasb} table), \code{ai_effect}
#'   (classification table), \code{data}, and the settings used.
#'
#' @examples
#' dat <- simulate_aidif_data(n_items = 6, seed = 1)
#' mod <- fit_aidif(dat$human, dat$ai)
#' print(mod)
#'
#' # Robustly centred DASB with Benjamini-Hochberg adjustment
#' mod2 <- fit_aidif(dat$human, dat$ai, metric = "linked", adjust = "BH")
#'
#' @seealso \code{\link{fit_aidif_responses}} to start from raw item
#'   scores; \code{\link{estimate_robust_scale}},
#'   \code{\link{scoring_bias_test}}, \code{\link{as_aidif}}
#' @export
# -----------------------------------------------------------------------
fit_aidif <- function(human_mle,
                      ai_mle    = NULL,
                      alpha     = 0.05,
                      scale_by  = c("pooled", "ref", "focal"),
                      design    = c("independent", "paired"),
                      cross_cov = NULL,
                      metric    = c("common", "linked"),
                      adjust    = "none",
                      tol       = 1e-7,
                      maxit     = 100L) {

  scale_by <- match.arg(scale_by)
  design   <- match.arg(design)
  metric   <- match.arg(metric)
  check_aidif_alpha(alpha)
  check_aidif_adjust(adjust)

  # read_ai_scored() returns an aidif_data object; in 0.1.0 the class was
  # decorative and users had to unpack it by hand. Accept it directly.
  if (inherits(human_mle, "aidif_data")) {
    if (!is.null(ai_mle)) {
      stop("When `human_mle` is an `aidif_data` object it already contains ",
           "both scoring conditions; leave `ai_mle` as NULL.", call. = FALSE)
    }
    ai_mle    <- human_mle$ai
    human_mle <- human_mle$human
  }

  check_aidif_mle(human_mle, label = "human_mle")
  if (!is.null(ai_mle)) {
    check_aidif_mle(ai_mle, label = "ai_mle")
    check_compatible_mles(human_mle, ai_mle)
  }

  human_fit <- estimate_robust_scale(human_mle, alpha, scale_by, tol, maxit)
  dif_human <- human_fit$dif_test

  ai_fit <- NULL; dif_ai <- NULL
  scoring_bias <- NULL; ai_effect <- NULL

  if (!is.null(ai_mle)) {
    ai_fit <- estimate_robust_scale(ai_mle, alpha, scale_by, tol, maxit)
    dif_ai <- ai_fit$dif_test
    scoring_bias <- scoring_bias_test(
      human_mle = human_mle,
      ai_mle    = ai_mle,
      design    = design,
      cross_cov = cross_cov,
      metric    = metric,
      adjust    = adjust,
      alpha     = alpha
    )
    ai_effect <- ai_effect_summary(dif_human, dif_ai, alpha)
  }

  structure(
    list(human_fit    = human_fit,
         ai_fit       = ai_fit,
         dif_human    = dif_human,
         dif_ai       = dif_ai,
         scoring_bias = scoring_bias,
         ai_effect    = ai_effect,
         data         = list(human = human_mle, ai = ai_mle),
         alpha        = alpha,
         scale_by     = scale_by,
         design       = design,
         metric       = metric,
         adjust       = adjust,
         n_items      = nrow(dif_human)),
    class = "aidif"
  )
}
