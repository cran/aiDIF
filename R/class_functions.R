# =======================================================================
# aiDIF 0.2.0 -- class_functions.R
#
# summary.aidif() is now a summary *method* that returns an object, with
# printing handled by print.summary.aidif(). In 0.1.0 it was built entirely
# from cat() and returned NULL, which violates the usual R convention and
# the R Journal package guidance (cat() belongs in print methods only).
#
# It also read three fields that fit_aidif() never set -- object$fun,
# human_fit$n.iter, and human_fit$multiple.solutions. Each produced a
# zero-length sprintf(), so cat() printed nothing and three lines were
# silently missing from every summary. Fixed here and in the engine.
# =======================================================================

#' @importFrom graphics abline axis barplot legend par points segments
NULL


# -----------------------------------------------------------------------
#' S3 print method for class \code{"aidif"}
#'
#' Prints a compact summary of the estimated robust scaling parameters and,
#' when available, the number of items flagged for DIF and DASB.
#'
#' @param x An object of class \code{"aidif"}.
#' @param digits Number of digits to display. Default \code{4}.
#' @param ... Further arguments (currently ignored).
#' @return \code{x}, invisibly.
#' @export
print.aidif <- function(x, digits = 4, ...) {
  if (!inherits(x, "aidif"))
    stop("Object is not of class 'aidif'.", call. = FALSE)

  cat("AI-DIF Analysis\n")
  cat(strrep("-", 46), "\n", sep = "")

  n_items <- nrow(x$dif_human)
  n_dif_h <- sum(x$dif_human$p_val < x$alpha, na.rm = TRUE)

  cat(sprintf("Human scoring  - robust scale est: %.*f  (SE: %.*f)\n",
              digits, x$human_fit$est,
              digits, x$human_fit$dtf_test$robust_se))
  cat(sprintf("               - DIF items flagged: %d / %d\n",
              n_dif_h, n_items))

  if (!is.null(x$ai_fit)) {
    n_dif_a <- sum(x$dif_ai$p_val < x$alpha, na.rm = TRUE)
    cat(sprintf("AI scoring     - robust scale est: %.*f  (SE: %.*f)\n",
                digits, x$ai_fit$est,
                digits, x$ai_fit$dtf_test$robust_se))
    cat(sprintf("               - DIF items flagged: %d / %d\n",
                n_dif_a, n_items))

    pcol <- if ("p_adj" %in% names(x$scoring_bias)) "p_adj" else "p_val"
    n_dasb <- sum(x$scoring_bias[[pcol]] < x$alpha, na.rm = TRUE)
    cat(sprintf("DASB test      - items with differential AI bias: %d / %d%s\n",
                n_dasb, n_items,
                if (pcol == "p_adj") sprintf(" (%s-adjusted)", x$adjust) else ""))
    cat(sprintf("               - design: %s   metric: %s\n",
                x$design, x$metric))
  }
  invisible(x)
}


# -----------------------------------------------------------------------
#' S3 summary method for class \code{"aidif"}
#'
#' Assembles the DIF test tables for each scoring condition, the DASB table,
#' and the AI-effect classification into a single object.
#'
#' @param object An object of class \code{"aidif"}.
#' @param adjust Optional multiplicity adjustment for the DASB p-values,
#'   recomputed from the unadjusted values. Any
#'   \code{\link[stats]{p.adjust}} method, or \code{NULL} (default) to keep
#'   whatever \code{\link{fit_aidif}} produced.
#' @param ... Further arguments (currently ignored).
#'
#' @return An object of class \code{"summary.aidif"}. Print it to see the
#'   report, or extract components directly.
#'
#' @examples
#' eg <- make_aidif_eg()
#' mod <- fit_aidif(eg$human, eg$ai)
#' s <- summary(mod, adjust = "BH")
#' s$dasb
#'
#' @export
summary.aidif <- function(object, adjust = NULL, ...) {
  if (!inherits(object, "aidif"))
    stop("Object is not of class 'aidif'.", call. = FALSE)

  dasb <- object$scoring_bias
  used_adjust <- object$adjust

  if (!is.null(adjust) && !is.null(dasb)) {
    check_aidif_adjust(adjust)
    if (identical(adjust, "none")) {
      dasb$p_adj <- NULL
    } else {
      dasb$p_adj <- stats::p.adjust(dasb$p_val, method = adjust)
    }
    used_adjust <- adjust
    attr(dasb, "adjust") <- adjust
  }

  out <- list(
    n_items   = nrow(object$dif_human),
    alpha     = object$alpha,
    scale_by  = object$scale_by,
    design    = object$design,
    metric    = object$metric,
    adjust    = used_adjust,
    human     = list(est                = object$human_fit$est,
                     se                 = object$human_fit$dtf_test$robust_se,
                     n_iter             = object$human_fit$n_iter,
                     multiple_solutions = object$human_fit$multiple.solutions,
                     dif                = object$dif_human),
    ai        = if (is.null(object$ai_fit)) NULL else
                list(est                = object$ai_fit$est,
                     se                 = object$ai_fit$dtf_test$robust_se,
                     n_iter             = object$ai_fit$n_iter,
                     multiple_solutions = object$ai_fit$multiple.solutions,
                     dif                = object$dif_ai),
    dasb      = dasb,
    ai_effect = object$ai_effect
  )
  class(out) <- "summary.aidif"
  out
}


# -----------------------------------------------------------------------
#' Print method for \code{"summary.aidif"} objects
#'
#' @param x An object of class \code{"summary.aidif"}.
#' @param digits Number of digits to display. Default \code{4}.
#' @param ... Further arguments (currently ignored).
#' @return \code{x}, invisibly.
#' @export
print.summary.aidif <- function(x, digits = 4, ...) {

  rule <- strrep("=", 62)
  cat(rule, "\n")
  cat(" AI Differential Item Functioning Analysis (aiDIF)\n")
  cat(rule, "\n\n")

  cat(sprintf("Items: %d   Scaling: %s   Alpha: %.2f\n",
              x$n_items, x$scale_by, x$alpha))
  if (!is.null(x$ai)) {
    cat(sprintf("DASB design: %s   Metric: %s   Adjustment: %s\n",
                x$design, x$metric, x$adjust))
  }
  cat("\n")

  .cond <- function(lab, cnd) {
    cat(sprintf("--- %s %s\n", lab,
                strrep("-", max(0, 56 - nchar(lab)))))
    cat(sprintf("  Robust scale estimate: %.*f  (SE: %.*f)\n",
                digits, cnd$est, digits, cnd$se))
    cat(sprintf("  Iterations: %d   Multiple solutions: %s\n\n",
                cnd$n_iter,
                if (isTRUE(cnd$multiple_solutions)) "yes" else "no"))
    cat("  Wald DIF tests:\n")
    print(round(cnd$dif, digits))
    cat("\n")
  }

  .cond("Human scoring DIF", x$human)
  if (!is.null(x$ai)) {
    .cond("AI scoring DIF", x$ai)

    cat("--- Differential AI Scoring Bias (DASB) ----------------------\n")
    cat("  H0: the human-to-AI scoring shift is the same in both groups\n")
    cat("  (Positive DASB => AI scoring disadvantages the focal group)\n\n")
    print(x$dasb, digits = digits)
    cat("\n")

    cat("--- AI-effect classification ---------------------------------\n")
    cat("  Descriptive only. It compares significance flags between the two\n")
    cat("  conditions; a change in flag status is not itself evidence of a\n")
    cat("  change in effect (Gelman & Stern, 2006). The DASB table above is\n")
    cat("  the test of whether the group contrast actually changed.\n\n")
    print(x$ai_effect)
    cat("\n  Status counts:\n")
    print(table(x$ai_effect$status))
  }
  invisible(x)
}


# -----------------------------------------------------------------------
#' S3 plot method for class \code{"aidif"}
#'
#' @param x An object of class \code{"aidif"}.
#' @param type Character. One of:
#'   \describe{
#'     \item{\code{"dif_forest"}}{Forest plot of DIF estimates with
#'       confidence intervals for both scoring conditions (default).}
#'     \item{\code{"dasb"}}{Bar chart of DASB estimates.}
#'     \item{\code{"weights"}}{Dot plot of bi-square anchor weights.}
#'     \item{\code{"rho"}}{Bi-square objective for human scoring.}
#'   }
#' @param ... Additional graphical parameters.
#' @return \code{x}, invisibly.
#' @export
plot.aidif <- function(x, type = "dif_forest", ...) {
  if (!inherits(x, "aidif"))
    stop("Object is not of class 'aidif'.", call. = FALSE)
  type <- match.arg(type, c("dif_forest", "dasb", "weights", "rho"))
  switch(type,
         dif_forest = .plot_dif_forest(x, ...),
         dasb       = .plot_dasb(x, ...),
         weights    = .plot_weights(x, ...),
         rho        = .plot_rho(x, ...))
  invisible(x)
}


# -----------------------------------------------------------------------
# Internal plot helpers
# -----------------------------------------------------------------------
.plot_dif_forest <- function(x, ...) {
  dif_h  <- x$dif_human
  n      <- nrow(dif_h)
  items  <- rownames(dif_h)
  z_crit <- stats::qnorm(1 - x$alpha / 2)

  has_ai <- !is.null(x$dif_ai)
  dif_a  <- x$dif_ai

  lo_h <- dif_h$delta - z_crit * dif_h$se
  hi_h <- dif_h$delta + z_crit * dif_h$se

  xlim <- if (has_ai) {
    range(c(lo_h, hi_h,
            dif_a$delta - z_crit * dif_a$se,
            dif_a$delta + z_crit * dif_a$se), na.rm = TRUE)
  } else {
    range(c(lo_h, hi_h), na.rm = TRUE)
  }
  xlim <- xlim + c(-0.1, 0.1) * diff(xlim)

  old_par <- par(mar = c(4, 6, 3, 2)); on.exit(par(old_par))

  y_h <- if (has_ai) seq(n, 1) + 0.15 else seq(n, 1)
  y_a <- seq(n, 1) - 0.15

  plot(dif_h$delta, y_h, xlim = xlim, ylim = c(0.5, n + 0.5),
       yaxt = "n", xlab = "DIF estimate", ylab = "",
       pch = 16, col = "#2166ac",
       main = "DIF forest plot: human vs AI scoring", ...)
  axis(2, at = seq(n, 1), labels = items, las = 1, cex.axis = 0.85)
  abline(v = 0, lty = 2, col = "grey50")
  segments(lo_h, y_h, hi_h, y_h, col = "#2166ac", lwd = 2)

  if (has_ai) {
    points(dif_a$delta, y_a, pch = 17, col = "#d6604d")
    segments(dif_a$delta - z_crit * dif_a$se, y_a,
             dif_a$delta + z_crit * dif_a$se, y_a,
             col = "#d6604d", lwd = 2)
    legend("topright", legend = c("Human", "AI"), pch = c(16, 17),
           col = c("#2166ac", "#d6604d"), lwd = 2, bty = "n", cex = 0.9)
  }
}

.plot_dasb <- function(x, ...) {
  if (is.null(x$scoring_bias))
    stop("No DASB results available. Re-run fit_aidif() with `ai_mle` supplied.",
         call. = FALSE)

  sb    <- x$scoring_bias
  items <- rownames(sb)
  pcol  <- if ("p_adj" %in% names(sb)) "p_adj" else "p_val"
  sig   <- sb[[pcol]] < x$alpha
  col_  <- ifelse(sig, "#d6604d", "#4393c3")

  old_par <- par(mar = c(4, 6, 3, 2)); on.exit(par(old_par))

  bp <- barplot(sb$DASB, horiz = TRUE, names.arg = items, las = 1,
                col = col_, border = NA,
                xlim = range(c(sb$lower, sb$upper, 0), na.rm = TRUE),
                xlab = "DASB (focal minus reference scoring shift)",
                main = "Differential AI Scoring Bias", ...)
  segments(sb$lower, bp, sb$upper, bp, col = "grey20", lwd = 1.5)
  abline(v = 0, col = "grey30")
  legend("topright",
         legend = c(sprintf("Significant (alpha = %.2f)", x$alpha),
                    "Not significant"),
         fill = c("#d6604d", "#4393c3"), bty = "n", cex = 0.9)
}

.plot_weights <- function(x, ...) {
  w     <- anchor_weights(x)
  n     <- nrow(w)
  items <- rownames(w)

  old_par <- par(mar = c(4, 6, 3, 2)); on.exit(par(old_par))

  plot(w$human_weight, seq_len(n), xlim = c(0, 1), ylim = c(0.5, n + 0.5),
       yaxt = "n", xlab = "Bi-square weight", ylab = "",
       pch = 16, col = "#2166ac",
       main = "Anchor weights: human vs AI scoring", ...)
  axis(2, at = seq_len(n), labels = items, las = 1, cex.axis = 0.85)
  abline(v = c(0, 1), lty = 3, col = "grey70")

  if (!is.null(x$ai_fit)) {
    points(w$ai_weight, seq_len(n) - 0.2, pch = 17, col = "#d6604d")
    legend("bottomright", legend = c("Human", "AI"), pch = c(16, 17),
           col = c("#2166ac", "#d6604d"), bty = "n", cex = 0.9)
  }
}

.plot_rho <- function(x, ...) {
  rp <- x$human_fit$rho.plot
  if (is.null(rp)) {
    stop("No objective curve stored in `human_fit`. Objects fitted with ",
         "aiDIF < 0.2.0 do not carry one; refit with the current version.",
         call. = FALSE)
  }
  ok <- is.finite(rp$rho)
  if (!any(ok))
    stop("The objective curve contains no finite values.", call. = FALSE)

  plot(rp$theta[ok], rp$rho[ok], type = "l",
       xlab = expression(theta), ylab = expression(rho(theta)),
       main = "Bi-square objective (human scoring)",
       col = "#2166ac", lwd = 2, ...)
  abline(v = x$human_fit$est, lty = 2, col = "#d6604d")
  legend("topright", legend = sprintf("Est = %.4f", x$human_fit$est),
         lty = 2, col = "#d6604d", bty = "n", cex = 0.9)
}
