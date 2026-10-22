# =======================================================================
# aiDIF 0.2.0 -- adapters.R
#
# Converts fitted objects from external IRT software into the mle list
# structure aiDIF expects. mirt stays in Suggests: the adapter is only
# reachable when the user already has mirt installed.
# =======================================================================


# -----------------------------------------------------------------------
#' Convert a fitted IRT model into aiDIF input
#'
#' Extracts group-specific item parameter estimates and their asymptotic
#' covariance matrices from a fitted multiple-group IRT model and returns
#' the mle list structure that \code{\link{fit_aidif}} and
#' \code{\link{scoring_bias_test}} expect.
#'
#' This removes the manual extraction step that 0.1.0 required, in which
#' users had to slice a joint covariance matrix and reassemble parameter
#' data frames by hand.
#'
#' @param object A fitted model. Currently only multiple-group
#'   \code{MultipleGroupClass} objects from \pkg{mirt} are supported, fitted
#'   with \code{SE = TRUE} so that a covariance matrix is available.
#' @param groups Optional character vector of length two giving the
#'   reference and focal group names, in that order. Defaults to the first
#'   two groups in the fitted object, in the order mirt stores them.
#'   Supply this explicitly: silently taking the first two groups is the
#'   kind of default that produces a valid-looking but reversed contrast.
#' @param ... Passed to methods.
#'
#' @return A list with components \code{par.names}, \code{est}, and
#'   \code{var.cov}, suitable as \code{human_mle} or \code{ai_mle}.
#'
#' @examples
#' \donttest{
#' if (requireNamespace("mirt", quietly = TRUE)) {
#'   grp <- rep(c("reference", "focal"), each = 196)
#'   mod <- mirt::multipleGroup(mirt::Science, 1, group = grp, SE = TRUE,
#'                              verbose = FALSE)
#'
#'   dat <- as_aidif(mod, groups = c("reference", "focal"))
#'   str(dat$est$group.1)
#'
#'   # In practice the two arguments to fit_aidif() come from two separate
#'   # calibrations, one per scoring condition:
#'   #   fit <- fit_aidif(as_aidif(human_mod), as_aidif(ai_mod))
#' }
#' }
#'
#' @seealso \code{\link{read_ai_scored}}, \code{\link{fit_aidif}}
#' @export
as_aidif <- function(object, groups = NULL, ...) {
  UseMethod("as_aidif")
}


#' @export
as_aidif.default <- function(object, groups = NULL, ...) {
  stop("No as_aidif() method for objects of class ",
       paste(sQuote(class(object)), collapse = "/"),
       ". Currently only multiple-group mirt fits are supported; for other ",
       "software, build the mle list by hand and validate it with ",
       "read_ai_scored(). See ?read_ai_scored for the required structure.",
       call. = FALSE)
}


#' @rdname as_aidif
#' @export
as_aidif.MultipleGroupClass <- function(object, groups = NULL, ...) {

  if (!requireNamespace("mirt", quietly = TRUE)) {
    stop("Package 'mirt' is required to convert mirt fits. ",
         "Install it with install.packages(\"mirt\").", call. = FALSE)
  }

  # mod2values() is mirt's documented parameter table: one row per parameter
  # with group, item, name, parnum, value and est. The estimated parameters in
  # parnum order are the rows and columns of vcov. Matching on that table is
  # stable across mirt versions; matching on vcov dimname strings is not.
  pv <- mirt::mod2values(object)
  vc_full <- mirt::extract.mirt(object, "vcov")

  if (is.null(vc_full) || all(is.na(vc_full))) {
    stop("The fitted model carries no covariance matrix. Refit with SE = TRUE.",
         call. = FALSE)
  }

  est_rows <- pv[pv$est, , drop = FALSE]
  est_rows <- est_rows[order(est_rows$parnum), , drop = FALSE]

  if (nrow(est_rows) != nrow(vc_full)) {
    stop("mirt reports ", nrow(est_rows), " estimated parameters but the ",
         "covariance matrix is ", nrow(vc_full), " x ", ncol(vc_full), ". ",
         "aiDIF cannot align them. Extract the parameters and covariance ",
         "manually and use read_ai_scored().", call. = FALSE)
  }

  # Verify the ordering assumption rather than trusting it. `parvec` is the
  # estimated parameter vector in the same order as the rows of vcov, so if it
  # agrees elementwise with mod2values() sorted by parnum, the mapping below is
  # sound. A mismatch would otherwise produce a silently mis-sliced covariance
  # matrix -- wrong standard errors with no error raised.
  parvec <- tryCatch(mirt::extract.mirt(object, "parvec"),
                     error = function(e) NULL)
  if (!is.null(parvec) && length(parvec) != nrow(est_rows)) {
    warning("mirt's `parvec` has length ", length(parvec), " but ",
            nrow(est_rows), " parameters are marked as estimated. aiDIF ",
            "cannot verify the covariance ordering for this fit; check the ",
            "standard errors against coef(mod, printSE = TRUE).",
            call. = FALSE)
  }
  if (!is.null(parvec) && length(parvec) == nrow(est_rows)) {
    if (!isTRUE(all.equal(unname(as.numeric(parvec)),
                          unname(as.numeric(est_rows$value)),
                          tolerance = 1e-6))) {
      stop("aiDIF could not confirm that the mirt covariance matrix is ",
           "ordered by parameter number: `parvec` does not match the ",
           "estimated values from mod2values() sorted by parnum. Refusing to ",
           "slice the covariance matrix, since a wrong slice would give ",
           "incorrect standard errors without any visible error. Please run ",
           "aiDIF:::aidif_mirt_report() on this fit and report it at ",
           "https://github.com/subirhait/aiDIF/issues .",
           call. = FALSE)
    }
  }

  # parnum -> position in vcov
  vidx <- stats::setNames(seq_len(nrow(est_rows)), as.character(est_rows$parnum))

  all_groups <- tryCatch(mirt::extract.mirt(object, "groupNames"),
                         error = function(e) NULL)
  if (is.null(all_groups)) all_groups <- unique(pv$group)

  if (is.null(groups)) {
    if (length(all_groups) < 2L) {
      stop("The fitted model has fewer than two groups.", call. = FALSE)
    }
    groups <- all_groups[1:2]
    message("Using groups ", sQuote(groups[1]), " (reference) and ",
            sQuote(groups[2]), " (focal). Pass `groups` explicitly to be sure ",
            "the contrast runs in the direction you intend.")
  }
  if (length(groups) != 2L) {
    stop("`groups` must name exactly two groups.", call. = FALSE)
  }
  if (!all(groups %in% all_groups)) {
    stop("Group(s) not found in the fitted model: ",
         paste(setdiff(groups, all_groups), collapse = ", "),
         ". Available: ", paste(all_groups, collapse = ", "), ".",
         call. = FALSE)
  }

  est_list   <- list()
  vcv_list   <- list()
  item_names <- NULL
  par_order  <- NULL

  for (g in seq_along(groups)) {
    grp <- groups[g]
    pg  <- pv[pv$group == grp & pv$item != "GROUP", , drop = FALSE]
    if (!nrow(pg)) {
      stop("No item parameters found for group ", sQuote(grp), ".",
           call. = FALSE)
    }

    items <- unique(as.character(pg$item))

    # mirt names the single 2PL intercept "d"; aiDIF expects "d1". Polytomous
    # models already use d1, d2, ...
    pg$name <- as.character(pg$name)
    pg$name[pg$name == "d"] <- "d1"

    # Sort numerically, not lexically: sort() would give d1, d10, d11, d2 for
    # items with ten or more thresholds, silently scrambling the column order
    # that scoring_bias_test() relies on when it indexes the vcov diagonal.
    .numsort <- function(x, prefix) {
      x <- unique(x)
      x[order(as.integer(sub(paste0("^", prefix), "", x)))]
    }
    a_nm <- .numsort(grep("^a[0-9]+$", pg$name, value = TRUE), "a")
    d_nm <- .numsort(grep("^d[0-9]+$", pg$name, value = TRUE), "d")

    if (length(a_nm) != 1L) {
      stop("Expected exactly one slope parameter per item; found: ",
           paste(a_nm, collapse = ", "),
           ". aiDIF supports unidimensional models only.", call. = FALSE)
    }
    if (!length(d_nm)) {
      stop("No intercept parameters found for group ", sQuote(grp),
           ". Available parameter names: ",
           paste(sort(unique(pg$name)), collapse = ", "), ".", call. = FALSE)
    }

    this_order <- c(a_nm, d_nm)
    if (is.null(par_order)) par_order <- this_order
    if (!identical(this_order, par_order)) {
      stop("Groups have different item parameter structures.", call. = FALSE)
    }
    if (is.null(item_names)) item_names <- items
    if (!identical(items, item_names)) {
      stop("Groups have different items, or the same items in a different ",
           "order.", call. = FALSE)
    }

    # Look up value and parnum for every (item, parameter) cell.
    key    <- paste(pg$item, pg$name, sep = "\r")
    want   <- paste(rep(items, each = length(par_order)),
                    rep(par_order, times = length(items)), sep = "\r")
    hit    <- match(want, key)

    if (anyNA(hit)) {
      missing <- sub("\r", ".", want[is.na(hit)], fixed = TRUE)
      stop("Missing parameters in group ", sQuote(grp), ": ",
           paste(utils::head(missing, 5), collapse = ", "),
           if (length(missing) > 5) " ..." else "", ".", call. = FALSE)
    }

    vals    <- pg$value[hit]
    parnums <- pg$parnum[hit]

    cf <- as.data.frame(matrix(vals, nrow = length(items),
                               ncol = length(par_order), byrow = TRUE))
    names(cf)    <- par_order
    rownames(cf) <- items
    est_list[[paste0("group.", g)]] <- cf

    pos <- vidx[as.character(parnums)]
    if (anyNA(pos)) {
      fixed <- sub("\r", ".", want[is.na(pos)], fixed = TRUE)
      stop("Some item parameters in group ", sQuote(grp), " are fixed or ",
           "constrained and therefore absent from the covariance matrix: ",
           paste(utils::head(fixed, 5), collapse = ", "),
           if (length(fixed) > 5) " ..." else "",
           ". aiDIF needs a free, separately estimated parameter per item per ",
           "group. Refit without invariance constraints on the item ",
           "parameters.", call. = FALSE)
    }
    pos <- as.integer(pos)
    vcg <- as.matrix(vc_full[pos, pos, drop = FALSE])
    lab <- paste(rep(items, each = length(par_order)),
                 rep(par_order, times = length(items)), sep = ".")
    dimnames(vcg) <- list(lab, lab)
    vcv_list[[paste0("group.", g)]] <- vcg
  }

  pn <- as.vector(t(outer(item_names, par_order, paste, sep = ".")))

  out <- list(
    par.names = list(internal = pn, original = pn),
    est       = est_list,
    var.cov   = vcv_list
  )

  # Fail here rather than three functions downstream.
  check_aidif_mle(out, label = "as_aidif() result")
  out
}


# -----------------------------------------------------------------------
# Diagnostic helper. Not exported. If as_aidif() fails on a mirt fit, run
#   aiDIF:::aidif_mirt_report(mod)
# and send the output with a bug report.
# -----------------------------------------------------------------------
aidif_mirt_report <- function(object) {
  if (!requireNamespace("mirt", quietly = TRUE))
    stop("mirt is not installed.", call. = FALSE)
  pv <- mirt::mod2values(object)
  vc <- tryCatch(mirt::extract.mirt(object, "vcov"),
                 error = function(e) NULL)
  cat("mirt version: ", as.character(utils::packageVersion("mirt")), "\n", sep = "")
  cat("class:        ", paste(class(object), collapse = "/"), "\n", sep = "")
  cat("vcov dim:     ",
      if (is.null(vc)) "NULL" else paste(dim(vc), collapse = " x "), "\n", sep = "")
  cat("estimated pars:", sum(pv$est), "\n")
  pvec <- tryCatch(mirt::extract.mirt(object, "parvec"), error = function(e) NULL)
  cat("parvec length: ", if (is.null(pvec)) "NULL" else length(pvec), "\n", sep = "")
  if (!is.null(pvec)) {
    er <- pv[pv$est, , drop = FALSE]
    er <- er[order(er$parnum), , drop = FALSE]
    cat("parvec matches mod2values order: ",
        if (length(pvec) != nrow(er)) "LENGTH MISMATCH" else
          isTRUE(all.equal(unname(as.numeric(pvec)),
                           unname(as.numeric(er$value)), tolerance = 1e-6)),
        "\n", sep = "")
  }
  cat("groups:       ", paste(unique(pv$group), collapse = ", "), "\n", sep = "")
  cat("param names:  ", paste(sort(unique(pv$name)), collapse = ", "), "\n\n", sep = "")
  cat("head(mod2values):\n")
  print(utils::head(pv[, intersect(c("group", "item", "name", "parnum",
                                     "value", "est"), names(pv))], 12))
  if (!is.null(vc) && !is.null(colnames(vc))) {
    cat("\nfirst vcov colnames:\n")
    print(utils::head(colnames(vc), 10))
  }
  invisible(NULL)
}


# -----------------------------------------------------------------------
#' Cross-check the robust scaling engine against robustDIF
#'
#' aiDIF ships its own implementation of the robust scaling estimator of
#' Halpin (2024), which is also implemented in the \pkg{robustDIF}
#' package. This function runs both on the same item parameter estimates
#' and reports the robust location estimate from each, for every scaling
#' convention. Agreement to numerical tolerance confirms that the
#' within-condition DIF step of aiDIF reproduces the reference
#' implementation; aiDIF's contribution is the cross-condition (human vs.
#' AI) layer built on top of it.
#'
#' @param mle A validated mle list, for example from \code{\link{as_aidif}}.
#' @param alpha Significance level, passed to both packages. Default
#'   \code{0.05}.
#'
#' @return A data frame with one row per scaling convention
#'   (\code{"pooled"}, \code{"ref"}, \code{"focal"}; robustDIF's
#'   \code{d_fun3}, \code{d_fun1}, \code{d_fun2}) and columns
#'   \code{aiDIF}, \code{robustDIF}, and \code{abs_diff}.
#'
#' @examples
#' if (requireNamespace("robustDIF", quietly = TRUE)) {
#'   eg <- make_aidif_eg()
#'   compare_robustdif(eg$human)
#' }
#'
#' @references
#' Halpin, P. F. (2024). Differential item functioning via robust scaling.
#' \emph{Psychometrika}, 89, 796--821. \doi{10.1007/s11336-024-09957-6}
#'
#' @export
compare_robustdif <- function(mle, alpha = 0.05) {
  if (!requireNamespace("robustDIF", quietly = TRUE)) {
    stop("Package 'robustDIF' is required for this comparison. ",
         "Install it with install.packages(\"robustDIF\").", call. = FALSE)
  }
  check_aidif_mle(mle)
  conv <- c(pooled = "d_fun3", ref = "d_fun1", focal = "d_fun2")
  ours <- vapply(names(conv), function(s)
    estimate_robust_scale(mle, alpha = alpha, scale_by = s)$est, numeric(1))
  theirs <- vapply(conv, function(f)
    as.numeric(robustDIF::rdif(mle, fun = f, alpha = alpha)$est), numeric(1))
  data.frame(scale_by  = names(conv),
             robustDIF_fun = unname(conv),
             aiDIF     = unname(ours),
             robustDIF = unname(theirs),
             abs_diff  = abs(unname(ours) - unname(theirs)),
             stringsAsFactors = FALSE)
}
