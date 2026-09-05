# =======================================================================
# aiDIF 0.2.0 -- validate_inputs.R
#
# 0.1.0 validated list structure and group/item counts but never checked
# that the `est` data frames actually contained the a1/d1 columns that
# scoring_bias_test() goes on to index by name, nor that the covariance
# matrices were the right size for the parameters present. Malformed input
# passed validation and failed later with an opaque subscript error.
# =======================================================================

check_aidif_mle <- function(mle, label = "mle") {

  if (!is.list(mle)) {
    stop(sprintf("`%s` must be a list. See ?read_ai_scored for the required structure.",
                 label), call. = FALSE)
  }
  if (!all(c("est", "var.cov") %in% names(mle))) {
    stop(sprintf("`%s` must contain `est` and `var.cov` components. Found: %s.",
                 label, paste(names(mle), collapse = ", ")), call. = FALSE)
  }
  if (!is.list(mle$est) || !is.list(mle$var.cov) || length(mle$est) < 2L) {
    stop(sprintf("`%s$est` and `%s$var.cov` must each be lists with at least 2 groups.",
                 label, label), call. = FALSE)
  }
  if (length(mle$est) != length(mle$var.cov)) {
    stop(sprintf("`%s$est` has %d group(s) but `%s$var.cov` has %d.",
                 label, length(mle$est), label, length(mle$var.cov)),
         call. = FALSE)
  }

  expected <- paste0("group.", seq_along(mle$est))
  if (!all(expected %in% names(mle$est))) {
    stop(sprintf("`%s$est` must have elements named %s. Found: %s.",
                 label, paste(expected, collapse = ", "),
                 paste(names(mle$est), collapse = ", ")), call. = FALSE)
  }
  if (!all(expected %in% names(mle$var.cov))) {
    stop(sprintf("`%s$var.cov` must have elements named %s. Found: %s.",
                 label, paste(expected, collapse = ", "),
                 paste(names(mle$var.cov), collapse = ", ")), call. = FALSE)
  }

  ref_cols  <- NULL
  ref_items <- NULL

  for (g in expected) {
    df <- mle$est[[g]]
    if (!is.data.frame(df)) {
      stop(sprintf("`%s$est$%s` must be a data.frame.", label, g), call. = FALSE)
    }
    if (nrow(df) < 1L) {
      stop(sprintf("`%s$est$%s` has no rows.", label, g), call. = FALSE)
    }
    if (is.null(rownames(df))) {
      stop(sprintf("`%s$est$%s` must have item names as row names.", label, g),
           call. = FALSE)
    }

    # aiDIF indexes intercepts by the literal names d1, d2, ...
    a_cols <- grep("^a[0-9]+$", names(df), value = TRUE)
    d_cols <- grep("^d[0-9]+$", names(df), value = TRUE)

    if (!length(a_cols)) {
      stop(sprintf("`%s$est$%s` has no slope column. aiDIF expects `a1`. Found: %s.",
                   label, g, paste(names(df), collapse = ", ")), call. = FALSE)
    }
    if (length(a_cols) > 1L) {
      stop(sprintf(paste0("`%s$est$%s` has %d slope columns (%s). aiDIF 0.2.0 ",
                          "supports unidimensional models only."),
                   label, g, length(a_cols), paste(a_cols, collapse = ", ")),
           call. = FALSE)
    }
    if (!length(d_cols)) {
      stop(sprintf(paste0("`%s$est$%s` has no intercept column. aiDIF expects ",
                          "`d1` (and `d2`, `d3`, ... for polytomous items). ",
                          "Found: %s."),
                   label, g, paste(names(df), collapse = ", ")), call. = FALSE)
    }
    expected_d <- paste0("d", seq_along(d_cols))
    if (!identical(sort(d_cols), sort(expected_d))) {
      stop(sprintf(paste0("`%s$est$%s` intercept columns must be named ",
                          "d1..d%d consecutively. Found: %s."),
                   label, g, length(d_cols), paste(d_cols, collapse = ", ")),
           call. = FALSE)
    }
    if (!identical(names(df)[1L], a_cols)) {
      stop(sprintf(paste0("`%s$est$%s` must have the slope column `%s` first; ",
                          "the covariance index assumes the ordering ",
                          "a1, d1, d2, ... Found first column: %s."),
                   label, g, a_cols, names(df)[1L]), call. = FALSE)
    }
    if (!all(vapply(df, is.numeric, logical(1)))) {
      stop(sprintf("All columns of `%s$est$%s` must be numeric.", label, g),
           call. = FALSE)
    }

    if (is.null(ref_cols)) {
      ref_cols  <- names(df)
      ref_items <- rownames(df)
    } else {
      if (!identical(names(df), ref_cols)) {
        stop(sprintf("`%s$est$%s` has different columns than the first group.",
                     label, g), call. = FALSE)
      }
      if (!identical(rownames(df), ref_items)) {
        stop(sprintf(paste0("`%s$est$%s` has different item names, or a ",
                            "different item order, than the first group. ",
                            "Silent reordering would produce a valid-looking ",
                            "but meaningless contrast."),
                     label, g), call. = FALSE)
      }
    }

    vc <- mle$var.cov[[g]]
    if (!is.matrix(vc) && !inherits(vc, "Matrix")) {
      stop(sprintf("`%s$var.cov$%s` must be a matrix.", label, g), call. = FALSE)
    }
    n_par <- nrow(df) * ncol(df)
    if (nrow(vc) != n_par || ncol(vc) != n_par) {
      stop(sprintf(paste0("`%s$var.cov$%s` is %d x %d but %d parameters ",
                          "(%d items x %d parameters) are present in ",
                          "`%s$est$%s`."),
                   label, g, nrow(vc), ncol(vc), n_par, nrow(df), ncol(df),
                   label, g), call. = FALSE)
    }
    if (any(as.numeric(Matrix::diag(vc)) < 0)) {
      stop(sprintf("`%s$var.cov$%s` has negative variances on the diagonal.",
                   label, g), call. = FALSE)
    }
  }

  invisible(TRUE)
}


check_compatible_mles <- function(human_mle, ai_mle) {

  if (length(human_mle$est) != length(ai_mle$est)) {
    stop(sprintf("`human_mle` has %d groups but `ai_mle` has %d groups.",
                 length(human_mle$est), length(ai_mle$est)), call. = FALSE)
  }
  if (nrow(human_mle$est[[1]]) != nrow(ai_mle$est[[1]])) {
    stop(sprintf("`human_mle` has %d items but `ai_mle` has %d items.",
                 nrow(human_mle$est[[1]]), nrow(ai_mle$est[[1]])), call. = FALSE)
  }
  if (ncol(human_mle$est[[1]]) != ncol(ai_mle$est[[1]])) {
    stop("Item parameter structure (number of columns in `est`) differs ",
         "between `human_mle` and `ai_mle`.", call. = FALSE)
  }
  h_items <- rownames(human_mle$est[[1]])
  a_items <- rownames(ai_mle$est[[1]])
  if (!identical(h_items, a_items)) {
    mism <- which(h_items != a_items)
    stop("Item names differ between `human_mle` and `ai_mle` at position(s) ",
         paste(utils::head(mism, 5), collapse = ", "),
         ". The scoring conditions must use the same items in the same order.",
         call. = FALSE)
  }
  invisible(TRUE)
}


check_cross_cov <- function(cross_cov, human_mle) {
  if (!is.list(cross_cov)) {
    stop("`cross_cov` must be a list with elements `group.1` and `group.2`.",
         call. = FALSE)
  }
  expected <- names(human_mle$var.cov)
  if (!all(expected %in% names(cross_cov))) {
    stop("`cross_cov` must have elements named ",
         paste(expected, collapse = ", "), ".", call. = FALSE)
  }
  for (g in expected) {
    ref <- human_mle$var.cov[[g]]
    cc  <- cross_cov[[g]]
    if (!is.matrix(cc) && !inherits(cc, "Matrix")) {
      stop(sprintf("`cross_cov$%s` must be a matrix.", g), call. = FALSE)
    }
    if (!identical(dim(cc), dim(ref))) {
      stop(sprintf("`cross_cov$%s` is %d x %d but must match `var.cov$%s` (%d x %d).",
                   g, nrow(cc), ncol(cc), g, nrow(ref), ncol(ref)), call. = FALSE)
    }
  }
  invisible(TRUE)
}


check_aidif_alpha <- function(alpha) {
  if (!is.numeric(alpha) || length(alpha) != 1L ||
      !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
    stop("`alpha` must be a single numeric value in (0, 1).", call. = FALSE)
  }
  invisible(TRUE)
}


check_aidif_adjust <- function(adjust) {
  allowed <- c("none", stats::p.adjust.methods)
  if (!is.character(adjust) || length(adjust) != 1L || !adjust %in% allowed) {
    stop("`adjust` must be one of: ", paste(unique(allowed), collapse = ", "), ".",
         call. = FALSE)
  }
  invisible(TRUE)
}
