# Design matrices of new data for an lme4 fit, in the fit's own coordinates.


#' Design matrices of new data for an lme4 fit
#'
#' Build the fixed-effect design, the (transposed) random-effect design and the
#' formula offset of new data, in exactly the coordinates of a fitted lme4
#' model.  The fixed-effect columns match `lme4::fixef(fit)` and the rows of
#' the random-effect design match `lme4::getME(fit, "b")`, so that the
#' link-scale prediction on the new data is
#'
#'     fixed_design %*% fixef(fit) + t(random_design_t) %*% getME(fit, "b") + offset
#'
#' which is what `predict(fit, newdata, type = "link")` returns.  Because the
#' prediction is written as an explicit function of the fitted parameters, it
#' can be differentiated with respect to them, e.g. to get the sensitivity of
#' an average prediction to the data weights.
#'
#' @param fit An lme4 fit (`lmer` or `glmer`), i.e. a `merMod` object.
#' @param newdata A data frame with the variables that the right-hand side of
#'   the model formula needs.  The response is not needed.
#' @param allow_new_levels If `FALSE` (the default), grouping-factor levels
#'   that the fit has not seen are an error.  If `TRUE`, they get no random
#'   effect, as with `predict(..., allow.new.levels = TRUE)`.
#' @param check_predictions If `TRUE` (the default), check that the result
#'   reproduces `predict(fit, newdata, type = "link")`.
#'
#' @return A list with
#'   * `fixed_design`: dense matrix with one row per row of `newdata` and
#'     columns matching `lme4::fixef(fit)`.
#'   * `random_design_t`: sparse matrix with one column per row of `newdata`
#'     and rows matching `lme4::getME(fit, "b")`.  It is transposed, like
#'     `lme4::getME(fit, "Zt")`.
#'   * `offset`: numeric vector with the formula offset of each row of
#'     `newdata` (zero if the formula has none).
#'@export
get_lmer_design_matrices <- function(fit, newdata, allow_new_levels = FALSE,
                                check_predictions = TRUE) {
  if (!inherits(fit, "merMod")) {
    stop("fit must be an lme4 fit (a merMod object)")
  }
  if (!is.data.frame(newdata) || nrow(newdata) == 0) {
    stop("newdata must be a data frame with at least one row")
  }
  fitted_frame <- stats::model.frame(fit)
  if ("(offset)" %in% names(fitted_frame)) {
    stop("fit has an offset passed with the offset= argument, whose value on ",
         "newdata is unknown; write it in the formula with offset() instead")
  }

  # The levels of every factor or character variable used in the fit, so that
  # newdata is coded the same way (same dummy columns, in the same order) even
  # when it contains only some of the levels, or orders them differently.
  fitted_levels <- get_fitted_variable_levels(fitted_frame)

  fixed_terms <- stats::delete.response(stats::terms(fit, fixed.only = TRUE))
  random_terms <- stats::delete.response(stats::terms(fit, random.only = TRUE))
  stop_if_missing_values(newdata, union(all.vars(fixed_terms), all.vars(random_terms)))

  fixed <- get_new_fixed_design(fit, newdata, fixed_terms, fitted_levels)
  random_design_t <- get_new_random_design_t(
    fit, newdata, random_terms, fitted_frame, fitted_levels, allow_new_levels)

  if (check_predictions) {
    linear_predictor <- as.numeric(
      fixed$fixed_design %*% lme4::fixef(fit) +
        Matrix::crossprod(random_design_t, lme4::getME(fit, "b"))) +
      fixed$offset
    lme4_prediction <- unname(stats::predict(
      fit, newdata, type = "link", allow.new.levels = allow_new_levels))
    agreement <- all.equal(linear_predictor, lme4_prediction, tolerance = 1e-8)
    if (!isTRUE(agreement)) {
      stop("The new-data design does not reproduce predict(fit, newdata): ",
           paste(agreement, collapse = "; "))
    }
  }

  list(fixed_design = fixed$fixed_design,
       random_design_t = random_design_t,
       offset = fixed$offset)
}


# Levels of each categorical variable used in a fit.
#
# Input:
#   fitted_frame: data frame, the model frame of the fit,
#     i.e. stats::model.frame(fit), with one column per variable in the formula.
# Output:
#   Named list with one entry per factor or character column of fitted_frame.
#   Each entry is a character vector of that variable's levels in the order
#   the fit used: levels(column) for factors, and sort(unique(column)) for
#   character columns, which is how model.matrix codes them.
get_fitted_variable_levels <- function(fitted_frame) {
  is_categorical <- vapply(
    fitted_frame, function(column) is.factor(column) || is.character(column), TRUE)
  lapply(fitted_frame[is_categorical], function(column) {
    if (is.factor(column)) levels(column) else sort(unique(column))
  })
}


# Stop with an informative error if newdata lacks a needed variable, or has a
# missing value in one.
#
# Input:
#   newdata: data frame of new rows, as passed to get_lmer_design_matrices.
#   variable_names: character vector, the names of the variables the model
#     formula needs (from all.vars on the fit's fixed and random terms).
# Output:
#   None; called for its error.  Returns NULL invisibly when all is well.
stop_if_missing_values <- function(newdata, variable_names) {
  missing_variables <- setdiff(variable_names, names(newdata))
  if (length(missing_variables) > 0) {
    stop("newdata is missing variables: ", paste(missing_variables, collapse = ", "))
  }
  has_missing <- vapply(variable_names, function(name) anyNA(newdata[[name]]), TRUE)
  if (any(has_missing)) {
    stop("newdata has missing values in: ",
         paste(variable_names[has_missing], collapse = ", "))
  }
  invisible(NULL)
}


# Model frame of newdata, with categorical variables coded as in the fit.
#
# Input:
#   model_terms: terms object without a response, e.g.
#     delete.response(terms(fit, fixed.only = TRUE)).  Any data-dependent
#     transformations (poly, scale, ...) carry their fitted parameters in its
#     "predvars" attribute.
#   newdata: data frame of new rows, as passed to get_lmer_design_matrices.
#   fitted_levels: named list of fitted levels, from get_fitted_variable_levels.
# Output:
#   Data frame with one row per row of newdata and one column per variable
#   (or transformed variable) in model_terms, as returned by
#   stats::model.frame.  Factor and character variables are factors with the
#   fitted levels; a value the fit has not seen becomes NA.
get_new_model_frame <- function(model_terms, newdata, fitted_levels) {
  levels_used <- fitted_levels[intersect(names(fitted_levels), all.vars(model_terms))]
  for (name in names(levels_used)) {
    if (is.character(newdata[[name]]) || is.factor(newdata[[name]])) {
      newdata[[name]] <- factor(as.character(newdata[[name]]), levels = levels_used[[name]])
    }
  }
  stats::model.frame(model_terms, newdata, na.action = stats::na.pass, xlev = levels_used)
}


# Fixed-effect design and formula offset of newdata.
#
# Input:
#   fit: lme4 merMod fit.
#   newdata: data frame of new rows, as passed to get_lmer_design_matrices.
#   fixed_terms: terms object of the fixed-effect part of the formula, without
#     the response: delete.response(terms(fit, fixed.only = TRUE)).
#   fitted_levels: named list of fitted levels, from get_fitted_variable_levels.
# Output:
#   List with
#     fixed_design: dense numeric matrix, one row per row of newdata, with the
#       same columns (names and order) as lme4::getME(fit, "X"), so that
#       fixed_design %*% fixef(fit) is the fixed part of the linear predictor.
#     offset: numeric vector, one entry per row of newdata, the value of any
#       offset() terms in the formula (zeros if there are none).
get_new_fixed_design <- function(fit, newdata, fixed_terms, fitted_levels) {
  fitted_fixed_design <- lme4::getME(fit, "X")
  fixed_frame <- get_new_model_frame(fixed_terms, newdata, fitted_levels)
  new_fixed_factors <- vapply(fixed_frame, is.factor, TRUE)
  if (any(vapply(fixed_frame[new_fixed_factors], anyNA, TRUE))) {
    stop("newdata has levels of a fixed-effect factor that the fit has not seen")
  }
  fixed_design <- stats::model.matrix(
    fixed_terms, fixed_frame, contrasts.arg = attr(fitted_fixed_design, "contrasts"))

  # lme4 drops rank-deficient columns before fitting; drop the same ones here.
  dropped_columns <- attr(fitted_fixed_design, "col.dropped")
  if (length(dropped_columns) > 0) {
    fixed_design <- fixed_design[, -dropped_columns, drop = FALSE]
  }
  if (!identical(colnames(fixed_design), colnames(fitted_fixed_design))) {
    stop("The new fixed-effect columns do not match the fitted ones")
  }
  attr(fixed_design, "assign") <- NULL
  attr(fixed_design, "contrasts") <- NULL
  rownames(fixed_design) <- NULL

  offset <- stats::model.offset(fixed_frame)
  if (is.null(offset)) offset <- rep(0, nrow(fixed_design))
  list(fixed_design = fixed_design, offset = as.numeric(offset))
}


# Transposed random-effect design of newdata, with one row per fitted random
# effect.
#
# Input:
#   fit: lme4 merMod fit.
#   newdata: data frame of new rows, as passed to get_lmer_design_matrices.
#   random_terms: terms object of the variables in the random-effect terms,
#     without the response: delete.response(terms(fit, random.only = TRUE)).
#   fitted_frame: data frame, the model frame of the fit, stats::model.frame(fit).
#   fitted_levels: named list of fitted levels, from get_fitted_variable_levels.
#   allow_new_levels: logical; see get_lmer_design_matrices.
# Output:
#   Sparse Matrix (dgCMatrix) with one row per fitted random effect, in the
#   order of lme4::getME(fit, "b") and with the row names of
#   lme4::getME(fit, "Zt"), and one column per row of newdata.  Its transpose
#   times getME(fit, "b") is the random part of the linear predictor.  Rows
#   for groups that do not appear in newdata are zero.
#
# How it works:
# lme4 builds Zt with one block of rows per random-effect term.  Within a
# term, rows run over the levels of its grouping factor, and within each level
# over the term's coefficients.  The new data usually has only some of the
# levels, so its Zt has fewer rows; each of its rows is matched to a fitted
# row by (term, level, coefficient) and moved there.
get_new_random_design_t <- function(fit, newdata, random_terms, fitted_frame,
                                    fitted_levels, allow_new_levels) {
  random_frame <- get_new_model_frame(random_terms, newdata, fitted_levels)

  # Random slopes on factors must use the fitted contrasts.
  for (name in intersect(names(random_frame), names(fitted_frame))) {
    fitted_contrasts <- attr(fitted_frame[[name]], "contrasts")
    if (is.factor(random_frame[[name]]) && !is.null(fitted_contrasts)) {
      stats::contrasts(random_frame[[name]]) <- fitted_contrasts
    }
  }

  # Recent lme4 versions moved mkReTrms and findbars to the reformulas package.
  formula_tools <- if (requireNamespace("reformulas", quietly = TRUE)) {
    asNamespace("reformulas")
  } else {
    asNamespace("lme4")
  }
  random_effect_bars <- formula_tools$findbars(stats::formula(fit))
  new_terms <- formula_tools$mkReTrms(random_effect_bars, random_frame)

  fitted_keys <- get_random_effect_row_keys(
    lme4::getME(fit, "flist"), lme4::getME(fit, "cnms"))
  if (anyDuplicated(fitted_keys)) {
    stop("The fit has repeated random-effect terms, which are not supported")
  }
  new_keys <- get_random_effect_row_keys(new_terms$flist, new_terms$cnms)
  fitted_row_of_new_row <- match(new_keys, fitted_keys)

  # Nonzero entries of the new Zt, as (row, column, value), zero-based rows.
  new_design_t <- methods::as(new_terms$Zt, "TsparseMatrix")
  entry_fitted_row <- fitted_row_of_new_row[new_design_t@i + 1L]
  entry_is_new_level <- is.na(entry_fitted_row)
  if (any(entry_is_new_level) && !allow_new_levels) {
    new_levels <- unique(sub("^.*\r(.*)\r.*$", "\\1",
                             new_keys[new_design_t@i[entry_is_new_level] + 1L]))
    stop("newdata has grouping-factor levels that the fit has not seen: ",
         paste(utils::head(new_levels, 10), collapse = ", "),
         "; use allow_new_levels = TRUE to give them no random effect")
  }

  fitted_design_t <- lme4::getME(fit, "Zt")
  keep <- !entry_is_new_level
  Matrix::sparseMatrix(
    i = entry_fitted_row[keep],
    j = new_design_t@j[keep] + 1L,
    x = new_design_t@x[keep],
    dims = c(nrow(fitted_design_t), nrow(newdata)),
    dimnames = list(rownames(fitted_design_t), NULL))
}


# One identifying string per row of an lme4 random-effect design.
#
# Input:
#   grouping_factors: named list of grouping factors with an "assign"
#     attribute mapping each term to its factor, as in lme4::getME(fit, "flist")
#     or the flist entry of mkReTrms output.
#   coefficient_names: named list with one character vector per random-effect
#     term, naming the term's coefficients (e.g. "(Intercept)", "Days"); the
#     list names are the grouping factor names.  As in lme4::getME(fit, "cnms")
#     or the cnms entry of mkReTrms output.
# Output:
#   Character vector with one entry per row of the corresponding Zt, in lme4's
#   row order (term, then level, then coefficient).  Each entry joins the term
#   (grouping factor name and its coefficient names), the level and the
#   coefficient with carriage returns, so that rows of two designs built from
#   the same formula can be matched by value.
get_random_effect_row_keys <- function(grouping_factors, coefficient_names) {
  factor_of_term <- attr(grouping_factors, "assign")
  term_keys <- lapply(seq_along(coefficient_names), function(term) {
    term_coefficients <- coefficient_names[[term]]
    term_levels <- levels(grouping_factors[[factor_of_term[term]]])
    term_label <- paste0(names(coefficient_names)[term], "|",
                         paste(term_coefficients, collapse = ","))
    paste(term_label,
          rep(term_levels, each = length(term_coefficients)),
          rep(term_coefficients, times = length(term_levels)),
          sep = "\r")
  })
  unlist(term_keys)
}
