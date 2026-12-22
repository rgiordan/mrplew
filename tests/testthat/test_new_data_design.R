#!/usr/bin/env Rscript
#
# Tests for get_lmer_design_matrices: the new-data design matrices must line up with
# the fitted coordinates of an lme4 model and reproduce predict().

library(mrplew)
library(testthat)
library(lme4)

context("get_lmer_design_matrices")


# Fit quietly: some corner cases (rank deficiency, tiny groups) make lme4
# print messages or singular-fit notices that are not what is being tested.
QuietFit <- function(expr) {
  suppressMessages(suppressWarnings(expr))
}


# Check the shapes and names of a design against the fit, and that it
# reproduces lme4's own link-scale prediction.
ExpectMatchesLme4 <- function(fit, newdata, allow_new_levels = FALSE) {
  design <- get_lmer_design_matrices(fit, newdata, allow_new_levels = allow_new_levels,
                            check_predictions = FALSE)

  expect_equal(dim(design$fixed_design), c(nrow(newdata), length(fixef(fit))))
  expect_equal(colnames(design$fixed_design), names(fixef(fit)))
  expect_equal(dim(design$random_design_t),
               c(length(getME(fit, "b")), nrow(newdata)))
  expect_equal(rownames(design$random_design_t), rownames(getME(fit, "Zt")))
  expect_length(design$offset, nrow(newdata))

  linear_predictor <- as.numeric(
    design$fixed_design %*% fixef(fit) +
      Matrix::crossprod(design$random_design_t, getME(fit, "b"))) +
    design$offset
  lme4_prediction <- unname(predict(
    fit, newdata, type = "link", allow.new.levels = allow_new_levels))
  AssertNearlyEqual(linear_predictor, lme4_prediction, tol = 1e-8,
                    desc = "prediction")
  invisible(design)
}


# On the training data itself, the design must equal lme4's own X and Zt
# exactly, entry by entry.
ExpectReproducesTrainingDesign <- function(fit, data) {
  design <- get_lmer_design_matrices(fit, data)
  fitted_fixed_design <- getME(fit, "X")
  AssertNearlyEqual(design$fixed_design, unname(as.matrix(fitted_fixed_design)),
                    tol = 1e-12, desc = "X")
  AssertNearlyEqual(as.matrix(design$random_design_t),
                    as.matrix(getME(fit, "Zt")), tol = 1e-12, desc = "Zt")
  AssertNearlyEqual(design$offset, getME(fit, "offset"), tol = 1e-12,
                    desc = "offset")
}


test_that("correlated random slope, subset of groups, new covariate values", {
  fit <- lmer(Reaction ~ Days + (Days | Subject), sleepstudy, REML = FALSE)
  ExpectReproducesTrainingDesign(fit, sleepstudy)
  newdata <- data.frame(Days = c(2.5, 7, 11, -1),
                        Subject = c("308", "335", "372", "308"))
  design <- ExpectMatchesLme4(fit, newdata)
  # Groups that are not in newdata contribute nothing.
  used_rows <- Matrix::rowSums(abs(design$random_design_t)) > 0
  expect_setequal(unique(rownames(design$random_design_t)[used_rows]),
                  c("308", "335", "372"))
})


test_that("a single new row works", {
  fit <- lmer(Reaction ~ Days + (Days | Subject), sleepstudy)
  ExpectMatchesLme4(fit, data.frame(Days = 3, Subject = "351"))
})


test_that("newdata need not contain the response", {
  fit <- lmer(Reaction ~ Days + (1 | Subject), sleepstudy)
  newdata <- sleepstudy[1:5, c("Days", "Subject")]
  ExpectMatchesLme4(fit, newdata)
})


test_that("uncorrelated random effects (||) with the same grouping factor", {
  fit <- QuietFit(lmer(Reaction ~ Days + (Days || Subject), sleepstudy))
  ExpectReproducesTrainingDesign(fit, sleepstudy)
  ExpectMatchesLme4(fit, sleepstudy[c(180, 3, 50), ])
})


test_that("nested random effects create an interaction grouping factor", {
  fit <- QuietFit(lmer(strength ~ 1 + (1 | batch / cask), Pastes))
  ExpectReproducesTrainingDesign(fit, Pastes)
  ExpectMatchesLme4(fit, Pastes[c(60, 1, 31, 32), ])
})


test_that("explicit interaction grouping factor", {
  fit <- QuietFit(lmer(strength ~ 1 + (1 | batch) + (1 | batch:cask), Pastes))
  ExpectReproducesTrainingDesign(fit, Pastes)
  ExpectMatchesLme4(fit, Pastes[c(7, 8, 59), ])
})


test_that("crossed random effects, with terms ordered by number of levels", {
  fit <- lmer(diameter ~ 1 + (1 | plate) + (1 | sample), Penicillin)
  ExpectReproducesTrainingDesign(fit, Penicillin)
  # newdata with more samples than plates reverses lme4's term ordering if
  # the levels were recounted on newdata.
  ExpectMatchesLme4(fit, Penicillin[c(1:6, 140), ])
})


test_that("factor fixed effects with a subset of levels, in a different order", {
  data <- transform(sleepstudy, period = factor(cut(Days, c(-1, 3, 6, 9)),
                                                labels = c("early", "mid", "late")))
  fit <- lmer(Reaction ~ period * Days + (1 | Subject), data)
  ExpectReproducesTrainingDesign(fit, data)
  newdata <- data.frame(Days = c(8, 9), Subject = c("309", "310"),
                        period = factor(c("late", "late"), levels = c("late", "mid", "early")))
  ExpectMatchesLme4(fit, newdata)
})


test_that("custom contrasts on a fixed-effect factor", {
  data <- transform(sleepstudy, period = factor(Days %/% 4))
  contrasts(data$period) <- contr.sum(3)
  fit <- lmer(Reaction ~ period + (1 | Subject), data)
  ExpectReproducesTrainingDesign(fit, data)
  ExpectMatchesLme4(fit, data[c(1, 10), ])
})


test_that("model without a fixed intercept", {
  data <- transform(sleepstudy, period = factor(Days %/% 4))
  fit <- lmer(Reaction ~ 0 + period + (1 | Subject), data)
  ExpectReproducesTrainingDesign(fit, data)
  ExpectMatchesLme4(fit, data[c(2, 20, 100), ])
})


test_that("character variables in the fitted data", {
  data <- transform(sleepstudy,
                    Subject = as.character(Subject),
                    half = ifelse(Days < 5, "first", "second"),
                    stringsAsFactors = FALSE)
  fit <- lmer(Reaction ~ half + Days + (1 | Subject), data)
  ExpectReproducesTrainingDesign(fit, data)
  # Only the second level of 'half' appears in newdata.
  ExpectMatchesLme4(fit, data.frame(half = "second", Days = 7, Subject = "330"))
})


test_that("grouping factor given with its levels in a different order", {
  fit <- lmer(Reaction ~ Days + (Days | Subject), sleepstudy)
  newdata <- sleepstudy[c(1, 100, 170), ]
  newdata$Subject <- factor(as.character(newdata$Subject),
                            levels = rev(levels(sleepstudy$Subject)))
  ExpectMatchesLme4(fit, newdata)
})


test_that("data-dependent transformations use the fitted values (poly, scale)", {
  fit <- lmer(Reaction ~ poly(Days, 2) + scale(log(Days + 1)) +
                (1 | Subject), sleepstudy)
  ExpectReproducesTrainingDesign(fit, sleepstudy)
  # Few rows, so recomputing the transformations on newdata would differ.
  ExpectMatchesLme4(fit, data.frame(Days = c(0.5, 12), Subject = c("308", "309")))
})


test_that("transformed covariate in a random slope", {
  fit <- QuietFit(lmer(Reaction ~ Days + (log(Days + 1) | Subject), sleepstudy))
  ExpectReproducesTrainingDesign(fit, sleepstudy)
  ExpectMatchesLme4(fit, data.frame(Days = c(4.5, 0), Subject = c("372", "371")))
})


test_that("random slope on a factor", {
  data <- transform(sleepstudy, half = factor(ifelse(Days < 5, "first", "second")))
  fit <- QuietFit(lmer(Reaction ~ half + (half | Subject), data))
  ExpectReproducesTrainingDesign(fit, data)
  # Only one level of the slope factor in newdata.
  ExpectMatchesLme4(fit, data.frame(half = "second", Subject = c("308", "333")))
})


test_that("rank-deficient fixed effects drop the same columns", {
  data <- transform(sleepstudy, twice_days = 2 * Days)
  fit <- QuietFit(lmer(Reaction ~ Days + twice_days + (1 | Subject), data))
  expect_true(length(attr(getME(fit, "X"), "col.dropped")) > 0)
  ExpectReproducesTrainingDesign(fit, data)
  ExpectMatchesLme4(fit, data[c(5, 6), ])
})


test_that("offsets in the formula are evaluated on newdata", {
  data <- transform(sleepstudy, exposure = 1 + Days / 10)
  fit <- lmer(Reaction ~ Days + offset(10 * log(exposure)) + (1 | Subject), data)
  ExpectReproducesTrainingDesign(fit, data)
  design <- ExpectMatchesLme4(fit, data.frame(Days = c(1, 2), exposure = c(2, 3),
                                              Subject = "308"))
  AssertNearlyEqual(design$offset, 10 * log(c(2, 3)), tol = 1e-12)
})


test_that("an offset passed with offset= is an error", {
  fit <- lmer(Reaction ~ Days + (1 | Subject), sleepstudy,
              offset = rep(1, nrow(sleepstudy)))
  expect_error(get_lmer_design_matrices(fit, sleepstudy[1:2, ]), "offset")
})


test_that("weights and REML do not affect the design", {
  set.seed(1)
  weights <- runif(nrow(sleepstudy), 0.5, 2)
  fit <- lmer(Reaction ~ Days + (Days | Subject), sleepstudy,
              weights = weights, REML = TRUE)
  ExpectReproducesTrainingDesign(fit, sleepstudy)
})


test_that("unseen grouping levels are an error unless allowed", {
  fit <- lmer(Reaction ~ Days + (Days | Subject), sleepstudy)
  newdata <- data.frame(Days = c(1, 2, 3), Subject = c("308", "999", "999"))
  expect_error(get_lmer_design_matrices(fit, newdata), "999")
  design <- ExpectMatchesLme4(fit, newdata, allow_new_levels = TRUE)
  expect_equal(Matrix::colSums(abs(design$random_design_t))[2:3], c(0, 0))
})


test_that("unseen levels in only one of two crossed factors", {
  fit <- lmer(diameter ~ 1 + (1 | plate) + (1 | sample), Penicillin)
  newdata <- data.frame(plate = c("a", "new_plate"), sample = c("A", "B"))
  ExpectMatchesLme4(fit, newdata, allow_new_levels = TRUE)
})


test_that("unseen fixed-effect factor levels are an error", {
  data <- transform(sleepstudy, half = factor(ifelse(Days < 5, "first", "second")))
  fit <- lmer(Reaction ~ half + (1 | Subject), data)
  expect_error(get_lmer_design_matrices(
    fit, data.frame(half = "third", Subject = "308")))
})


test_that("missing values and missing variables are errors", {
  fit <- lmer(Reaction ~ Days + (1 | Subject), sleepstudy)
  expect_error(get_lmer_design_matrices(fit, data.frame(Days = NA, Subject = "308")),
               "missing values")
  expect_error(get_lmer_design_matrices(fit, data.frame(Days = 1, Subject = NA)),
               "missing values")
  expect_error(get_lmer_design_matrices(fit, data.frame(Days = 1)), "missing variables")
  expect_error(get_lmer_design_matrices(fit, sleepstudy[0, ]), "at least one row")
  expect_error(get_lmer_design_matrices(lm(Reaction ~ Days, sleepstudy), sleepstudy),
               "merMod")
})


test_that("the built-in prediction check passes", {
  fit <- lmer(Reaction ~ Days + (Days | Subject), sleepstudy)
  expect_silent(get_lmer_design_matrices(fit, sleepstudy[1:3, ], check_predictions = TRUE))
})


test_that("glmer fits work the same way", {
  fit <- glmer(TICKS ~ YEAR + scale(HEIGHT) + (1 | BROOD) + (1 | LOCATION),
               family = poisson, data = grouseticks)
  ExpectReproducesTrainingDesign(fit, grouseticks)
  newdata <- transform(grouseticks[c(5, 40, 200), ], HEIGHT = HEIGHT + 20)
  ExpectMatchesLme4(fit, newdata)
})
