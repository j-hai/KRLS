test_that("predict() reproduces fitted values when newdata = X", {
  d <- make_linear_data()
  fit <- krls(X = d$X, y = d$y, derivative = FALSE, vcov = FALSE,
              print.level = 0)
  pr <- predict(fit, newdata = d$X, se.fit = FALSE)
  expect_equal(as.numeric(pr$fit), as.numeric(fit$fitted), tolerance = 1e-8)
})

test_that("predict() returns a fit + se.fit when se.fit = TRUE", {
  d <- make_linear_data()
  fit <- krls(X = d$X, y = d$y, print.level = 0)
  pr <- predict(fit, newdata = d$X, se.fit = TRUE)
  expect_named(pr, c("fit", "se.fit", "vcov.fit", "newdata", "newdataK"))
  expect_equal(length(pr$fit), nrow(d$X))
  expect_equal(length(pr$se.fit), nrow(d$X))
  expect_true(all(pr$se.fit >= 0))
})

test_that("predict() rejects ncol mismatch", {
  d <- make_linear_data()
  fit <- krls(X = d$X, y = d$y, derivative = FALSE, vcov = FALSE,
              print.level = 0)
  expect_error(predict(fit, newdata = d$X[, 1, drop = FALSE]),
               "ncol")
})

test_that("predict() rejects non-krls input (clean error, not warning)", {
  expect_error(predict.krls(list(a = 1)),
               "krls")
})

test_that("predict() rejects se.fit = TRUE on a fit without vcov", {
  d <- make_linear_data()
  fit <- krls(X = d$X, y = d$y, derivative = FALSE, vcov = FALSE,
              print.level = 0)
  expect_error(predict(fit, newdata = d$X, se.fit = TRUE),
               "vcov")
})

test_that("predict() uses the kernel the model was fit with", {
  d <- make_nonlinear_data()
  for (kern in c("gaussian", "linear", "poly2", "poly3", "poly4")) {
    fit <- krls(X = d$X, y = d$y, whichkernel = kern, lambda = 1,
                derivative = FALSE, approx = "none", print.level = 0)
    expect_equal(fit$whichkernel, kern)
    pr <- predict(fit, newdata = d$X, se.fit = TRUE)
    expect_equal(as.numeric(pr$fit), as.numeric(fit$fitted),
                 tolerance = 1e-8, info = kern)
    expect_equal(pr$vcov.fit, fit$vcov.fitted, tolerance = 1e-8,
                 ignore_attr = TRUE, info = kern)
  }
})

test_that("out-of-sample linear-kernel predictions are linear in X", {
  d <- make_linear_data()
  fit <- krls(X = d$X, y = d$y, whichkernel = "linear", lambda = 1,
              derivative = FALSE, vcov = FALSE, print.level = 0)
  f <- function(x1) {
    as.numeric(predict(fit, newdata = cbind(x1 = x1, x2 = 1))$fit)
  }
  # Equal steps in x1, including far outside the training range, give
  # equal steps in the prediction.
  steps <- diff(f(c(-10, 0, 10, 20)))
  expect_equal(steps, rep(steps[1], 3), tolerance = 1e-8)
  expect_gt(steps[1], 0)
  # Single-row newdata keeps its shape.
  expect_equal(dim(predict(fit, newdata = d$X[1, , drop = FALSE])$newdataK),
               c(1L, nrow(d$X)))
})

test_that("predict() recovers the kernel of fits saved before 1.7-2", {
  d <- make_nonlinear_data()
  for (kern in c("gaussian", "linear", "poly2", "poly3", "poly4")) {
    fit <- krls(X = d$X, y = d$y, whichkernel = kern, lambda = 1,
                derivative = FALSE, vcov = FALSE, approx = "none",
                print.level = 0)
    old <- fit
    old$whichkernel <- NULL
    expect_equal(as.numeric(predict(old, newdata = d$X)$fit),
                 as.numeric(fit$fitted), tolerance = 1e-8, info = kern)
    # Fits from before 1.7-0 have no preprocessing metadata either.
    old$prep <- old$X_proc <- NULL
    expect_equal(as.numeric(predict(old, newdata = d$X)$fit),
                 as.numeric(fit$fitted), tolerance = 1e-8, info = kern)
  }
  old$K <- old$K + 1
  expect_error(predict(old, newdata = d$X), "refit")
})

test_that("Nystrom predictions rescale distances over observed dimensions", {
  set.seed(4)
  X <- matrix(rnorm(90), 30)
  f <- krls(X, rnorm(30), approx = "nystrom", landmarks = 1:8,
            sigma = 2, lambda = .5, print.level = 0)
  Q <- X[1:3, ]
  Q[1, 2] <- NA
  Q[2, ] <- NA
  p <- predict(f, Q, se.fit = TRUE)

  # dist() applies the documented adjustment for missing coordinates.
  Z <- scale(X)
  Z[1, 2] <- NA
  distances <- as.matrix(dist(rbind(Z[1, ], scale(X)[1:8, ])))[1, -1]
  expect_equal(as.numeric(p$newdataK[1, ]), unname(exp(-distances^2 / 2)))
  expect_true(is.finite(p$fit[1]) && is.finite(p$se.fit[1]))
  expect_true(is.na(p$fit[2]) && is.na(p$se.fit[2]))
  expect_equal(as.numeric(p$fit[3]), as.numeric(f$fitted[3]))
})
