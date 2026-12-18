## Marginal effects and their labels when cat_columns expands a factor.
## Based on tests contributed by gaurav (GitHub: soodoku).

.cat_data <- function(n = 150, seed = 77L) {
  set.seed(seed)
  g <- factor(sample(c("a", "b", "c"), n, TRUE))
  t <- rbinom(n, 1, 0.5)
  x1 <- rnorm(n)
  y <- 2.1 * t + 0.5 * x1 + c(a = 0, b = 1, c = -1)[as.character(g)] +
    rnorm(n, sd = 0.3)
  data.frame(y = y, g = g, t = t, x1 = x1)
}

.fit <- function(X, y, cat_columns, ...)
  krls(X = X, y = y, cat_columns = cat_columns, print.level = 0, ...)

.flagged <- function(fit)
  colnames(fit$avgderivatives)[as.logical(fit$binaryindicator)]

## First difference of raw column j computed directly from predict().
.manual_fd <- function(fit, j, hi, lo) {
  X1 <- X0 <- fit$X
  X1[, j] <- hi
  X0[, j] <- lo
  as.numeric(predict(fit, X1)$fit - predict(fit, X0)$fit)
}

test_that("a binary predictor's first difference is stored under its name", {
  d <- .cat_data()
  for (cols in list(c("g", "x1", "t"), c("t", "g", "x1"), c("x1", "t", "g"))) {
    for (approx in c("none", "nystrom")) {
      fit <- .fit(d[cols], d$y, "g", approx = approx,
                  nystrom_m = if (approx == "nystrom") 60,
                  landmark_seed = 1)
      fd <- .manual_fd(fit, "t", 1, 0)
      expect_identical(.flagged(fit), "t")
      expect_equal(as.numeric(fit$derivatives[, "t"]), fd, tolerance = 1e-8)
      expect_equal(fit$avgderivatives[1, "t"], mean(fd), tolerance = 1e-8,
                   ignore_attr = TRUE)
      expect_equal(fit$avgderivatives[1, "t"], 2.1, tolerance = 0.1,
                   ignore_attr = TRUE)
    }
  }
})

test_that("effects do not depend on the column order of X", {
  d <- .cat_data()
  a <- .fit(d[c("g", "t", "x1")], d$y, "g", sigma = 3, lambda = 0.5)
  b <- .fit(d[c("t", "x1", "g")], d$y, "g", sigma = 3, lambda = 0.5)
  cols <- colnames(a$avgderivatives)
  expect_setequal(cols, colnames(b$avgderivatives))
  for (f in c("derivatives", "avgderivatives", "var.avgderivatives",
              "binaryindicator"))
    expect_equal(a[[f]][, cols], b[[f]][, cols], tolerance = 1e-8, info = f)
})

test_that("unnamed matrices with numeric cat_columns work", {
  d <- .cat_data()
  M <- unname(cbind(as.numeric(d$g), d$x1, d$t))
  fit <- .fit(M, d$y, 1L)
  # continuous columns come first in the processed design: x1, t, g1, g2, g3
  expect_identical(which(as.logical(fit$binaryindicator)), 2L)
  expect_equal(as.numeric(fit$derivatives[, 2]), .manual_fd(fit, 3, 1, 0),
               tolerance = 1e-8)
})

test_that("several factors plus a binary predictor work", {
  d <- .cat_data()
  set.seed(5)
  d$g2 <- factor(sample(c("p", "q", "r"), nrow(d), TRUE))
  fit <- .fit(d[c("g", "g2", "t")], d$y, c("g", "g2"))
  expect_identical(.flagged(fit), "t")
  expect_equal(as.numeric(fit$derivatives[, "t"]), .manual_fd(fit, "t", 1, 0),
               tolerance = 1e-8)
})

test_that("two-level variables in cat_columns get signed first differences", {
  d <- .cat_data()
  d$s <- factor(ifelse(d$t == 1, "yes", "no"), levels = c("no", "yes"))
  d$u <- factor(d$s, levels = c("no", "maybe", "yes"))   # unused level
  d$l <- d$t == 1
  d$ch <- as.character(d$s)
  check <- function(v, lo, hi, lo_col, hi_col) {
    fit <- .fit(d[c("x1", v)], d$y, v)
    fd  <- .manual_fd(fit, v, hi, lo)
    expect_setequal(.flagged(fit), c(lo_col, hi_col))
    expect_equal(as.numeric(fit$derivatives[, hi_col]), fd, tolerance = 1e-8)
    expect_equal(as.numeric(fit$derivatives[, lo_col]), -fd, tolerance = 1e-8)
    expect_gt(fit$avgderivatives[1, hi_col], 1)
    expect_equal(fit$var.avgderivatives[1, lo_col],
                 fit$var.avgderivatives[1, hi_col], ignore_attr = TRUE)
  }
  check("t",  0, 1, "t0", "t1")
  check("s",  "no", "yes", "sno", "syes")
  check("u",  "no", "yes", "uno", "uyes")
  check("l",  FALSE, TRUE, "lFALSE", "lTRUE")
  check("ch", "no", "yes", "chno", "chyes")
})

test_that("first differences without vcov give point estimates only", {
  d <- .cat_data()
  fit <- .fit(d[c("g", "t")], d$y, "g", approx = "nystrom", nystrom_m = 50,
              landmark_seed = 1, vcov = FALSE)
  expect_identical(.flagged(fit), "t")
  expect_null(fit$var.avgderivatives)
})

test_that("a fit with no categorical columns is unaffected", {
  d <- .cat_data()
  fit <- .fit(as.matrix(d[c("x1", "t")]), d$y, integer(0))
  expect_identical(.flagged(fit), "t")
  expect_equal(as.numeric(fit$derivatives[, "t"]), .manual_fd(fit, "t", 1, 0),
               tolerance = 1e-8)
})

test_that("tidy, augment, summary and the plots label expanded columns", {
  d <- .cat_data()
  # A level that is not a syntactic name; 2 raw columns but 4 processed, the
  # case in which tidy() used to recycle the wrong names silently.
  levels(d$g)[1] <- "New York"
  fit <- .fit(d[c("g", "t")], d$y, "g")
  cols <- c("t", "gNew York", "gb", "gc")
  expect_identical(colnames(fit$avgderivatives), cols)

  td <- tidy.krls(fit)
  expect_identical(td$term, cols)
  expect_identical(td$binary, c(TRUE, FALSE, FALSE, FALSE))
  expect_equal(td$estimate, as.numeric(fit$avgderivatives))

  au <- augment.krls(fit)
  expect_true(all(paste0(".dy_d_", cols) %in% names(au)))

  out <- capture.output(s <- summary(fit))
  expect_identical(rownames(s$coefficients), c("t*", cols[-1]))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_error(plot(fit, ask = FALSE))
  expect_no_error(plot(fit, ask = FALSE, setx = "median"))
  expect_error(plot(fit, ask = FALSE, setx = c(1, 0)), "non-numeric")
  skip_if_not_installed("ggplot2")
  p <- ggplot2::ggplot_build(autoplot.krls(fit))
  expect_setequal(as.character(p$layout$layout$term), cols)
})

test_that("tidy and autoplot work for X without column names", {
  d <- .cat_data()
  fit <- .fit(unname(as.matrix(d[c("x1", "t")])), d$y, integer(0))
  expect_identical(tidy.krls(fit)$term, colnames(fit$avgderivatives))
  skip_if_not_installed("ggplot2")
  expect_no_error(ggplot2::ggplot_build(autoplot.krls(fit)))
})

test_that("a binary-only contrast has the variance of the shrunk difference in means", {
  d <- rep(0:1, each = 12)
  y <- d + rep(c(-1, 1), 12)
  for (a in c("none", "nystrom")) {
    fit <- krls(cbind(d = d), y, cat_columns = integer(), approx = a,
                landmarks = c(1, 13), lambda = .4, sigma = 2, print.level = 0)
    # The raw means differ by one. The fitted difference scales both
    # the estimate and its standard error by the same shrinkage factor.
    shrink <- as.numeric(fit$avgderivatives)
    sigma2 <- mean((y - fit$fitted)^2)
    expect_equal(as.numeric(fit$var.avgderivatives),
                 shrink^2 * sigma2 * (1 / 12 + 1 / 12))
  }
})

test_that("projected first differences agree with the joint prediction covariance", {
  d <- .cat_data(n = 40)
  X <- d[c("g", "t", "x1")]
  for (a in c("none", "nystrom")) {
    f <- .fit(X, 7 * d$y + 10, c("g", "t"), approx = a, nystrom_m = 12,
              landmark_seed = 7, sigma = 2, lambda = .3)
    p <- predict(f, rbind(transform(X, t = 1), transform(X, t = 0)), se.fit = TRUE)
    h <- rep(c(1, -1) / nrow(X), each = nrow(X))
    v <- as.numeric(t(h) %*% p$vcov.fit %*% h)
    expect_equal(as.numeric(f$var.avgderivatives[f$binaryindicator]), c(v, v))
  }
})
