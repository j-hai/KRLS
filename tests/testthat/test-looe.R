# Leave-one-out residuals in outcome units from explicit refits, holding
# lambda, sigma and the full-sample standardization fixed.
.explicit_loo <- function(K, y, lambda) {
  z <- as.numeric(scale(y))
  vapply(seq_along(z), function(i) {
    a <- solve(K[-i, -i] + lambda * diag(length(z) - 1), z[-i])
    z[i] - sum(K[i, -i] * a)
  }, numeric(1)) * sd(y)
}

test_that("Looe and glance() match explicit leave-one-out refits (exact)", {
  d <- make_nonlinear_data()
  y <- 7 * d$y + 100   # sd(y) well away from 1
  for (kern in c("gaussian", "poly2")) {
    fit <- krls(X = d$X, y = y, whichkernel = kern, lambda = 0.5,
                derivative = FALSE, vcov = FALSE, approx = "none",
                print.level = 0)
    r <- .explicit_loo(fit$K, y, fit$lambda)
    expect_equal(as.numeric(fit$Looe), sum(r^2), tolerance = 1e-8)
    expect_equal(glance.krls(fit)$loo_mse, mean(r^2), tolerance = 1e-8)
  }
})

test_that("Looe and glance() match explicit leave-one-out refits (Nystrom)", {
  d <- make_nonlinear_data()
  y <- 7 * d$y + 100
  fit <- krls(X = d$X, y = y, approx = "nystrom", nystrom_m = 20,
              landmark_seed = 1, lambda = 0.5, derivative = FALSE,
              vcov = FALSE, print.level = 0)
  # Low-rank kernel implied by the stored landmarks.
  C <- .gauss_cross_kernel(fit$X_proc, fit$landmarks, fit$sigma)
  Phi <- sweep(C %*% fit$W_eigen$vectors, 2, fit$Dinvsqrt, `*`)
  r <- .explicit_loo(tcrossprod(Phi), y, fit$lambda)
  expect_equal(as.numeric(fit$Looe), sum(r^2), tolerance = 1e-6)
  expect_equal(glance.krls(fit)$loo_mse, mean(r^2), tolerance = 1e-6)
})

test_that("Looe scales with the square of the outcome units", {
  d <- make_nonlinear_data()
  f <- function(y) {
    krls(X = d$X, y = y, lambda = 0.5, derivative = FALSE, vcov = FALSE,
         print.level = 0)$Looe
  }
  expect_equal(as.numeric(f(10 * d$y)), 100 * as.numeric(f(d$y)),
               tolerance = 1e-8)
})

test_that("glance() corrects the scale of fits saved before 1.7-2", {
  d <- make_nonlinear_data()
  fit <- krls(X = d$X, y = 7 * d$y, print.level = 0)
  old <- fit
  old$whichkernel <- NULL
  old$Looe <- fit$Looe / sd(7 * d$y)
  expect_equal(glance.krls(old)$loo_mse, glance.krls(fit)$loo_mse,
               tolerance = 1e-10)
})

test_that("truncated LOO and the lambda search use the retained kernel", {
  set.seed(77)
  X <- matrix(rnorm(48), 24)
  y <- sin(2 * X[, 1]) + X[, 2] + rnorm(24, sd = .3)
  fit <- function(cutoff, ...) {
    krls(X, y, sigma = 2, eigtrunc = cutoff, print.level = 0, ...)
  }

  for (cutoff in c(.1, .5)) {
    f <- fit(cutoff, lambda = .4)
    e <- eigen(f$K, symmetric = TRUE)
    keep <- e$values >= cutoff * max(e$values)
    Z <- sweep(e$vectors[, keep, drop = FALSE], 2, sqrt(e$values[keep]), "*")
    K <- tcrossprod(Z)
    expect_equal(as.numeric(f$Looe), sum(.explicit_loo(K, y, .4)^2))
    if (cutoff == .1) {
      loss <- function(lambda) sum(.explicit_loo(K, y, lambda)^2)
      best <- optimize(loss, c(.01, 5))
      auto <- fit(cutoff, L = .01, U = 5, tol = 1e-8)
      expect_equal(loss(auto$lambda), best$objective)
    }
  }
})
