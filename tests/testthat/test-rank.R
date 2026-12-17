test_that("a rank-one smoother has less than one effective degree of freedom", {
  d <- make_nonlinear_data()
  f <- krls(d$X, d$y, sigma = 2, lambda = .4, eigtrunc = 1, cat_columns = integer(), print.level = 0)
  # A rank-one smoother has one nonzero eigenvalue, its shrinkage factor.
  v <- max(eigen(f$K, symmetric = TRUE, only.values = TRUE)$values)
  expect_equal(glance.krls(f)$eff_df, v / (v + .4))
})
