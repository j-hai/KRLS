solveforc <- function(y = NULL, Eigenobject = NULL, lambda = NULL, eigtrunc = NULL) {

  nn <- nrow(y)

  if (is.null(eigtrunc)) {
    Ginv <- tcrossprod(multdiag(X = Eigenobject$vectors,
                                d = 1 / (Eigenobject$values + lambda)),
                       Eigenobject$vectors)
  } else {
    # eigentruncation: keep only eigenvectors at least 'eigtrunc' times as large as the largest.
    lastkeeper <- max(which(Eigenobject$values >= eigtrunc * Eigenobject$values[1]))
    # We need at least one.
    lastkeeper <- max(1, lastkeeper)

    Ginv <- tcrossprod(multdiag(X = Eigenobject$vectors[, 1:lastkeeper, drop = FALSE],
                                d = 1 / (Eigenobject$values[1:lastkeeper] + lambda)),
                       Eigenobject$vectors[, 1:lastkeeper, drop = FALSE])
  }

  coeffs <- tcrossprod(Ginv, t(y))
  if (is.null(eigtrunc) || lastkeeper == length(Eigenobject$values)) {
    Le <- crossprod(coeffs / diag(Ginv))
  } else {
    # The projected inverse omits the residual in the discarded space.
    # Use the retained smoother's residuals and diagonal instead.
    keep <- seq_len(lastkeeper)
    V <- Eigenobject$vectors[, keep, drop = FALSE]
    d <- Eigenobject$values[keep]
    w <- d / (d + lambda)
    fitted <- V %*% (w * crossprod(V, y))
    leverage <- (V^2) %*% w
    Le <- crossprod((y - fitted) / (1 - leverage))
  }

  list(coeffs = coeffs, Le = Le)
}


