fdskrls <-
  function(object,...){
    n <- nrow(object$X)

    # SEs are only available when vcov was computed. If unavailable
    # (for example vcov=FALSE), still return FD point estimates.
    has_se <- !is.null(object$vcov.c)

    # One entry per first difference: the counterfactual is set on a raw
    # column of object$X, and the result is stored in one or more columns
    # of the processed design (see .fd_contrasts()).
    contrasts <- .fd_contrasts(object)

    # With no binary vars in X, derivs are returned as is.
    for (ct in contrasts) {
      X1 <- X0 <- object$X
      X1[, ct$raw] <- ct$hi
      X0[, ct$raw] <- ct$lo
      Xall <- rbind(X1, X0)
      # contrast vector
      h    <- matrix(rep(c(1/n,-(1/n)),each=n),ncol=1)
      # fitted values
      pout <- predict(object,newdata=Xall,se.fit = FALSE)
      # FD estimates
      est   <- as.vector(t(h)%*%pout$fit)
      diffs <- pout$fit[1:n]-pout$fit[(n+1):(2*n)]

      # sub in first differences
      object$derivatives[,ct$proc]     <- outer(diffs, ct$sign)
      object$avgderivatives[,ct$proc]  <- est * ct$sign
      if (has_se && !is.null(object$var.avgderivatives)) {
        # Project the contrast before forming its variance to avoid the
        # 2n by 2n prediction covariance. vcov.c is already in outcome units.
        g <- crossprod(pout$newdataK, h)
        object$var.avgderivatives[,ct$proc] <-
          as.numeric(crossprod(g, object$vcov.c %*% g))
      }
      object$binaryindicator[,ct$proc] <- TRUE
    }

   return(invisible(object))

}

## Raw column j of X as a plain vector (X may be a matrix or data frame).
.raw_col <- function(X, j) if (is.data.frame(X)) X[[j]] else X[, j]

## .fd_contrasts(): which first differences to compute, and where they go.
##
## Two column spaces are involved. Counterfactual data are built from
## object$X, the raw input. The derivative matrices and binaryindicator
## follow the processed (kernel) design, which puts the continuous columns
## first and expands each cat_columns entry to one dummy per level.
## prep$col_origin gives the raw column behind each processed column.
##
## Returns a list with one element per binary raw column:
##   raw   column of object$X to switch
##   lo,hi the two values it is switched between
##   proc  processed column(s) the result belongs to
##   sign  +1 / -1 for each entry of proc
##
## A binary variable named in cat_columns has two dummies. Switching one
## from 0 to 1 switches the other from 1 to 0, so both get the same first
## difference with opposite signs. Factors with three or more levels have
## no single counterfactual and keep their kernel derivatives.
.fd_contrasts <- function(object) {
  X      <- object$X
  prep   <- object$prep
  origin <- if (is.null(prep)) seq_len(ncol(X)) else prep$col_origin
  out    <- list()
  for (j in seq_len(ncol(X))) {
    col <- .raw_col(X, j)
    if (length(unique(col)) != 2) next
    proc <- which(origin == j)
    if (j %in% prep$cat_idx) {
      # Dummies follow the level order; skip levels that never occur.
      lev  <- prep$cat_levels[[match(j, prep$cat_idx)]]
      at   <- match(lev, as.character(col))
      seen <- which(!is.na(at))
      out[[length(out) + 1L]] <- list(raw = j,
                                      lo = col[at[seen[1]]],
                                      hi = col[at[seen[2]]],
                                      proc = proc[seen], sign = c(-1, 1))
    } else {
      out[[length(out) + 1L]] <- list(raw = j, lo = min(col), hi = max(col),
                                      proc = proc, sign = 1)
    }
  }
  out
}
