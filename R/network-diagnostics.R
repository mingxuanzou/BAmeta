# Standardize either the entire trial in its fitted covariance or each
# reported contrast. Only the former is invariant to a change of basis.
.bama_network_diagnostics <- function(object, unit) {
  results <- lapply(seq_along(object$groups), function(j) {
    i <- object$groups[[j]]
    C <- object$C[i, , drop = FALSE]
    V <- object$covariance[[j]]
    G <- C %*% object$fe$Sigma %*% t(C)
    r <- object$estimate[i] - object$fitted[i]
    L <- t(chol(V))
    B <- forwardsolve(L, t(chol(G)))
    H <- tcrossprod(B)
    n <- length(i)
    # Delete all rows of this study together. An eigenvalue of 1 means
    # that deleting this study would disconnect the treatment network.
    gap <- diag(n) - H
    ok <- min(eigen(gap, symmetric = TRUE, only.values = TRUE)$values) > 1e-10
    shift <- if (ok) {
      r - drop(L %*% solve(gap, forwardsolve(L, r)))
    } else rep(NA_real_, n)
    s <- sqrt(object$J / (object$K - 1L))
    if (unit == "contrast") {
      scale <- s * sqrt(diag(G))
      return(data.frame(
        row = i, study = object$study[i], estimate = object$estimate[i],
        se = sqrt(diag(V)), fitted = object$fitted[i], residual = r,
        scale = scale, b_j = abs(r) / scale,
        leave_one_out_estimate = object$fitted[i] + shift,
        leave_one_out_shift = shift, standardized_shift = abs(shift) / scale,
        deletion_estimable = ok, row.names = NULL))
    }
    norm_G <- function(x) sqrt(sum(forwardsolve(t(chol(G)), x)^2)) / s
    data.frame(study = object$study[i[1L]], contrasts = n, b_j = norm_G(r),
               standardized_shift = if (ok) norm_G(shift) else NA_real_,
               deletion_estimable = ok, row.names = NULL)
  })
  out <- do.call(rbind, results)
  if (unit == "contrast") out <- out[order(out$row), , drop = FALSE]
  rownames(out) <- NULL
  out
}
