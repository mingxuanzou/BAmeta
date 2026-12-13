# For each row h of H, maximize z'Az + 2h'z over the unit ball.
# The scalar dual is t + h'(tI-A)^(-1)h. Minimize it for t >= max eig(A).
# Work in t - max eig(A), with a strictly positive upper bracket even in
# the hard case where h is orthogonal to the top eigenspace.
.bama_ball_max <- function(A, H) {
  e <- eigen((A + t(A)) / 2, symmetric = TRUE)
  top <- max(0, e$values[1L])
  gap <- top - e$values
  h <- H %*% e$vectors
  lo <- numeric(nrow(h))
  hi <- pmax(sqrt(rowSums(h^2)), .Machine$double.eps)
  for (iter in seq_len(55L)) {
    mid <- (lo + hi) / 2
    z <- h / outer(mid, gap, "+")
    small <- rowSums(z^2) > 1
    lo[small] <- mid[small]
    hi[!small] <- mid[!small]
  }
  z <- h / outer(hi, gap, "+")
  upper <- top + hi + rowSums(h * z)
  # Complete a short vector in the leading eigenvector direction.
  z[, 1L] <- ifelse(h[, 1L] < 0, -1, 1) *
    sqrt(pmax(0, 1 - rowSums(z[, -1L, drop = FALSE]^2)))
  attained <- as.vector((z^2) %*% e$values) + 2 * rowSums(h * z)
  if (any(abs(upper - attained) > 1e-8 * (1 + abs(upper))))
    stop("Could not verify the quadratic maximum at this numerical scale.",
         call. = FALSE)
  upper
}

# U has orthonormal columns spanning the whitened design. L_j L_j' is
# the jth diagonal block of UU'. The global objective is ||U'L u||^2.
# The Q objective is ||L u||^2 minus the global objective.
.bama_sign_max <- function(U, groups, L) {
  multi <- which(lengths(groups) > 1L)
  single <- which(lengths(groups) == 1L)
  n <- length(single)
  idx <- unlist(groups[single], use.names = FALSE)
  scales <- vapply(L[single], as.numeric, numeric(1))
  B <- scales * U[idx, , drop = FALSE]
  total <- sum(scales^2)
  if (length(multi)) {
    F <- L[[multi]]
    D <- crossprod(F, U[groups[[multi]], , drop = FALSE])
    A <- tcrossprod(D)
    R <- crossprod(F) - A
  }
  # Opposite sign patterns give identical maxima. Bound memory by batching.
  count <- 2^max(0, n - 1L)
  gmax <- qmax <- 0
  for (start in seq(0, count - 1, by = 4096L)) {
    ids <- start:min(start + 4095, count - 1)
    signs <- matrix(1, length(ids), n)
    if (n > 1L) for (k in 2:n)
      signs[, k] <- 1 - 2 * (floor(ids / 2^(k - 2L)) %% 2)
    projected <- signs %*% B
    g <- rowSums(projected^2)
    q <- total - g
    if (length(multi)) {
      H <- tcrossprod(projected, D)
      g <- g + .bama_ball_max(A, H)
      q <- q + .bama_ball_max(R, -H)
    }
    gmax <- max(gmax, g)
    qmax <- max(qmax, q)
  }
  c(global = gmax, q = qmax)
}

.bama_network_bounds <- function(U, groups, method, exact_max) {
  J <- length(groups)
  p <- ncol(U)
  L <- lapply(groups, function(i) t(chol(tcrossprod(U[i, , drop = FALSE]))))
  # Both projections are contractions. Summing the largest block eigenvalues
  # bounds both objectives, including with several dependent trial blocks.
  bound <- sum(vapply(L, function(F) {
    if (length(F) == 1L) return(F[1L]^2)
    eigen(crossprod(F), symmetric = TRUE, only.values = TRUE)$values[1L]
  }, numeric(1)))
  exact_max <- .bama_numeric(exact_max, "exact_max", 1L)
  if (exact_max < 2 || exact_max > 36 || exact_max != floor(exact_max))
    stop("exact_max must be an integer between 2 and 36.", call. = FALSE)
  # The K = 2 partition is cheaper than full sign enumeration.
  limit <- if (p == 1L) exact_max else min(20L, exact_max)
  feasible <- J <= limit && sum(lengths(groups) > 1L) <= 1L
  if (method == "auto") {
    method <- if (feasible) "exact" else "conservative"
    if (!feasible)
      message("Using conservative network noncentrality bounds for Q and ",
              "the global test (exact trial limit exceeded or multiple multi-arm trials).")
  }
  if (method == "exact" && !feasible)
    stop("Exact network optimization requires at most one multi-arm trial and J <= ",
         limit, " for these settings. Use 'auto' or 'conservative'.", call. = FALSE)
  if (method == "conservative") {
    maxima <- c(global = bound, q = bound)
  } else if (p == 1L) {
    maxima <- c(global = 1, q = .bama_partition(as.vector(U)^2)$kappa)
  } else {
    maxima <- .bama_sign_max(U, groups, L)
  }
  list(method = method, global = J * maxima[["global"]] / p,
       q = J * maxima[["q"]] / p, upper = J * bound / p)
}
