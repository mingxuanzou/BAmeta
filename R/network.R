# Generalized least squares in the sum-zero subspace. Whitening trial by
# trial avoids a dense m by m weight matrix when the network is large.
.bama_gls <- function(dat, tau2 = 0) {
  X <- dat$C
  y <- dat$y
  for (j in seq_along(dat$groups)) {
    i <- dat$groups[[j]]
    C <- dat$C[i, , drop = FALSE]
    V <- dat$V[[j]] + (tau2 / 2) * tcrossprod(C)
    L <- t(chol(V))
    X[i, ] <- forwardsolve(L, C)
    y[i] <- forwardsolve(L, y[i])
  }
  H <- stats::contr.helmert(ncol(X))
  H <- sweep(H, 2L, sqrt(colSums(H^2)), "/")
  design <- qr(X %*% H, tol = 1e-10)
  if (design$rank != ncol(H))
    stop("The treatment network must be connected with design rank K - 1.",
         call. = FALSE)
  U <- qr.Q(design)
  A <- H[, design$pivot, drop = FALSE] %*% backsolve(qr.R(design), diag(ncol(H)))
  rownames(A) <- colnames(X)
  mu <- drop(A %*% crossprod(U, y))
  Sigma <- tcrossprod(A)
  if (any(!is.finite(c(mu, Sigma))))
    stop("Unstable network fit. Rescale the estimates and covariance.", call. = FALSE)
  list(mu = mu, Sigma = Sigma, X = X, U = U, y = y)
}

.bama_network_tail <- function(stat, df, multiplier, b) {
  if (!df) return(rep(NA_real_, length(b)))
  vapply((sqrt(multiplier) * b)^2, function(ncp)
    .bama_q_tail(stat, df, ncp), numeric(1))
}

#' Bias-aware network meta-analysis of two-arm and multi-arm trials
#' @export
bama_network <- function(estimate, first = NULL, second = NULL, se = NULL,
                         variance = NULL, study = NULL, C = NULL,
                         covariance = NULL, target = NULL, level = 0.95,
                         null = 0, q_method = c("auto", "exact", "conservative"),
                         exact_max = 16L) {
  call <- match.call()
  q_method <- match.arg(q_method)
  level <- .bama_numeric(level, "level", 1L)
  if (level <= 0.5 || level >= 1)
    stop("level must be strictly between 0.5 and 1.", call. = FALSE)
  alpha <- 1 - level
  dat <- .bama_network_input(estimate, first, second, se, variance, study,
                             C, covariance)
  J <- length(dat$groups)
  m <- length(dat$y)
  K <- ncol(dat$C)
  p <- K - 1L
  df <- m - p
  fit <- .bama_gls(dat)
  X <- fit$X
  U <- fit$U
  fitted <- drop(dat$C %*% fit$mu)
  score <- crossprod(U, fit$y)
  Q <- if (df) sum((fit$y - U %*% score)^2) else 0
  T_FE <- sum(score^2)
  if (any(!is.finite(c(Q, T_FE))))
    stop("Nonfinite network test statistic. Check the input scale.", call. = FALSE)
  bounds <- .bama_network_bounds(U, dat$groups, q_method, exact_max)
  if (df && bounds$q <= 0)
    stop("Insufficient numerical precision for the Q noncentrality.", call. = FALSE)

  # In whitened coordinates R_j = X_j X_j' / 2. Accumulate the REMA
  # moment denominator and the correction to the FEMA covariance by trial.
  trace_WR <- sum(X^2) / 2
  denom <- 0
  extra <- matrix(0, K, K)
  for (i in dat$groups) {
    Xi <- X[i, , drop = FALSE]
    Ui <- U[i, , drop = FALSE]
    denom <- denom + (sum(Xi^2) - sum(crossprod(Ui, Xi)^2)) / 2
    extra <- extra + crossprod(crossprod(Xi) %*% fit$Sigma) / 2
  }
  if (df && (!is.finite(denom) || denom <= 0))
    stop("The heterogeneity moment equation is numerically singular.", call. = FALSE)
  tau2 <- if (df) max(0, Q - df) / denom else NA_real_
  re <- if (df) .bama_gls(dat, tau2) else
    list(mu = fit$mu * NA_real_, Sigma = fit$Sigma * NA_real_)
  scale <- sqrt(bounds$upper / trace_WR)
  lower <- if (df) .bama_ncp_threshold(Q, df, bounds$q, alpha) else NA_real_
  global_b <- .bama_ncp_threshold(T_FE, p, bounds$global, alpha)
  global <- list(statistic = T_FE, df = p, method = bounds$method,
                 ncp = bounds$global, p = .bama_q_tail(T_FE, p, 0),
                 b_significance = global_b,
                 approx_significance = sqrt(T_FE / bounds$global),
                 optimistic_p_value = if (df)
                   .bama_network_tail(T_FE, p, bounds$global, lower) else NA_real_)
  network <- list(
    call = call, J = J, K = K, m = m, level = level, study = dat$study,
    treatments = colnames(dat$C), estimate = dat$y, C = dat$C,
    covariance = dat$V, groups = dat$groups, fitted = fitted,
    fe = list(mu = fit$mu, Sigma = fit$Sigma),
    re = list(mu = re$mu, Sigma = re$Sigma, tau2 = tau2),
    fe_dagger = list(mu = fit$mu, Sigma = fit$Sigma + tau2 * extra),
    Q = Q, Q_df = df, Q_p = if (df) .bama_q_tail(Q, df, 0) else NA_real_,
    q = list(method = bounds$method, requested_method = q_method,
             exact_max = exact_max, ncp = if (df) bounds$q else NA_real_,
             upper = bounds$upper), global = global,
    thresholds = list(b_compatibility = lower, approx_compatibility = sqrt(tau2) / scale,
                      q_method = bounds$method, optimistic_valid = FALSE,
                      global = global)
  )
  class(network) <- "bama_network_fit"
  bama_contrast(network, target, null)
}

.bama_check_network <- function(object) {
  if (!inherits(object, "bama_network_fit"))
    stop("object must be a fit returned by bama_network().", call. = FALSE)
}

#' Change the reported target contrasts without refitting the network
#' @export
bama_contrast <- function(object, target, null = object$null) {
  .bama_check_network(object)
  null <- .bama_numeric(null, "null", 1L)
  D <- .bama_targets(target, object$treatments)
  object$target <- D
  object$null <- null
  for (nm in c("fe", "re", "fe_dagger")) {
    f <- object[[nm]]
    estimate <- stats::setNames(as.vector(D %*% f$mu), rownames(D))
    if (nm == "fe_dagger" && !object$Q_df) estimate[] <- NA_real_
    se <- sqrt(rowSums((D %*% f$Sigma) * D))
    wald <- .bama_wald(estimate, se, null, object$level)
    f[names(wald)] <- wald
    object[[nm]] <- f
  }
  # a_j = V_j^{-1} C_j Sigma_FE d. The jth contribution is the norm
  # of a_j in the covariance of the fitted contrasts from that trial.
  S <- object$fe$Sigma
  numerator <- numeric(nrow(D))
  for (j in seq_along(object$groups)) {
    i <- object$groups[[j]]
    Cj <- object$C[i, , drop = FALSE]
    A <- solve(object$covariance[[j]], Cj %*% S %*% t(D))
    Gamma <- Cj %*% S %*% t(Cj)
    numerator <- numerator + sqrt(colSums((chol(Gamma) %*% A)^2))
  }
  kappa <- numerator / (sqrt(object$K - 1L) * object$fe$se)
  if (any(!is.finite(kappa) | kappa <= 0) || any(!is.finite(object$fe$t)))
    stop("Unstable target contrast. Check the coefficient scale.", call. = FALSE)
  object$kappa <- kappa
  t_abs <- abs(object$fe$t)
  h <- object$thresholds
  h$b_significance <- vapply(t_abs, .bama_significance_threshold, numeric(1),
                             J = object$J, alpha = 1 - object$level) / kappa
  h$approx_significance <- t_abs / (sqrt(object$J) * kappa)
  h$compatible_significant <- h$b_compatibility < h$b_significance
  if (object$Q_df) {
    opt <- bama_ci(object, h$b_compatibility)
    h$optimistic_lower <- stats::setNames(opt$lower, rownames(D))
    h$optimistic_upper <- stats::setNames(opt$upper, rownames(D))
    h$optimistic_p_value <- bama_pvalue(object, h$b_compatibility)[1L, ]
  } else {
    h$optimistic_lower <- h$optimistic_upper <- h$optimistic_p_value <- kappa * NA_real_
  }
  object$thresholds <- h
  object
}

#' Worst-case network p-value for the global null of equal effects
#' @export
bama_global_pvalue <- function(object, b) {
  .bama_check_network(object)
  g <- object$global
  .bama_network_tail(g$statistic, g$df, g$ncp, .bama_bias(b))
}
