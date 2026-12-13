# One row per reported contrast. Keep correlated rows in a single trial.
.bama_ids <- function(x, n, label) {
  if ((!is.character(x) && !is.factor(x) && !is.numeric(x)) ||
      !is.null(dim(x)) || length(x) != n || anyNA(x) ||
      any(!nzchar(trimws(as.character(x))))) {
    stop(label, " must contain one nonmissing identifier per row.", call. = FALSE)
  }
  unname(as.character(x))
}

.bama_contrast_matrix <- function(x, label) {
  if (!is.matrix(x) || !is.numeric(x) || is.complex(x) ||
      !nrow(x) || ncol(x) < 2L || any(!is.finite(x))) {
    stop(label, " must be a finite numeric contrast matrix.", call. = FALSE)
  }
  scale <- rowSums(abs(x))
  if (any(!is.finite(scale) | scale == 0 | abs(rowSums(x)) > 1e-10 * scale))
    stop(label, " must have nonzero rows summing to zero.", call. = FALSE)
  x
}

.bama_covariance <- function(x, n) {
  if (n == 1L && is.numeric(x) && is.null(dim(x))) x <- as.matrix(x)
  if (!is.matrix(x) || !is.numeric(x) || is.complex(x) ||
      !all(dim(x) == n) || any(!is.finite(x)) ||
      any(diag(x) <= 0) ||
      !isSymmetric(unname(x), tol = 1e-10)) {
    stop("Each sampling covariance must be a finite symmetric matrix of the correct size.",
         call. = FALSE)
  }
  x <- (unname(x) + t(unname(x))) / 2
  if (inherits(try(chol(x), silent = TRUE), "try-error"))
    stop("Sampling covariance must be positive definite.", call. = FALSE)
  x
}

.bama_network_input <- function(estimate, first, second, se, variance, study,
                                C, covariance) {
  if (is.list(estimate)) {
    args <- list(first, second, se, variance, study, C, covariance)
    fields <- c("estimate", "first", "second", "se", "variance", "study",
                "C", "covariance")
    if (!all(vapply(args, is.null, logical(1))) ||
        !"estimate" %in% names(estimate) || anyDuplicated(names(estimate)) ||
        !all(names(estimate) %in% fields) || is.list(estimate[["estimate"]]))
      stop("Supply the network fields once in a named list or data frame.",
           call. = FALSE)
    return(do.call(.bama_network_input,
                   lapply(stats::setNames(fields, fields), function(k) estimate[[k]])))
  }
  y <- .bama_numeric(estimate, "estimate")
  m <- length(y)
  if (is.null(C)) {
    first <- .bama_ids(first, m, "first")
    second <- .bama_ids(second, m, "second")
    if (any(first == second)) stop("A treatment cannot be compared with itself.",
                                   call. = FALSE)
    # Each estimate is the effect under second minus the effect under first.
    trt <- unique(c(second, first))
    C <- matrix(0, m, length(trt), dimnames = list(NULL, trt))
    C[cbind(seq_len(m), match(first, trt))] <- -1
    C[cbind(seq_len(m), match(second, trt))] <- 1
  } else {
    if (!is.null(first) || !is.null(second))
      stop("Supply either first and second or C.", call. = FALSE)
    C <- .bama_contrast_matrix(C, "C")
    if (nrow(C) != m) stop("C must have one row per estimate.", call. = FALSE)
    if (is.null(colnames(C))) colnames(C) <- paste0("T", seq_len(ncol(C)))
    trt <- .bama_ids(colnames(C), ncol(C), "Treatment names")
    if (anyDuplicated(trt)) stop("Treatment names must be unique.", call. = FALSE)
  }
  if (is.null(study)) study <- paste("Study", seq_len(m))
  study <- .bama_ids(study, m, "study")
  groups <- split(seq_len(m), factor(study, levels = unique(study)))
  sizes <- lengths(groups)
  if (any(sizes >= ncol(C)) || any(vapply(groups[sizes > 1L], function(i)
      qr(t(C[i, , drop = FALSE]))$rank != length(i), logical(1))))
    stop("Within each trial supply a linearly independent basis of contrasts.",
         call. = FALSE)
  if (sum(c(!is.null(se), !is.null(variance), !is.null(covariance))) != 1L)
    stop("Supply exactly one of se, variance and covariance.", call. = FALSE)
  if (is.null(covariance)) {
    if (any(sizes > 1L))
      stop("Repeated study identifiers require explicit within-trial covariance.",
           call. = FALSE)
    if (!is.null(se)) {
      se <- .bama_numeric(se, "se", m)
      if (any(se <= 0)) stop("All standard errors must be positive.", call. = FALSE)
      variance <- se^2
    }
    variance <- .bama_numeric(variance, "variance", m)
    if (any(variance <= 0)) stop("All variances must be positive.", call. = FALSE)
    V <- lapply(groups, function(i) matrix(variance[i], 1L))
  } else if (is.list(covariance)) {
    if (is.null(names(covariance)) || anyDuplicated(names(covariance)) ||
        !setequal(names(covariance), names(groups)))
      stop("Name one sampling covariance block per study.", call. = FALSE)
    V <- Map(.bama_covariance, covariance[names(groups)], sizes)
  } else {
    if (!is.matrix(covariance) || !all(dim(covariance) == m) ||
        anyNA(covariance) || any(covariance[outer(study, study, "!=")] != 0))
      stop("Supply a block-diagonal covariance matrix with independent trials.",
           call. = FALSE)
    V <- lapply(groups, function(i)
      .bama_covariance(covariance[i, i, drop = FALSE], length(i)))
  }
  list(y = y, C = C, study = study, groups = groups, V = V)
}

.bama_targets <- function(target, trt) {
  K <- length(trt)
  if (is.null(target)) target <- trt[1L]
  if (is.character(target)) {
    if (!is.null(dim(target)) || !length(target) %in% 1:2 ||
        !all(target %in% trt) || anyDuplicated(target))
      stop("Specify one treatment or two distinct treatments in the network.",
           call. = FALSE)
    other <- if (length(target) == 1L) setdiff(trt, target) else target[2L]
    D <- matrix(0, length(other), K,
                dimnames = list(paste(target[1L], "vs", other), trt))
    D[, target[1L]] <- 1
    D[cbind(seq_along(other), match(other, trt))] <- -1
    return(D)
  }
  if (is.numeric(target) && is.null(dim(target)))
    target <- matrix(target, 1L, dimnames = list(NULL, names(target)))
  D <- .bama_contrast_matrix(target, "target")
  if (ncol(D) != K) stop("Supply one coefficient per treatment.", call. = FALSE)
  if (!is.null(colnames(D))) {
    if (!setequal(colnames(D), trt)) stop("Target names must match the treatments.",
                                         call. = FALSE)
    D <- D[, trt, drop = FALSE]
  }
  colnames(D) <- trt
  if (is.null(rownames(D))) rownames(D) <- paste("Contrast", seq_len(nrow(D)))
  if (anyDuplicated(rownames(D)) || anyNA(rownames(D)) ||
      any(!nzchar(trimws(rownames(D)))))
    stop("Target labels must be unique and nonempty.", call. = FALSE)
  D
}
