#' Load the reconstructed Williams example
#' @export
williams_data <- function(group = NULL, format = c("list", "data.frame")) {
  format <- match.arg(format)
  groups <- c("TAD", "PAT")
  labels <- c("Open-label TADs", "PAT")
  if (!is.null(group)) {
    if (!is.character(group) || length(group) != 1L || is.na(group) ||
        !group %in% c("TAD", "Open-label TADs", "PAT")) {
      stop("group must be NULL, 'TAD', 'Open-label TADs', or 'PAT'.",
           call. = FALSE)
    }
    index <- if (group == "PAT") 2L else 1L
    groups <- groups[index]
    labels <- labels[index]
  }
  dat <- utils::read.csv(
    system.file("extdata", "williams2026.csv", package = "BAmeta"),
    stringsAsFactors = FALSE, check.names = FALSE)
  dat <- dat[dat$class %in% groups, , drop = FALSE]
  if (format == "data.frame") return(dat)
  inputs <- lapply(seq_along(groups), function(i) {
    d <- dat[dat$class == groups[i], , drop = FALSE]
    input <- list(estimate = d$estimate, se = d$se, study = d$study)
    attr(input, "label") <- labels[i]
    input
  })
  names(inputs) <- labels
  if (is.null(group)) inputs else inputs[[1L]]
}

#' Fit the two treatment groups in the paper's example
#' @export
williams_example <- function(level = 0.95, null = 0, q_method = "exact") {
  bama(williams_data(), level = level, null = null, q_method = q_method)
}

#' Load Lumley's acute myocardial infarction example
#' @export
lumley_data <- function(format = c("list", "data.frame")) {
  format <- match.arg(format)
  raw <- utils::read.csv(
    system.file("extdata", "lumley2002.csv", package = "BAmeta"),
    stringsAsFactors = FALSE, check.names = FALSE)
  if (format == "data.frame") return(raw)

  # ISIS-3 row 3 is the difference of rows 2 and 1. Its variance determines
  # their sampling covariance. Retain two independent contrast directions.
  d <- raw[-3L, ]
  trt <- c("accelerated t-PA", "streptokinase", "t-PA", "anistreplase",
           "reteplase", "angioplasty")
  C <- matrix(0, nrow(d), length(trt), dimnames = list(NULL, trt))
  C[cbind(seq_len(nrow(d)), match(d$second, trt))] <- 1
  C[cbind(seq_len(nrow(d)), match(d$first, trt))] <- -1
  V <- diag(d$se^2)
  V[1L, 2L] <- V[2L, 1L] <- (d$se[1L]^2 + d$se[2L]^2 - raw$se[3L]^2) / 2
  list(estimate = d$log_or, C = C, covariance = V, study = d$trial)
}

#' Fit the Lumley network with accelerated t-PA as the focal treatment
#' @export
lumley_example <- function(level = 0.95, null = 0, q_method = "exact") {
  bama_network(lumley_data(), level = level, null = null, q_method = q_method)
}
