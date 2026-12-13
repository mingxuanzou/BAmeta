library(BAmeta)

near <- function(x, y, tol = 1e-8) {
  stopifnot(length(x) == length(y),
            isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance = tol)))
}
fails <- function(x) stopifnot(inherits(try(force(x), silent = TRUE), "try-error"))

# Lumley, Table II, with one two-dimensional block for ISIS-3.
raw <- lumley_data("data.frame")
d <- lumley_data()
fit <- lumley_example()
h <- bama_thresholds(fit)
g <- fit$global
stopifnot(nrow(raw) == 16L, fit$J == 14L, fit$m == 15L, fit$K == 6L,
          fit$Q_df == 10L, g$df == 5L, fit$q$method == "exact",
          g$method == "exact", !h$optimistic_valid)
near(d$covariance[1, 2], (raw$se[1]^2 + raw$se[2]^2 - raw$se[3]^2) / 2)
near(sum(fit$fe$mu), 0)
near(rowSums(fit$fe$Sigma), numeric(6))
near(fit$Q, 12.385409289805)
near(fit$Q_p, 0.260090089829)
near(fit$re$tau2, 0.002970789355)
near(fit$fe$estimate[1], -0.1507467151)
near(fit$re$estimate[1], -0.1410761622)
near(fit$fe_dagger$se[1], 0.06703715034)
near(fit$q$ncp, 10.58341103354)
near(g$ncp, 11.52719727201)
near(g$statistic, 12.29557625656)
near(g$p, 0.030954650816)
near(g$b_significance, 0.222580975071)
near(g$approx_significance, 1.03279132414)
near(h$b_compatibility, 0)
near(h$approx_compatibility, 0.76365721054)
near(g$optimistic_p_value, g$p)
near(fit$kappa, c(0.611430773, 0.757743557, 0.786588634, 0.586003946, 0.495482197))
near(h$b_significance, c(0.623114431, 0.360280472, 0.325668857, 0, 0))
near(bama_ci(fit, 0)$lower, fit$fe$lower)
near(bama_pvalue(fit, 0), fit$fe$p)
near(bama_global_pvalue(fit, g$b_significance), 0.05)
near(diag(bama_pvalue(fit, h$b_significance))[1:3], rep(0.05, 3))
near(h$optimistic_upper, fit$fe$upper)

# Changing the baseline within ISIS-3 preserves all trial-level inferences.
A <- diag(fit$m)
A[1:2, 1:2] <- rbind(c(-1, 0), c(-1, 1))
changed <- bama_network(drop(A %*% d$estimate), C = A %*% d$C,
                        covariance = A %*% d$covariance %*% t(A), study = d$study)
for (key in c("fe", "fe_dagger", "re")) {
  near(changed[[key]]$mu, fit[[key]]$mu)
  near(changed[[key]]$Sigma, fit[[key]]$Sigma)
}
near(changed$kappa, fit$kappa)
near(changed$Q, fit$Q)
near(changed$q$ncp, fit$q$ncp)
near(changed$global$ncp, g$ncp)
near(changed$thresholds$b_significance, h$b_significance)
trial <- bama_diagnostics(fit)
rows <- bama_diagnostics(fit, "contrast")
near(bama_diagnostics(changed)$b_j, trial$b_j)
stopifnot(nrow(rows) == 15L, nrow(trial) == 14L, !trial$deletion_estimable[1],
          all(is.na(rows$leave_one_out_shift[1:2])))
G <- d$C %*% fit$fe$Sigma %*% t(d$C)
near(rows$b_j, abs(d$estimate - fit$fitted) / sqrt(14 * diag(G) / 5))
near(trial$b_j[-1], rows$b_j[-(1:2)])
keep <- seq_len(fit$m) != 3L
deleted <- bama_network(d$estimate[keep], C = d$C[keep, ], study = d$study[keep],
                        covariance = d$covariance[keep, keep], q_method = "conservative")
near(rows$leave_one_out_estimate[3], d$C[3, ] %*% deleted$fe$mu)

# Arbitrary targets use the same fitted network, with names aligned by treatment.
a <- bama_contrast(fit, c("t-PA", "accelerated t-PA"))
near(a$fe$estimate, -fit$fe$estimate[2])
near(a$thresholds$b_significance, h$b_significance[2])
b <- bama_contrast(fit, rev(fit$target[2, ]), null = 0.1)
near(b$fe$estimate, fit$fe$estimate[2])
near(bama_pvalue(b, b$thresholds$b_significance), 0.05)
stopifnot(identical(b$global, g), ncol(bama_pvalue(a, 0)) == 1L)

# With K = 2, network inference reduces to treatment-control inference.
y <- c(-0.8, -0.6, -0.15, -1.1)
se <- c(0.12, 0.20, 0.10, 0.18)
grid <- c(0, 0.2, 0.5, 1)
one <- bama(y, se, level = 0.9)
two <- bama_network(data.frame(estimate = y, se = se, first = "A", second = "B"),
                    level = 0.9)
near(two$kappa, 1)
for (key in c("fe", "fe_dagger", "re")) {
  near(two[[key]]$estimate, one[[key]]$estimate)
  near(two[[key]]$se, one[[key]]$se)
}
near(two$re$tau2, one$re$tau2)
near(bama_ci(two, grid)$upper, bama_ci(one, grid)$upper)
near(bama_pvalue(two, grid), bama_pvalue(one, grid))
near(bama_global_pvalue(two, grid), bama_pvalue(one, grid))
near(bama_q_pvalue(two, grid), bama_q_pvalue(one, grid))
near(two$thresholds$b_compatibility, one$thresholds$b_compatibility)
near(two$global$b_significance, one$thresholds$b_significance)
near(two$thresholds$b_significance, one$thresholds$b_significance)
near(bama_q_pvalue(two, two$thresholds$b_compatibility), 0.1)

# Exhaustive sign enumeration in the original sampling coordinates.
small <- list(estimate = y, first = c("A", "B", "A", "B"),
              second = c("B", "C", "C", "A"), variance = se^2)
s <- bama_network(small)
C <- s$C
W <- diag(1 / small$variance)
P <- matrix(1 / 3, 3, 3)
S <- solve(crossprod(C, W %*% C) + P) - P
G <- C %*% S %*% t(C)
Z <- as.matrix(expand.grid(rep(list(c(-1, 1)), 4))) %*% diag(sqrt(diag(G)))
maximum <- function(M) 4 / 2 * max(rowSums((Z %*% M) * Z))
near(s$global$ncp, maximum(W %*% G %*% W))
near(s$q$ncp, maximum(W - W %*% G %*% W))
near(s$fe$Sigma, S)
near(s$fe$mu, S %*% crossprod(C, W %*% y))
cons <- suppressMessages(bama_network(small, exact_max = 3))
stopifnot(cons$q$method == "conservative", cons$global$method == "conservative",
          all(bama_q_pvalue(cons, grid) >= bama_q_pvalue(s, grid) - 1e-12),
          all(bama_global_pvalue(cons, grid) >= bama_global_pvalue(s, grid) - 1e-12))
near(cons$thresholds$b_significance, s$thresholds$b_significance)
near(cons$kappa, s$kappa)

# Two correlated multi-arm trials, with their rows interleaved.
V <- matrix(c(2, 1, 1, 2), 2) / 100
multi <- list(estimate = y, study = c("x", "y", "x", "y"),
              first = rep("A", 4), second = c("B", "B", "C", "C"),
              covariance = list(y = V * 2, x = V))
contrasts <- rbind(c(A = -1, B = 1, C = 0), c(A = -1, B = 0, C = 1))
f <- suppressMessages(bama_network(multi, target = contrasts))
stopifnot(f$J == 2L, f$Q_df == 2L, f$q$method == "conservative",
          grepl("conservative", bama_report(f, format = "markdown")))
near(f$fe$estimate, (2 * y[c(1, 3)] + y[c(2, 4)]) / 3)
near(bama_diagnostics(f, "contrast")$leave_one_out_estimate, y[c(2, 1, 4, 3)])
fails(bama_network(multi, q_method = "exact"))
fails(bama_network(small, q_method = "exact", exact_max = 3))

# A saturated network identifies contrasts but has no residual Q test.
sat <- bama_network(y[1:2], c("A", "A"), c("B", "C"), study = c("x", "x"),
                    covariance = V)
stopifnot(sat$Q_df == 0L, is.na(sat$Q_p), is.na(sat$re$tau2),
          is.na(sat$thresholds$b_compatibility), is.na(bama_q_pvalue(sat, 0)),
          all(is.finite(bama_pvalue(sat, grid))), is.finite(bama_global_pvalue(sat, 0)),
          all(bama_tables(sat)$panel_a$procedure == "FEMA"),
          grepl("unavailable", bama_report(sat, format = "html")))
fails(bama_plot_q(sat))
fails(bama_network(y[1:2], c("A", "C"), c("B", "D"), se[1:2]))
fails(bama_network(y[1:2], c("A", "A"), c("B", "C"), se[1:2], study = c(1, 1)))
fails(bama_network(y[1:2], c("A", "A"), c("B", "C"), covariance = V))
fails(bama_network(y[1:2], c("A", "A"), c("B", "C"), study = c(1, 1),
                   covariance = matrix(1, 2, 2)))
fails(bama_network(y, C = matrix(1, 4, 3), se = se))
fails(bama_network(y, C = C, se = se, variance = se^2))
fails(bama_contrast(fit, "unknown"))
fails(bama_contrast(fit, rep(1, 6)))
fails(bama_global_pvalue(one, grid))
fails(bama_ci(fit, -1))

# Shared table, report and graphics interfaces.
tab <- summary(fit)
stopifnot(nrow(tab$panel_a) == 15L, nrow(tab$panel_b) == 5L,
          nrow(tab$global) == 1L, nrow(tab$heterogeneity) == 1L)
for (fmt in c("markdown", "html", "latex")) {
  report <- bama_report(fit, format = fmt)
  stopifnot(grepl("0.623", report), grepl("0.223", report),
            grepl("accelerated t-PA", report))
}
device <- tempfile(fileext = ".pdf")
pdf(device, width = 11, height = 10)
sensitivity <- bama_plot_sensitivity(fit, b = grid)
q_curve <- bama_plot_q(fit, b = grid)
g_curve <- bama_plot_global(fit, b = grid)
by_trial <- bama_plot_calibration(fit)
by_row <- bama_plot_calibration(fit, unit = "contrast")
dev.off()
unlink(device)
stopifnot(length(sensitivity) == 5L, sum(by_trial$histograms[[1]]$counts) == 14L,
          sum(by_row$histograms[[1]]$counts) == 15L)
near(q_curve[[1]]$p, bama_q_pvalue(fit, grid))
near(g_curve[[1]]$p, bama_global_pvalue(fit, grid))
