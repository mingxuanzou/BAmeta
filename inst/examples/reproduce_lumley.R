#!/usr/bin/env Rscript
library(BAmeta)
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1L] else file.path("outputs", "lumley")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

dat <- lumley_data()
fit <- bama_network(dat, q_method = "exact")
tables <- bama_tables(fit)
save_csv <- function(d, stem) {
  write.csv(d, file.path(out, paste0(stem, ".csv")), row.names = FALSE)
}
for (nm in names(tables)) save_csv(tables[[nm]], nm)
for (fmt in c("html", "latex", "markdown")) {
  extension <- switch(fmt, html = "html", latex = "tex", markdown = "md")
  bama_report(fit, file.path(out, paste0("panels.", extension)), format = fmt)
}
save_csv(lumley_data(format = "data.frame"), "input_data")
save_csv(data.frame(study = dat$study, estimate = dat$estimate, dat$C,
                    check.names = FALSE), "contrast_design")
save_csv(dat$covariance, "sampling_covariance")
save_csv(bama_diagnostics(fit), "trial_diagnostics")
save_csv(bama_diagnostics(fit, unit = "contrast"), "contrast_diagnostics")
grid <- seq(0, 2.5, length.out = 501L)
save_csv(data.frame(b = grid, q_p = bama_q_pvalue(fit, grid),
                    global_p = bama_global_pvalue(fit, grid)), "test_values")
save_csv(data.frame(bama_ci(fit, grid), target_p = as.vector(bama_pvalue(fit, grid))),
         "sensitivity_values")

render <- function(stem, draw, width = 6.3, height = 4.65) {
  pdf(file.path(out, paste0(stem, ".pdf")), width = width, height = height,
      useDingbats = FALSE)
  tryCatch(draw(), finally = dev.off())
  png(file.path(out, paste0(stem, ".png")), width = width, height = height,
      units = "in", res = 200)
  tryCatch(draw(), finally = dev.off())
}

# Match the three comparisons with positive b-values in the paper.
keep <- fit$thresholds$b_significance > 0
positive <- bama_contrast(fit, fit$target[keep, , drop = FALSE])
render("sensitivity", function() bama_plot_sensitivity(
  positive, ncol = 3L, b = seq(0, 0.7, length.out = 301L)), width = 13.8)
render("q_model_check", function() bama_plot_q(fit, b = grid))
render("global_test", function() bama_plot_global(fit, b = grid))
render("calibration", function() bama_plot_calibration(
  fit, unit = "contrast", binwidth = 0.5), width = 7.5, height = 5.4)
render("calibration_by_trial", function() bama_plot_calibration(
  fit, unit = "trial", binwidth = 0.5), width = 7.5, height = 5.4)
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
cat("Reproduced Lumley tables and figures in", normalizePath(out), "\n")
