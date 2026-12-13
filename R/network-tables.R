# Preserve all contrast labels in the numerical tables. For a common focal
# treatment, the formatted report can show its name once above the table.
.bama_network_tables <- function(x, labels) {
  D <- x$target
  k <- nrow(D)
  focal <- NULL
  if (is.null(labels)) {
    labels <- rownames(D)
    if (all(rowSums(D == 1) == 1L & rowSums(D == -1) == 1L &
            rowSums(D != 0) == 2L)) {
      plus <- colnames(D)[max.col(D, ties.method = "first")]
      minus <- colnames(D)[max.col(-D, ties.method = "first")]
      if (length(unique(plus)) == 1L && identical(labels, paste(plus, "vs", minus)))
        focal <- list(name = plus[1L], comparators = minus)
    }
  }
  if (!is.character(labels) || length(labels) != k ||
      anyNA(labels) || any(!nzchar(labels)))
    stop("Supply one nonempty label per target contrast.", call. = FALSE)
  methods <- list(FEMA = x$fe, REMA = x$re, FEMA_dagger = x$fe_dagger)
  if (!x$Q_df) methods <- methods["FEMA"]
  a <- do.call(rbind, lapply(seq_len(k), function(i)
    do.call(rbind, lapply(names(methods), function(nm) {
      f <- methods[[nm]]
      data.frame(contrast = labels[i], procedure = nm, estimate = f$estimate[i],
                 se = f$se[i], statistic = f$t[i], lower = f$lower[i],
                 upper = f$upper[i], p_value = f$p[i], level = x$level,
                 null = x$null, row.names = NULL)
    }))))
  h <- x$thresholds
  b <- data.frame(contrast = labels, kappa = x$kappa,
                  optimistic_lower = h$optimistic_lower,
                  optimistic_upper = h$optimistic_upper,
                  optimistic_p_value = h$optimistic_p_value,
                  b_significance = h$b_significance,
                  approx_significance = h$approx_significance,
                  level = x$level, null = x$null, optimistic_valid = FALSE,
                  row.names = NULL)
  g <- x$global
  global <- data.frame(statistic = g$statistic, df = g$df, p_global_0 = g$p,
                       b_significance = g$b_significance,
                       approx_significance = g$approx_significance,
                       b_compatibility = h$b_compatibility,
                       approx_compatibility = h$approx_compatibility,
                       optimistic_p_value = g$optimistic_p_value,
                       global_method = g$method, q_method = x$q$method,
                       global_ncp = g$ncp, q_ncp = x$q$ncp,
                       level = x$level, optimistic_valid = FALSE)
  heterogeneity <- data.frame(J = x$J, K = x$K, m = x$m, Q = x$Q,
                              df = x$Q_df, p_Q_0 = x$Q_p, tau2 = x$re$tau2,
                              sigma_B = sqrt(x$re$tau2), q_method = x$q$method)
  out <- list(panel_a = a, panel_b = b, heterogeneity = heterogeneity,
              global = global)
  attr(out, "focal") <- focal
  out
}

.bama_network_display <- function(tables, digits) {
  a <- tables$panel_a
  b <- tables$panel_b
  g <- tables$global
  focal <- attr(tables, "focal")
  tag <- if (is.null(focal)) "Contrast" else "Comparator"
  labels <- if (is.null(focal)) b$contrast else focal$comparators
  a$treatment <- rep(labels, each = nrow(a) / nrow(b))
  fmt <- function(x) ifelse(is.na(x), "NA", .bama_number(x, digits))
  ci <- paste0(format(100 * g$level, trim = TRUE), "% CI")
  aout <- .bama_panel_a(a, digits, ci, nrow(a) / nrow(b))
  names(aout)[1L] <- tag
  bout <- data.frame(
    Contrast = labels, kappa = fmt(b$kappa),
    Optimistic = ifelse(is.na(b$optimistic_lower), "NA",
      .bama_interval_text(b$optimistic_lower, b$optimistic_upper, digits)),
    `Optimistic p` = ifelse(is.na(b$optimistic_p_value), "NA",
                           .bama_p_text(b$optimistic_p_value, digits)),
    `b-value` = fmt(b$b_significance),
    Approx. = fmt(b$approx_significance), check.names = FALSE)
  names(bout)[c(1L, 3L)] <- c(tag, paste("Optimistic", ci))
  gout <- data.frame(
    `Global b-value` = fmt(g$b_significance), `Global approx.` = fmt(g$approx_significance),
    Compatibility = fmt(g$b_compatibility),
    `Compat. approx.` = fmt(g$approx_compatibility),
    `Optimistic global p` = if (is.na(g$optimistic_p_value)) "NA" else
      .bama_p_text(g$optimistic_p_value, digits), check.names = FALSE)
  list(panel_a = aout, panel_b = bout, global = gout)
}

.bama_network_notes <- function(tab, digits) {
  h <- tab$heterogeneity
  g <- tab$global
  focal <- attr(tab, "focal")
  c(paste0("J = ", h$J, ", K = ", h$K, ", m = ", h$m, ". ",
           if (h$df) paste0("Q = ", .bama_number(h$Q, digits), " on ", h$df,
             " df, p_Q(0) ", if (h$p_Q_0 < 10^(-digits)) "" else "= ",
             .bama_p_text(h$p_Q_0, digits), ", between-study variance = ",
             .bama_number(h$tau2, max(6L, digits)), ".") else
             "Zero residual degrees of freedom. REMA, Q testing and optimistic results are unavailable."),
    if (!is.null(focal)) paste0("Each contrast is ", focal$name, " minus the comparator."),
    if (g$global_method == "conservative")
      "The global and Q tests use conservative noncentrality bounds. Their thresholds may be smaller than the exact thresholds."
    else if (h$df) "The global and Q tests use exact noncentralities."
    else "The global test uses the exact noncentrality.",
    if (h$df) "FEMA_dagger uses the FEMA estimate with the REMA-adjusted variance.",
    if (tab$panel_b$null[1L] != 0)
      paste0("The contrast null is ", tab$panel_b$null[1L],
             ". The global null is equality of all treatments."),
    if (h$df) "Optimistic results are descriptive and use the minimum bias for compatibility.")
}

.bama_network_latex <- function(display, notes, group_size) {
  section <- function(d, caption, alignment, group = NULL) {
    header <- .bama_escape(names(d), "latex")
    header[header == "kappa"] <- "$\\kappa_d$"
    c(paste0("\\begin{tabular*}{\\linewidth}{@{\\extracolsep{\\fill}}",
             alignment, "@{}}"),
      paste0("\\multicolumn{", ncol(d), "}{l}{\\textbf{", caption, "}}",
             .bama_tex_break()), "\\toprule",
      paste0(paste(header, collapse = " & "), " ", .bama_tex_break()),
      "\\midrule", .bama_latex_rows(d, group), "\\bottomrule",
      "\\end{tabular*}", "\\par\\smallskip")
  }
  paste(c("% Requires \\usepackage{booktabs}.",
          "\\begin{table}[htbp]", "\\centering\\scriptsize\\setlength{\\tabcolsep}{3pt}",
          section(display$panel_a, "Panel A. Network FEMA and REMA", "llrrrrr", group_size),
          paste0("{\\raggedright ", .bama_escape(c(notes[1L], .bama_signif_legend()),
                                                   "latex"), "\\par}"),
          "\\medskip",
          section(display$panel_b, "Panel B. Network BAMA", "lrrrrr"),
          section(display$global, "Global test and model checking", "rrrrr"),
          paste0("{\\raggedright ", .bama_escape(notes[-1L], "latex"), "\\par}"),
          "\\end{table}"), collapse = "\n")
}
