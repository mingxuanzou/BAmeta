# BAmeta

**Bias-aware treatment-control and network meta-analysis.** This repository
implements the methods in Mingxuan Zou and Peng Ding,
*Bias-aware meta-analysis: beyond fixed-effect and random-effects meta-analyses*
(2026 manuscript).

Use `bama()` for independent study estimates and
[`bama_network()`](#network-meta-analysis) for treatment networks with
two-arm or multi-arm trials. Both use the same summary, interval, table,
report and plotting functions.

Maintainer: Mingxuan Zou <mingxuanzou@uchicago.edu>.
See [release notes](docs/release.md) for publication and CRAN checks.

## Installation

Requires R >= 4.1.0. There are no third-party package dependencies and no
compiled code. Install from GitHub:

```r
install.packages("remotes")  # Needed once to install from GitHub
remotes::install_github("mingxuanzou/BAmeta")
library(BAmeta)
```

Alternatively, from the root of a downloaded or cloned repository:

```sh
R CMD INSTALL .
```

The publication preparation notes are in [docs/release.md](docs/release.md).

## Your own study summaries

Supply one estimate and its standard error (or variance) per independent study:

```r
library(BAmeta)

fit <- bama(
  estimate = c(-0.30, -0.50, -0.20, -0.40),
  se = c(0.10, 0.20, 0.15, 0.12),
  study = c("Study 1", "Study 2", "Study 3", "Study 4")
)
summary(fit)
bama_ci(fit, b = c(0, 0.5, 1, 2))
bama_thresholds(fit)
bama_diagnostics(fit)
```

`bama()` also accepts a named list or data frame containing `estimate`,
`se` (or `variance`), and optionally `study`. Use `variance = ...` instead
of `se = ...` when your input contains variances.
The default confidence level is 0.95 and the null value is zero. Invalid or
missing values are rejected; studies are never silently dropped. At least two
independent studies are required. Correlated multi-arm contrasts must not be
entered as if they were independent studies.

## Paper-style output

`williams_data()` returns a named list of the two treatment groups. Each group
contains `estimate`, `se`, and `study` vectors, in the same form as the inputs
above. Pass these data to `bama()` to fit both groups separately:

```r
fit <- bama(williams_data())
summary(fit[["Open-label TADs"]])
summary(fit[["PAT"]])

# Raw numeric tables, suitable for further analysis or CSV export
tables <- bama_tables(fit)
tables$panel_a
tables$panel_b

# Manuscript-style Panels A and B
bama_report(fit, file = "results.html")
bama_report(fit, file = "results.tex", format = "latex")

# Figures
bama_plot_sensitivity(fit)
bama_plot_calibration(fit, binwidth = c(1, 0.5))
bama_plot_q(fit)
```

To fit one treatment group, use:

```r
fit_pat <- bama(williams_data("PAT"))
summary(fit_pat)
```

You can inspect or edit the input vectors before fitting:

```r
dat <- williams_data("PAT")
dat$estimate
dat$se
dat$study
fit_pat <- bama(dat)
```

For the complete source data and provenance columns, use
`williams_data(format = "data.frame")`.

**Panel A** reports FEMA, REMA (DerSimonian-Laird), and the FEMA estimator with
REMA-adjusted variance (FEMA-dagger): estimate, standard error, normal-reference
test statistic, confidence interval, and p-value. Its notes report study counts,
Cochran's Q, degrees of freedom, Q p-values, and between-study variance.

**Panel B** reports the optimistic interval and optimistic p-value, the maximum bias for significance,
and the minimum bias for compatibility, alongside their first-order
approximations. Exact and conservative Q calculations are explicitly identified.

The optimistic p-value evaluates `bama_pvalue()` at the minimum bias for
compatibility, using the fitted null value and model-checking level. It is
the smallest target-test p-value among the compatible bias levels. Like the
optimistic interval, it is descriptive and has no general type I error
guarantee, because compatibility does not establish an upper bias bound.
The numeric value is returned as `bama_tables(fit)$panel_b$optimistic_p_value`.

![Panels A and B](docs/figures/panels.png)

Sensitivity curves have solid blue confidence bounds and dotted null and
significance-threshold lines. Calibration histograms use study counts, individual
rug marks, a dotted observed maximum, and a dashed significance threshold.

![Sensitivity curves](docs/figures/sensitivity.png)

![Calibration histograms](docs/figures/calibration.png)

PDF output uses standard R graphics devices:

```r
pdf("calibration.pdf", width = 10.2, height = 4.65)
bama_plot_calibration(fit, binwidth = c(1, 0.5))
dev.off()
```

The HTML report is self-contained. The LaTeX output is a fragment requiring
`\usepackage{booktabs}`. Every plotting function returns its underlying data
invisibly and restores the previous graphical settings.

## Reproduce the Williams example

After installation, from the repository root:

```sh
Rscript scripts/reproduce_williams.R outputs
```

This writes Panels A/B in HTML, LaTeX, Markdown and CSV; sensitivity, Q and
calibration figures in PDF and PNG; study-level calibration/leave-one-out
diagnostics; curve values; and R session information. The same script is
available after installation under
`system.file("examples", "reproduce_williams.R", package = "BAmeta")`.

The included data reproduce these reference results:

| Group | Studies | FEMA estimate | Maximum bias for significance | Minimum bias for compatibility | Maximum observed b_j |
|---|---:|---:|---:|---:|---:|
| Open-label TADs | 15 | -13.078 | 20.475 | 3.358 | 7.476 |
| PAT | 8 | -11.267 | 5.671 | 0.270 | 2.312 |

The Williams data are saved reconstructions of posterior medians and 95%
credible intervals from Figure 2A, with standard errors approximated from
interval widths. They represent within-arm HAM-D changes, not direct
treatment-control causal effects. Arns et al. (2016) is excluded. See
[data provenance](inst/extdata/README.md).

## Network meta-analysis

For independent two-arm trials, supply one row per trial. An observed
estimate is the effect under `second` minus the effect under `first`.
A single target such as `"C"` compares C with every other treatment.
A pair such as `c("C", "A")` reports C minus A.

```r
net <- bama_network(
  estimate = c(0.2, 0.5, 0.4, 0.1),
  first  = c("A", "A", "B", "A"),
  second = c("B", "C", "C", "B"),
  se = c(0.1, 0.2, 0.15, 0.12),
  target = "C"
)
summary(net)
bama_ci(net, b = c(0, 0.5, 1))
bama_pvalue(net, b = c(0, 0.5, 1))
bama_thresholds(net)

# Change the target without refitting the network
bama_contrast(net, c("C", "A"))
bama_contrast(net, c(A = -0.5, B = -0.5, C = 1))
```

For a trial with multiple arms, use one fewer contrast than the number
of arms. Keep the same `study` identifier on all its rows and provide the
sampling covariance. Here the first trial compares B and C with A and
the second compares C with B.

```r
multi <- bama_network(
  estimate = c(0.2, 0.5, 0.4),
  first = c("A", "A", "B"), second = c("B", "C", "C"),
  study = c("trial1", "trial1", "trial2"),
  covariance = list(
    trial1 = matrix(c(0.01, 0.004, 0.004, 0.04), 2, 2),
    trial2 = 0.15^2
  ),
  target = c("C", "A")
)
summary(multi)
```

You can also supply a full block-diagonal sampling covariance in row
order. A design matrix `C` with one column per treatment can replace
`first` and `second`. The network must be connected. Each row of `C`
sums to zero and the rows within a trial must be linearly independent.
For a network with no residual degrees of freedom, only FEMA, target
sensitivity and the global test are available.

### Reproduce the Lumley example

`lumley_data()` returns the estimated log odds ratios, design matrix,
sampling covariance and study identifiers used in the analysis.
`lumley_data("data.frame")` shows all 16 published rows. The fit uses
15 contrast rows in 14 independent trials. Two rows from the three-arm
ISIS-3 trial enter jointly. The third reported standard error determines
their covariance. See [data provenance](inst/extdata/README.md).

```r
net <- bama_network(lumley_data())  # Equivalent to lumley_example()
summary(net)
tables <- bama_tables(net)
tables$panel_a
tables$panel_b
tables$heterogeneity
tables$global
bama_report(net, file = "lumley.html")

# Equality of the treatments and compatibility of the bias model
grid <- c(0, 0.25, 0.5, 1)
bama_global_pvalue(net, b = grid)
bama_q_pvalue(net, b = grid)
bama_plot_global(net)
bama_plot_q(net)

# Select a single comparison for its confidence limits
pair <- bama_contrast(net, c("accelerated t-PA", "streptokinase"))
bama_plot_sensitivity(pair)
bama_diagnostics(net)
bama_plot_calibration(net, unit = "contrast", binwidth = 0.5)
```

The [network tables](docs/lumley/panels.md) report accelerated t-PA
minus each comparator. The global equality test gives 12.296 on 5 degrees
of freedom, a p-value of 0.031 at zero bias and a global b-value of 0.223.
The Q statistic is 12.385 on 10 degrees of freedom, with a p-value of
0.260 at zero bias and a minimum bias for compatibility of zero.

| Comparator | FEMA log odds ratio | Sensitivity factor | Maximum bias for significance |
|---|---:|---:|---:|
| Streptokinase | -0.151 | 0.611 | 0.623 |
| t-PA | -0.154 | 0.758 | 0.360 |
| Anistreplase | -0.161 | 0.787 | 0.326 |
| Reteplase | -0.045 | 0.586 | 0.000 |
| Angioplasty | 0.280 | 0.495 | 0.000 |

![Sensitivity intervals for the three comparisons with positive b-values](docs/figures/lumley_sensitivity.png)

By default, `bama_diagnostics()` and `bama_plot_calibration()` use one
standardized residual norm per trial. This value is invariant to changes
of reference arm. With `unit = "contrast"` they use one absolute residual
per contrast, divided by its fitted FEMA standard error times
`sqrt(J / (K - 1))`. Multi-arm rows can be correlated. The dashed line
marks the global b-value. Both displays include sampling error.

![Standardized residuals for the 15 contrast rows](docs/figures/lumley_calibration.png)

The default `q_method = "auto"` computes exact network noncentralities
for up to 16 trials with at most one multi-arm trial, including Lumley.
Otherwise it announces a conservative upper bound for the global and Q
tests. This can reduce the global and compatibility thresholds and change
optimistic summaries. The target-specific intervals and b-values stay
the same. Use `q_method = "exact"` to require exact computation.
See `?bama_network` for the calculation and the `exact_max` option.

After installation, run the following command from the repository root.

```sh
Rscript scripts/reproduce_lumley.R outputs/lumley
```

The [script](scripts/reproduce_lumley.R) writes the inputs, numerical
tables, reports, sensitivity curves, global and Q curves, both calibration
histograms, deletion diagnostics and R session information. It is also
available via `system.file("examples", "reproduce_lumley.R", package = "BAmeta")`.

## Citation and license

Please cite Zou and Ding's BAMA manuscript and the package version used.
`citation("BAmeta")` prints the software citation. Code is distributed under
the [MIT license](LICENSE.md). The data documentation retains attribution to
the source publications.
