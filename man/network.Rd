\name{bama_network}
\alias{bama_network}
\alias{bama_contrast}
\alias{bama_global_pvalue}
\title{Bias-Aware Network Meta-Analysis}
\description{
Fit a connected network of independent trials, allowing correlated
contrasts within a multi-arm trial. Compute network fixed-effect (FEMA),
random-effects (REMA) and variance-adjusted FEMA summaries, sensitivity
intervals, contrast-specific and global b-values, and a Q model check.
}
\usage{
bama_network(estimate, first = NULL, second = NULL, se = NULL,
  variance = NULL, study = NULL, C = NULL, covariance = NULL,
  target = NULL, level = 0.95, null = 0,
  q_method = c("auto", "exact", "conservative"), exact_max = 16L)

bama_contrast(object, target, null = object$null)

bama_global_pvalue(object, b)
}
\arguments{
  \item{estimate}{Finite numeric vector of reported contrasts. Alternatively,
  pass the study data in a named list or data frame. Fields can include
  any of the arguments from \code{estimate} to \code{covariance}.
  Supply the fields only once.}
  \item{first, second}{Treatment identifiers for each row. The observed
  effect is \code{second} minus \code{first}. Use these two vectors or
  a design matrix \code{C}.}
  \item{se, variance}{Positive sampling standard errors or variances for
  independent single-contrast trials. Supply exactly one of \code{se},
  \code{variance} and \code{covariance}.}
  \item{study}{One trial identifier per row. The default treats each row
  as a separate trial. Repeat the identifier for all rows of a multi-arm
  trial and supply their sampling covariance.}
  \item{C}{Numeric design matrix with one column per treatment and one
  nonzero, zero-sum row per estimate. Column names identify treatments
  (default \code{T1}, \code{T2}, etc.). Rows within a trial must be
  linearly independent. The full matrix must have rank \eqn{K-1}.}
  \item{covariance}{Positive definite sampling covariance in input row
  order with zero entries between trials, or a named list of positive
  definite matrices indexed by trial identifier. A one-row block can be a
  scalar variance. Rows of each block follow the order within that trial.}
  \item{target}{A treatment name to compare against each other treatment,
  or two names for the first named treatment minus the second. The default
  focal treatment is the first column of \code{C}, or the first entry of
  \code{second}. Also accepts a nonzero, zero-sum vector or a matrix of
  such rows. Give one coefficient per treatment. Names or column names
  are matched to treatments. Unnamed inputs follow \code{object$treatments}.
  Row names label the contrasts.}
  \item{level}{Confidence level strictly between 0.5 and 1. The tests use
  significance level \eqn{\alpha=1-\mathrm{level}}.}
  \item{null}{Finite scalar null value for each target. The global test
  always tests equality of all treatment effects.}
  \item{q_method}{How to compute maximum noncentralities for both Q and
  the global test. The default \code{"auto"} announces a conservative
  bound when the exact method is unavailable. See Details.}
  \item{exact_max}{Trial limit for exact computation, an integer from
  2 to 36. Networks with more than two treatments have a further limit
  of 20 trials.}
  \item{object}{A fitted \code{bama_network_fit}.}
  \item{b}{Nonempty numeric vector of finite, nonnegative standardized
  bias bounds.}
}
\details{
Write \eqn{J} for the number of independent trials, \eqn{K} for the number
of treatments and \eqn{m} for the number of reported contrasts. Use
\eqn{r-1} linearly independent contrasts for a trial with \eqn{r} arms.
Transform the estimates, design and covariance together if changing the
within-trial reference treatment. See \code{\link{lumley_data}}.

FEMA fits \eqn{y=C\mu+\epsilon} by generalized least squares subject to
\eqn{\sum_k\mu_k=0}, with block diagonal sampling covariance \eqn{V}
and \eqn{W=V^{-1}}. Its covariance is \eqn{\Sigma_{FE}=(C^\top W C)^+}.
For heterogeneity, let \eqn{R} have diagonal blocks
\eqn{R_j=C_j C_j^\top/2} and zero off-diagonal blocks. With
\eqn{P=W-WC\Sigma_{FE}C^\top W}, \eqn{Q=y^\top P y} and
\eqn{\nu=m-K+1}, the moment estimate is
\eqn{\widehat\tau^2=\max(0,Q-\nu)/\mathrm{tr}(PR)}.
REMA refits using \eqn{V+\widehat\tau^2 R}. FEMA-dagger keeps the FEMA
estimate and propagates this augmented covariance through the FEMA weights.

Let \eqn{\Gamma_j=C_j\Sigma_{FE}C_j^\top}. The allowed fixed bias
\eqn{\Delta_j} satisfies
\eqn{\Delta_j^\top\Gamma_j^{-1}\Delta_j \leq Jb^2/(K-1)} for every trial.
For target \eqn{d}, write \eqn{s_d^2=d^\top\Sigma_{FE}d} and
\eqn{a_j=V_j^{-1}C_j\Sigma_{FE}d}. The sensitivity factor is
\deqn{\kappa_d = \frac{\sum_j\sqrt{a_j^\top\Gamma_j a_j}}
  {\sqrt{K-1}\,s_d}.}
The interval centers on \eqn{d^\top\widehat\mu_{FE}} with radius
\eqn{s_d L_\alpha(\sqrt{J}\kappa_d b)}, where \eqn{L_\alpha(x)}
is the \eqn{1-\alpha} quantile of \eqn{|N(x,1)|}. Intervals are
pointwise for prespecified contrasts and bias levels. Finite-sample
calibration assumes independent Gaussian trials and known covariance
matrices. Estimated covariances give an approximation.

The global statistic \eqn{y^\top(W-P)y} tests equality of the treatments
on \eqn{K-1} degrees of freedom. The residual statistic Q tests model
compatibility on \eqn{\nu} degrees of freedom. Each p-value uses the upper
tail of a noncentral chi-square distribution. Its noncentrality is the
maximum of the corresponding quadratic form over the allowed biases.
The global b-value and the compatibility threshold are the smallest
nonnegative bounds for which their respective p-values reach \eqn{\alpha}.

For \code{"exact"}, the package enumerates sign patterns up to a common
sign, optimizing a quadratic over a unit ball for a single multi-arm
trial. Two-treatment networks use weighted partitioning as in
\code{\link{bama}}. Exact computation requires at most one multi-arm trial
and a trial count within the stated limit. An explicit request outside
these limits gives an error. The \code{"conservative"} method bounds
both noncentralities by
\eqn{Jb^2\sum_j\lambda_{\max}(V_j^{-1}\Gamma_j)/(K-1)}.
This can increase p-values and decrease the global and compatibility
thresholds. The target-specific intervals and b-values are unchanged.
Optimistic summaries use the fitted compatibility threshold and are
descriptive only.

For trial residual vector \eqn{r_j=y_j-C_j\widehat\mu_{FE}},
\code{bama_diagnostics} reports
\eqn{\sqrt{(K-1)r_j^\top\Gamma_j^{-1}r_j/J}} by trial, invariant to
basis changes. With \code{unit = "contrast"}, the entry for row \eqn{i}
of trial \eqn{j} is
\eqn{|r_{ji}|/\sqrt{J(\Gamma_j)_{ii}/(K-1)}}. Deletion always removes
the entire trial. Shifts are unavailable when deletion disconnects the
network. The standardized residuals include sampling error.
}
\value{
\code{bama_network} returns a \code{bama_network_fit} with trial inputs,
\code{J}, \code{K}, \code{m}, \code{target}, \code{kappa} and fitted
contrasts. Components \code{fe}, \code{re} and \code{fe_dagger} contain
sum-zero treatment estimates \code{mu}, covariance \code{Sigma}, and
target-specific estimates, standard errors, statistics, p-values and
confidence limits. The \code{re} list also contains \code{tau2}.

The fit contains \code{Q}, \code{Q_df}, \code{Q_p}, \code{q},
\code{global} and \code{thresholds}. Each \code{ncp} in \code{q} and
\code{global} is the coefficient multiplying \eqn{b^2}. The global list
includes the statistic, degrees of freedom, p-value at zero, b-value,
first-order approximation and optimistic p-value. With zero residual
degrees of freedom, Q inference, REMA, variance adjustment and optimistic
results are unavailable. FEMA, target sensitivity and global tests remain
available.

\code{bama_contrast} returns a copy of the fit with updated targets and
contrast-specific inference. The global and Q results remain unchanged.
\code{bama_global_pvalue} returns one p-value per supplied bias level.
}
\examples{
net <- bama_network(
  estimate = c(0.2, 0.5, 0.4, 0.1),
  first = c("A", "A", "B", "A"), second = c("B", "C", "C", "B"),
  se = c(0.1, 0.2, 0.15, 0.12), target = "C"
)
summary(net)
bama_ci(net, b = c(0, 0.5))
bama_global_pvalue(net, b = c(0, 0.5))
bama_q_pvalue(net, b = c(0, 0.5))
bama_contrast(net, c("A", "B"))
bama_contrast(net, c(A = -0.5, B = -0.5, C = 1))
}
\seealso{\code{\link{bama}}, \code{\link{lumley_example}},
\code{\link{bama_tables}}, \code{\link{bama_plot_sensitivity}}}
\references{
Zou, M. and Ding, P. (2026). Bias-aware meta-analysis: beyond fixed-effect
and random-effects meta-analyses. Manuscript, network section and
multi-arm appendix.
}
