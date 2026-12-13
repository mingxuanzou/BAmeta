\name{lumley_data}
\alias{lumley_data}
\alias{lumley_example}
\title{Lumley's Acute Myocardial Infarction Network}
\description{
Load reported log odds ratios for short-term mortality in a six-treatment
network or fit the example with accelerated t-PA as the focal treatment.
}
\usage{
lumley_data(format = c("list", "data.frame"))

lumley_example(level = 0.95, null = 0, q_method = "exact")
}
\arguments{
  \item{format}{Return a ready-to-fit list or the 16 reported rows from
  Lumley's Table II.}
  \item{level, null, q_method}{Fitting options passed to
  \code{\link{bama_network}}.}
}
\details{
The log odds ratio is for the second treatment relative to the first.
ISIS-3 reports three comparisons among three arms. Its third contrast is
the second minus the first. The default input retains the first two and
uses \eqn{(s_1^2+s_2^2-s_3^2)/2} for their covariance, where \eqn{s_i}
are the reported standard errors. This yields 15 contrast rows in 14
independent trials. The original 16 rows are provided for inspection.
}
\value{
\code{lumley_data()} returns a list with \code{estimate}, design matrix
\code{C}, sampling \code{covariance} and \code{study} identifiers.
The data frame contains \code{row}, \code{trial}, \code{first},
\code{second}, \code{log_or} and \code{se}.
\code{lumley_example()} returns a \code{bama_network_fit}.
}
\references{
Lumley, T. (2002). Network meta-analysis for indirect treatment
comparisons. \emph{Statistics in Medicine}, \bold{21}, 2313--2324.
\doi{10.1002/sim.1201}
}
\examples{
dat <- lumley_data()
dat$covariance[1:2, 1:2]
fit <- bama_network(dat)
bama_tables(fit)$global
bama_diagnostics(fit, unit = "contrast")
bama_contrast(fit, c("accelerated t-PA", "streptokinase"))
}
\seealso{\code{\link{bama_network}}, \code{\link{williams_data}}}
