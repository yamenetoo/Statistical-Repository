\name{KwL_chart}
\alias{KwL_chart}
\alias{fit_KwL_profile}
\alias{fit_KwL_anchored}
\alias{KwL_rank_design}
\alias{KwL_monitor}
\alias{KwL_evaluate}
\alias{KwL_calibrate}
\title{Revised Shape-Anchored and Rank-Based Control Charts}
\description{Profile estimation, fixed-shape estimation, symmetric order-statistic limits,
prospective monitoring, independent Monte Carlo evaluation and nested Phase I calibration.}
\usage{
fit_KwL_profile(x, lower = 1e-3, upper = 50)
fit_KwL_anchored(x, a, b, lower = 1e-3, upper = 50)
KwL_rank_design(alpha = .0027, k = 27L, B = NULL)
KwL_chart(theta, a, b, n = 5L, u = .05, alpha = .0027,
          k = 27L, B = NULL, method = c("SA", "FR"), history = NULL)
KwL_monitor(chart, x)
KwL_evaluate(chart, theta = chart$theta, a = chart$a, b = chart$b,
             M = 100000L, conf.level = .95)
KwL_calibrate(history, n = 5L, u = .05, alpha = .0027,
              k = 27L, B = NULL, R = 100L, M = 20000L,
              mode = c("guaranteed", "median"), target = NULL,
              coverage = .9, verbose = FALSE)
}
\arguments{
\item{x}{Positive sample, or matrix with monitoring subgroups in rows.}
\item{lower, upper}{Bounds on estimated parameters.}
\item{theta,a,b}{Positive KwL parameters. For SA, a and b are anchored.}
\item{alpha}{Nominal marginal false-alarm probability.}
\item{k}{Symmetric rank at either end of the bootstrap sample.}
\item{B}{Bootstrap sample size; default round(2*k/alpha)-1.}
\item{n}{Subgroup size.}
\item{u}{Monitored percentile probability.}
\item{method}{SA (shape anchored) or FR (full refit).}
\item{history}{Optional pooled positive historical sample.}
\item{chart}{Chart returned by KwL_chart.}
\item{M}{Independent evaluation subgroups per chart.}
\item{conf.level}{Binomial confidence level.}
\item{R}{Nested Phase I bootstrap repetitions.}
\item{mode}{Median or lower-tail bootstrap calibration.}
\item{target}{Target conditional ARL (370 median; 200 guaranteed by default).}
\item{coverage}{Desired bootstrap lower-tail coverage.}
\item{verbose}{Print nested-replication progress.}
}
\details{The rank probability is exact only for independent exchangeable continuous
statistics from the true in-control model without ties. It is not a finite-sample
guarantee under estimated parameters. The SA limits are stored on the theta scale;
percentile labels reverse their order. A nested calibration can be infeasible.
The legacy functions KwLBootCC and KwL_ARL are retained for the preliminary study.}
\value{An estimation, design, chart, monitoring, evaluation or calibration result.
Evaluation includes exact binomial intervals for the false-alarm probability and
their reciprocal intervals for conditional ARL. Zero signals yield infinite
point ARL and a finite lower confidence bound.}
\examples{
set.seed(12)
KwL_rank_design()
c <- KwL_chart(1, 1.5, 1.5, alpha = .1, k = 3)
KwL_monitor(c, matrix(rKwL(10, 1, 1.5, 1.5), 2))
}
