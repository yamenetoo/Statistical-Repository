# KwLccharts 1.0.0

**Shape-anchored parametric bootstrap control charts for Kumaraswamy–Lindley percentiles**

R reference implementation and Python research engine for the revised
Kumaraswamy–Lindley percentile-control-chart manuscript.
This release implements the revised methods and provides scripts for the
reviewer experiments; **it does not assert that the full new experiments have
been run or that the proposed 90% guarantee has been demonstrated.**

## Installation

From a local copy of Statistical-Repository:

```r
system("R CMD INSTALL KwLccharts")
library(KwLccharts)
```

Or from GitHub with remotes:

```r
remotes::install_github("yamenetoo/Statistical-Repository", subdir = "KwLccharts")
```

Python (source installation; not a claim of PyPI publication):

```bash
python -m pip install ./KwLccharts/inst/python
```

## Revised chart API

```r
set.seed(18584)
chart <- KwL_chart(theta = 1, a = 1.5, b = 1.5, n = 5, u = 0.05)
KwL_evaluate(chart, M = 100000)
KwL_monitor(chart, matrix(rKwL(100, 1, 1.5, 1.5), ncol = 5))
```

Python:

```python
import kwlccharts as kwl
chart = kwl.build_chart((1, 1.5, 1.5), rng=18584)
print(kwl.evaluate(chart, (1, 1.5, 1.5), n=5, rng=18585))
```

The nominal two-sided alpha = 0.0027 and symmetric k = 27 give B = 19,999.
By exchangeability the marginal alarm probability is 2k/(B+1), provided
the independently generated bootstrap and monitoring statistics are
identically distributed and continuous (no ties). Rounded B gives the
reported attainable probability, which can differ slightly from alpha.
The reciprocal marginal probability is not the average conditional ARL.
Averaging limits over charts, estimated parameters, ties, or failed fits
invalidate the exact exchangeability claim; the package reports ties and
does not silently remove failed statistics.

For SA, shapes are held fixed and the alarm compares the estimated theta
with its bootstrap limits. The displayed percentile limits reverse their
order because the quantile decreases with theta. FR refits all parameters.
The revised engine uses a bounded profile b estimator and bounded
one-dimensional maximization; the Python engine uses NumPy vectorization
and SciPy (not the original unpublished compiled optimizer). Its speed and
numerical equivalence to the original engine must be benchmarked separately.

## APIs

| R | Python | Purpose |
|---|---|---|
| dKwL, pKwL, qKwL, rKwL | pdf, cdf, ppf, rvs | distribution |
| fit_KwL_profile | fit_profile | profile b, optimize log theta and log a |
| fit_KwL_anchored | fit_anchored / fit_anchored_batch | fixed-shape estimation |
| KwL_rank_design | rank_design | ranks and attainable probability |
| KwL_chart | build_chart | SA and FR charts |
| KwL_monitor | statistic / alarm | prospective monitoring |
| KwL_evaluate | evaluate / performance | conditional ARL, independent binomial CI |
| KwL_calibrate | calibrate_phase1 | estimated Phase I calibration |

Python also exports logpdf, logsf, sf, hazard, cumhazard, moment, mean,
variance, binomial_ci, and fit_anchored_checked (grid-bracket diagnostic).
The original R distribution and legacy chart API are preserved.
The revised R engine uses a separate stable inverse for its bootstrap samples.

## Reviewer experiment runner

Start with a **small functional smoke run** (nominal alpha=0.1, not the paper's
alpha; FR excluded by default for speed):

```bash
kwlccharts all --profile smoke --out smoke-results
```

Then run separate research studies with the intended precision, after
benchmarking on your computer. Each requires a fresh output directory.

```bash
kwlccharts rank --profile research --out rank-audit
kwlccharts known --profile research --out known-results
kwlccharts estimated --profile research --reps 1000 --out phase1-results
kwlccharts guarantee --profile research --reps 1000 --out guarantee-results
kwlccharts weibull --profile research --out weibull-results
kwlccharts drift --profile research --out drift-results
kwlccharts tax --profile research --tax-csv actual_tax_revenues.csv --out tax-results
```

Options: --seed, --B, --k, --M (independent evaluation subgroups), --R
(nested historical replicates), --reps (independent outer histories),
--methods SA FR Lindley Weibull SA-Weibull Xbar.

The research profile deliberately uses true-model rank calibration, n=5,10,
three KwL settings, historical sizes 125,250,500,1000, and small theta shifts.
The moderate default R=100 and M=100000 are starting points, not precision
certificates. Full FR nested studies may be very slow: benchmark first and
run distinct configurations as needed. The current CLI writes intermediate CSV
files atomically and reports progress per completed outer experiment. It does
not transparently resume an interrupted run.

| Reviewer | Study | Output |
|---|---|---|
| E1 | rank_design | exact marginal vs estimated-parameter qualification |
| E2 | rank | independent reference sample for each chart and mean-limit chart, n=4,6 |
| E3 | tax | ACF, Ljung–Box, trend, refitted-parametric-bootstrap KS |
| E4 | weibull | shape-anchored Weibull and competitors |
| E5 | inst/scripts | preserved original preliminary R scripts and CSVs |
| E6 | methodology notes | do not compare unlike estimators as a pure speedup |
| F1 | guarantee | failure counts, binomial CI, ambiguous MC classifications |
| F2 | known | individual conditional ARL confidence intervals |
| F3 | estimated | shared Phase I histories, model-based comparators |
| F4 | known / drift | 5%, 10% and larger shifts; time-varying detection |
| F5 | tax | real-data diagnostics requiring the actual chronological series |

The tax command includes a retrospective SA chart with the first 55 observations and explicitly reports incomplete Phase II subgroups. It requires a CSV with a positive numeric revenue column in
chronological order. The original 59 Egyptian tax observations were not
included in the existing repository; the historical 45-point survival example
is a different data set. No substitute observations are invented.

## Interpretation and limitations

- For fixed chart limits and iid subgroups, ARL = 1/p, estimated using
  independent Bernoulli alarm counts. Exact binomial intervals are inverted
  to obtain conditional ARL intervals; zero observed alarms yield infinite
  point/upper ARL, not a fabricated finite estimate.
- Nested calibration selects the largest available rank that meets the
  empirical median or lower-tail target, using the same B in calibration
  and final design. A failure to find an attainable rank is reported.
- Guarantee validation counts infeasible designs as failures, reports outer
  binomial uncertainty and flags charts whose Monte Carlo interval straddles
  the target. A conservative screening count treats ambiguous cases as
  failures; this is not a formal simultaneous confidence certificate.
- The known-model comparisons are oracle comparisons; historical comparisons
  use the same Phase I data for all methods with own-model bootstrap limits
  (empirical resampling for Xbar), so actual in-control FARs may differ.
  Compare detection performance alongside attained FAR, not alone.
- Gradual shifts use independent subgroup alarm probabilities and the survival
  product. Outputs report detection by time t and restricted mean delay up
  to t, not an unrestricted ARL or a censored run length treated as an event.
- Shape anchoring is appropriate when the shape is stable. KwL misspecification
  and simultaneous changes may reduce calibration accuracy or power.
- Bounded SA/FR estimators may create ties. Boundary flags and limits are
  diagnostic evidence, not proof of an unconstrained interior maximum.
- The small real-data series is illustrative and cannot establish the 90%
  prospective guarantee. Non-rejection of a serial-dependence test is not
  proof of independence.
- The original R script files retain B=300 and the legacy rank rule intentionally;
  their results are historical, not intended for current chart design.

## Tests

```bash
cd KwLccharts/inst/python
python -m unittest discover -s tests -v
```

```bash
R CMD build KwLccharts
R CMD check --no-manual KwLccharts_1.0.0.tar.gz
```

The smoke suite and Python unit tests check workflow functionality,
not publication-scale accuracy. See NEWS.md for changes.

## Citation and license

Please cite the accompanying manuscript once its final bibliographic details
are available. The preliminary methodology follows Al-Lami, Jabbari Khamnei
and Heydari (2025), DOI 10.1371/journal.pone.0316449, and the Kumaraswamy-G
construction of Cordeiro and de Castro (2011).
Author and maintainer: Mohamad Yamen Al-Mohamad. MIT license.
