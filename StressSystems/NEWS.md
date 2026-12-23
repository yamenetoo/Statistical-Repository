# StressSystems 0.1.1

* Prepare a revised initial CRAN submission (not yet submitted).
* Address the CRAN review of 2026-12-22: add the verified ISBN to the first reference, enclose all publication years in parentheses, and use correctly formatted DOI links in DESCRIPTION. Clarify distribution requirements.
* Improve support inference using available quantile functions, validate support bounds, and check supplied parameters.
* Validate simulation inputs, preserve failed replications, and make explicitly seeded simulations reproducible across serial and forked execution.
* Validate estimator inputs, reject incomplete jackknife fits, report unsuccessful bootstrap fits, and validate system sizes and interval variance.
* Add regression tests and dedicated cross-platform CRAN-style CI.

# StressSystems 0.1.0

* First release.
* Distributions: built-in Topp-Leone and generalized Rayleigh families, any
  R family found by name, and user-supplied density/distribution functions.
* Reliability: `ss_R()`, `ss_multistress()`, `ss_R3()`, `ss_sk()` and
  `ss_cascade()`.
* Estimation: maximum likelihood, maximum product of spacings, least squares,
  weighted least squares, Cramer-von Mises, Anderson-Darling, jackknife and
  bootstrap bias correction, and Bayesian Metropolis-Hastings.
* Inference for R: delta-method, parametric bootstrap and posterior intervals
  (`ss_estimate_R()`).
* Monte Carlo studies: `ss_simulate()` and `ss_simulate_grid()`.
* Documentation: a getting-started vignette (`vignette("StressSystems")`)
  and fuller help pages for the distribution functions, `ss_dist()`,
  `ss_fit()` and `ss_simulate()`.
