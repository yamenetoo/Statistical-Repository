# Inference

```python
model = utd.UnitTransformExtras(fitted, y)
model.summary()          # log-likelihood, AIC/BIC, KS, CvM, AD
model.bootstrap_ci()     # refits under the same transformation
utd.profile_likelihood_ci(y, "gamma", transform="rational")
utd.quantile_residuals(fitted, y)

utd.map_estimate(y, "gamma", transform="rational")
chain = utd.metropolis_hastings(y, "gamma", transform="rational")
utd.posterior_summary(chain)

utd.fit_censored(y, "gamma", status=status, upper=upper)
```

Also available: `sample_lmoments`, `fit_lmoments`, `fit_moments`, `pearson_residuals`,
`cox_snell_residuals`, `cooks_distance`, `hazard`, QQ/PP plots.

!!! note
    L-moments, censored fitting, regression and mixtures currently use the default `unit` transformation.
