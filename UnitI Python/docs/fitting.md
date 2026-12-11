# Fitting and model selection

```python
fitted = utd.fit_unit_transform(y, "weibull_min", transform="rational")

# rank several baselines under every transformation
table = utd.fit_all(y, dists=("gamma", "weibull_min", "lognorm", "expon"), transforms="all", criterion="aic")

best = utd.best_model(y)         # fitted distribution, best.ranking holds the table

# search every scipy family (slow families skipped unless include_slow=True)
utd.auto_select_distribution(y, transforms="all", top_n=5)
```

Each result row contains `name`, `transform`, `dist`, `n_params`, `loglik`, `aic`, `bic`, `ks_stat`, `ks_pvalue`.

!!! warning
    `auto_select_distribution` over all families and all transformations takes tens of seconds.
    `studentized_range`, `ncf` and a few others are skipped by default.
