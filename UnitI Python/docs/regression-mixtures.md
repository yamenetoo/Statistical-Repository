# Regression and mixtures

```python
reg = utd.UnitTransformRegression("gamma", link="log").fit(X, y)   # covariates on the scale
mix = utd.UnitTransformMixture(["gamma", "gamma"]).fit(y, random_state=0)
```
