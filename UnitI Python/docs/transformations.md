# Transformations

A transformation `g` maps the support of the baseline `X` into (0, 1).

| Name | `g(x)` | Inverse | Domain of `X` | Direction |
|---|---|---|---|---|
| `unit` (default) | 1/(1+x) | 1/y − 1 | x ≥ 0 | decreasing |
| `rational` | x/(1+x) | y/(1−y) | x ≥ 0 | increasing |
| `exponential` | e^(−x) | −log y | x > 0 | decreasing |
| `logit` | 1/(1+e^(−x)) | log(y/(1−y)) | real line | increasing |
| `tanh` | 2/(1+e^x) = 1 − tanh(x/2) | log(2/y − 1) | x > 0 | decreasing |
| `probit` | Φ(x) | Φ⁻¹(y) | real line | increasing |
| `cloglog` | 1 − exp(−e^x) | log(−log(1−y)) | real line | increasing |

`arcsech` is accepted as an alias of `tanh`.

```python
utd.trans_list()                       # names
utd.get_transformation("logit")        # object with g, ginv, logjac
utd.detect_transformations("gamma")    # transformations valid for a baseline
```

## Known identities

* Exp(rate 3) with `exponential` → Beta(3, 1).
* `betaprime(a, b)` with `rational` → Beta(a, b); with `unit` → Beta(b, a).
* `norm` + `probit`, `logistic` + `logit`, `gumbel_l` + `cloglog` → U(0, 1).
* logit-normal = `unit` or `rational` with a lognormal baseline (a three-way likelihood tie in model selection).

## Location policy

For maps on (0, ∞) the baseline location is fixed at 0 by default (`floc=0`) so the support stays inside
(0, 1); pass `floc=None` to free it. Real-line maps leave the location free.

!!! note
    `cloglog` compresses the upper tail below floating-point spacing near 1; this is numerical, not a bug.
