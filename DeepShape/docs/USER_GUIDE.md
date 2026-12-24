# DeepShape — User guide and research manual

> **0.3.0 audit update:** [Release notes and updated API](RELEASE_030.md). Numerical screening, conservative FNI bounds, optional neural prioritization of the full bank, Arabic/Persian UI labels and RTL reporting were added. Scientific limitations remain; see release notes.

[English](USER_GUIDE.md) · [العربية](USER_GUIDE_AR.md) · [فارسی](USER_GUIDE_FA.md) · [Project README](../README.md)

**Scope:** v0.3.0, continuous univariate probability distributions. This guide describes the existing implementation, not a claim that the full proposed research programme has been completed.

## 1. Getting started

Install Python 3.10+ and clone the research branch as described in the README. Run commands from the DeepShape folder. On Windows, use the full virtual-environment interpreter path if activation is blocked; do not disable execution policy globally. For the minimal core use pip install .; the optional ui and report extras are required for the research pipeline's atlas and PDF. The ml extra is optional unless --neural is selected.

```bash
python -m deepshape --help
python -m deepshape assess --help
python -m deepshape.research --help
python -m deepshape.research run --out results_pilot --reps 100 --seed 42
python -m deepshape assess zubair_exp --refs cegp_exp gamma weibull --metric full --n 5 --out results/full.json
python -m deepshape validate gamma 2
python -m deepshape application
```


## 2. Architecture and workflow

```mermaid
flowchart TD
    A["Candidate and reference definitions"] --> B["Validity screens and parameter boxes"]
    B --> C["Robust quantile and CDF comparison"]
    C --> D["Optional neural retrieval"]
    C --> E["Direct numerical refinement"]
    D -.-> E
    E --> F["Reference-relative estimates"]
    B --> G["Symbolic identity and domain review"]
    B --> H["Local Jacobian rank"]
    F --> I["Conditional inference and applications"]
    G --> J["Evidence-aware scientific report"]
    H --> J
    I --> J
```

| Module | Public role |
|---|---|
| catalogue.py / expanded.py | Family definitions, parameter boxes, source-linked records |
| geometry.py / assessment.py | Numerical screen, quantile shapes, grid CDF distance, search |
| symbolic.py / identifiability.py | Template maps, expression checks, local rank |
| neural.py / atlas.py | Optional metric autoencoder, low-dimensional visualization |
| discovery.py | Static CRAN scanning, Crossref, formula snippets |
| certify.py / inference.py | Conditional bounds, DKW threshold, sufficient sample size |
| experiments.py / application.py | Fixed-bank simulation, descriptive lifetime fits and CV |
| reporting.py / research.py | Reports and reproducible pipeline |
| app.py | Streamlit user interface |

Engine optionally accepts a neural model to prioritize reference families. By default every supplied reference family is still searched and optionally refined; shortlist_only=True is approximate.

## 3. Evaluate a known family

```python
from deepshape import catalogue, Engine, local_rank
from deepshape.reporting import export_report

c = catalogue()
engine = Engine(
    [c["cegp_exp"], c["gamma"], c["weibull"]],
    k=199, bank_size=24, seed=42
)
result = engine.assess(c["zubair_exp"], n=5, delta=0.05, metric="shape")
print(result["FNI_estimate"], result["ANI_estimate"])
print(result["NCI_estimate"], result["RI_estimate"])
print(result["points"][0]["ranking"])
print(local_rank(c["redundant_exp"], [1., 1.]))
export_report(result, "results/assessment")
```


Zubair-G with an exponential baseline is contained in CEGP when the exponent is fixed at 2; the mathematical identity is documented by [Tahir and Cordeiro](https://doi.org/10.1007/s40745-019-00204-9). Exact containment follows on matching domains and baseline, not from small floating-point distances. Use the full metric as a separate analysis. A candidate may have other references that are closer under a different metric.

## 4. Register your own distribution

```python
from scipy import stats
from deepshape import Family, Engine, catalogue, validate

candidate = Family(
    name="two_parameter_exponential",
    names=("alpha", "beta"),
    bounds=((0.5, 2.0), (0.5, 2.0)),
    factory=lambda alpha, beta: stats.expon(scale=1/(alpha*beta)),
    group="synthetic",
    source="Analytical demonstration"
)
print(validate(candidate.distribution([1., 1.])))
c = catalogue()
engine = Engine([c["exp_rate"]], k=199, bank_size=24, seed=42)
for metric in ("shape", "full"):
    r = engine.assess(candidate, n=8, delta=.05, metric=metric)
    print(metric, r["FNI_estimate"], r["status"])
```


Family requires a unique name, an ordered tuple of parameter names, finite increasing bounds and a trusted factory returning an object implementing vectorized pdf, cdf and ppf. Simulation additionally requires a compatible rvs interface. Specify source and group; verify parameter constraints and support before searching. A factory with no parameters uses empty tuples. SciPy shape arguments and location/scale must be mapped explicitly; a default fixed location or scale is not a full location-scale family. Never execute arbitrary formulas or package source obtained from unknown articles.

## 5. Mathematical interpretation

$$q_F(u)=\frac{1}{\pi}\arctan\left(\frac{Q_F(u)-Q_F(0.5)}{Q_F(0.75)-Q_F(0.25)}\right),\quad u_i=(i+0.5)/K,\ i=0,\ldots,K-1.$$

$$d_{\mathrm{shape},K}(F,G)=\sqrt{\frac{1}{K}\sum_{i=0}^{K-1}(q_F(u_i)-q_G(u_i))^2}.$$

$$LNI(\theta)=\inf_{G\in\mathcal U_C}d(F_\theta,G),\quad FNI=\sup_{\theta\in\Theta}LNI(\theta).$$

$$\widehat{ANI}=\frac1m\sum_{j=1}^m\widehat{LNI}_j,\quad
\widehat{NCI}_\delta=\frac1m\sum_{j=1}^m\mathbf1\{\widehat{LNI}_j>\delta\},\quad
\widehat{RI}_\delta=1-\widehat{NCI}_\delta.$$


The robust transformation requires a positive finite IQR and finite evaluated quantiles. It removes positive location/scale transformations and remains usable without finite variance; arctangent compresses tails. The full metric evaluates CDF differences at a finite union of quantile knots in original units and is not the exact Kolmogorov supremum.

FNI_estimate is the maximum of the evaluated approximate LNI values, not the global supremum and not a certified lower or upper bound in general (candidate sampling and reference minimization errors act in opposite directions). ANI/NCI/RI are equal-weight design summaries. They are not invariant under reparameterization unless the design measure is transported consistently. The report stores bounds, seed, quantile count, threshold, pointwise rankings, median, q90 and coverage curve.

Use explicit theta_samples in Engine.assess for a documented custom design. Increase k, bank_size and candidate n separately, vary bounds and repeat with different seeds. Check optimizer_converged, but do not interpret a successful local optimizer as proof of a global solution.

PRI_local equals one minus numerical rank divided by parameter count. The rank uses finite differences of CDF values, with columns scaled by parameter-box widths. A singular local Jacobian is not automatically structural non-identifiability; full rank does not establish global injectivity. PRI is undefined for parameter-free families.

## 6. Symbolic relationships

```python
import sympy as s
from deepshape import discover_mapping, verify_identity

x, a, b, rate = s.symbols("x alpha beta rate", positive=True)
F = 1 - s.exp(-a*b*x)
G = 1 - s.exp(-rate*x)
print(discover_mapping(F, G, x, [a,b], [rate]))
print(verify_identity(F, G, {rate: a*b}))
```


SymPy verifies expression identities under supplied symbol assumptions. The finite map search tries limited algebraic templates, not every possible transformation. Establish common support, valid parameter constraints and coverage in both directions separately. The example uses positive x and positive parameters; setting alpha=rate and beta=1 proves reverse inclusion on unrestricted positive domains, but configured finite boxes may restrict it. Unresolved is an honest outcome, not proof of novelty.

## 7. Numerical guarantees and inference

```python
from deepshape import global_min_bounds, dkw_test, sufficient_n

# |t-0.3| is 1-Lipschitz on [0,1] in exact arithmetic.
print(global_min_bounds(lambda t: abs(t[0]-.3),
                        [(0.,1.)], lipschitz=1., tol=1e-4))
# No certified lower bound supplied: reject is None.
print(dkw_test(n=500, delta=.05, alpha=.05))
print(sufficient_n(gap=.05, alpha=.05, beta=.2))
```


Branch-and-bound needs a proven Euclidean Lipschitz constant and a valid uniform evaluation-error bound on the compact box. Floating-point error is not automatically enclosed. ks_bounds supplies monotonic CDF envelopes under exact continuous-CDF evaluations; novelty_bounds requires a proven candidate coverage error for its upper FNI bound. Generic Engine results do not carry a certificate.

$$T_n=\inf_{G\in\mathcal U_C}\sup_x|\widehat F_n(x)-G(x)|,\qquad
c_{\alpha,n}=\delta+\sqrt{\frac{\log(2/\alpha)}{2n}}.$$

$$n>\frac{(\sqrt{\log(2/\alpha)}+\sqrt{\log(2/\beta)})^2}{2\Delta^2}.$$


Under independent, identically distributed complete observations and a fixed reference set, reject only if a mathematically valid lower bound for T_n exceeds the threshold. For the sample-size expression, Delta is the population separation above delta and the bound is sufficient, not the exact minimum. Censoring, dependence and unverified optimization require separate treatment. The fixed-bank test is valid for its finite reference set, not automatically for continuous families.

## 8. Neural model and atlas

```python
from deepshape import catalogue, Engine
from deepshape.neural import train, evaluate
from deepshape.atlas import atlas

c = catalogue()
names = ["gamma", "weibull", "normal", "logistic",
         "lognormal", "student_t", "beta", "kumaraswamy", "burr12"]
engine = Engine([c[n] for n in names], bank_size=32, seed=42)
held = ["beta", "kumaraswamy"]
model, history = train(engine, held, epochs=20, seed=42, device="cpu")
print(evaluate(model, engine, held, k=3))
atlas(engine, model).write_html("atlas.html", include_plotlyjs=True)
```


Current encoder widths: K → 128 → 64 → latent (default 16); decoder uses 64 and 128 units with positive increments for a bounded monotone reconstruction. Five loss components: reconstruction, metric, ranking, bounded monotone noise-invariance and tail. Default weights (1,4,1,0.5,0.5). Noise augmentation is not a proof of empirical sampling invariance. The held-out-family evaluation measures nearest-family retrieval relative to a finite exact-quantile bank and pairwise distance RMSE. Related generator families can still cause leakage; audit them before publication. Compare against direct quantiles and PCA at matching accuracy and memory. The 3D atlas is a visualization, not a proof of equivalence or distance preservation.

## 9. CRAN and literature workflow

```bash
python -m deepshape.research catalogue --out catalogue.json
python -m deepshape.research cran --out cran_trial --limit 10
python -m deepshape.research cran --out cran_full --archives --workers 3
python -m deepshape.research literature "probability distribution family" --until 2026-12-23 --rows 100 --out literature.json
python -m deepshape.research extract article.txt --out formulas.json
Rscript tools/verify_cran.R stats norm mean=0 sd=1
```


Start with the limited crawl. Archive mode scans historical versions of indexed packages; it does not promise complete historical coverage. Treat R aliases and detected d/p/q/r groups as candidates until verified. The scanner does not execute downloaded packages. The R helper requires an independently reviewed, installed package and explicit valid parameters; it was not tested in the original development environment. The literature command queries Crossref metadata; extract accepts local UTF-8 text or LaTeX and returns snippets, not validated formulas. Convert PDFs to text separately. Keep publication dates, DOI, exact formula, assumptions, and original source; respect licensing and record inaccessible sources.

## 10. Simulations and real applications

```python
from deepshape import monte_carlo, predictive_cv
mc = monte_carlo(sizes=(30,100,500,2000), repetitions=100,
                 delta=.05, alpha=.05, seed=42)
print(mc["rows"])
print(predictive_cv(folds=4, seed=42))
```


The default Monte Carlo uses four scenarios, four sizes and a fixed bank of three reference distributions; each row reports rejection proportion and Wilson 95% interval. A small rejection rate under the null may reflect conservatism. A finite bank does not validate inference over the complete reference parameter continuum.

The real-data example uses 12 sorted aircraft air-conditioning failure intervals from R boot::aircondit. Fits use positive-support models with location fixed at zero. Cross-validation uses common folds, mean held-out negative log-density and a predefined exponential baseline. Positive utility means lower held-out loss than that baseline, not a new distribution. Sorted observations do not establish chronological order or independence; use descriptive results only.

## 11. Reproduce the pilot and export results

```bash
python -m pip install ".[ml,ui,report,test]"
python -m pytest -q
python -m deepshape.research run --out results_v030 --reps 100 --epochs 20 --seed 42 --neural
python -m streamlit run app.py
```


| File | Purpose |
|---|---|
| manifest.json | Version, seed, catalogue count and scope |
| catalogue.json | Expanded numerical screening records |
| assessment/report.json | Full pointwise estimates and warnings |
| assessment/report.pdf and report.tex | Summary table and limitations |
| monte_carlo.json | Rejections, repetitions, intervals |
| predictive.json | Out-of-sample descriptive losses |
| symbolic_discovery.json | Candidate symbolic parameter map |
| certificate_demo.json | Conditional demonstration bound |
| atlas.html | Standalone interactive Plotly plot |
| neural.json and encoder.pt | Optional neural history, evaluation and checkpoint |

The research run assesses a small selected reference library, not every expanded catalogue record. Running it with more replications or epochs alone does not create a publication-grade benchmark. Save new output directories to avoid overwriting runs. English, Arabic and Persian report labels are available; Arabic/Persian PDF requires XeLaTeX and a compatible installed font. JSON keys stay English.

## 12. Troubleshooting and publication checklist

| Symptom | Action |
|---|---|
| Python or module not found | Confirm interpreter with python --version; install using the same interpreter |
| torch installation too large | Omit ml and --neural; core and numerical workflow still work |
| Plotly or ReportLab missing | Install the ui,report extras |
| Parameter outside configured box | Inspect catalogue and correct the candidate definition |
| Invalid quantiles / IQR | Check support, bounds, PPF and numerical stability |
| FNI close to zero | Review exact symbolic relationship and both directions of inclusion |
| Unresolved symbolic search | Inspect assumptions and expand the mathematical analysis |
| CRAN errors | Inspect recorded failures, retry responsibly and preserve cached downloads |
| Export button issue | Use the Python export_report API or research CLI; live UI is not independently validated here |

For an article: freeze the commit and dependencies, archive configuration/seed, document the historical reference set, separate held-out families by generator, compare neural/direct baselines, report errors and uncertainty, verify theorem assumptions, retain failed cases, and provide raw reproducible outputs. The software is a research prototype; never claim absolute novelty or full-family validation solely from its current pilot.
