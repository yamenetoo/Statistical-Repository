# DeepShape Research

> **0.3.0 audit update:** [Release notes and updated API](docs/RELEASE_030.md). Numerical screening, conservative FNI bounds, optional neural prioritization of the full bank, Arabic/Persian UI labels and RTL reporting were added. Scientific limitations remain; see release notes.

[English](README.md) · [العربية](README_AR.md) · [فارسی](README_FA.md)

![Version](https://img.shields.io/badge/version-0.3.0-blue) ![Python](https://img.shields.io/badge/Python-3.10%2B-blue) ![Status](https://img.shields.io/badge/status-research%20prototype-orange)

**A neuro-symbolic research framework for assessing novelty, equivalence and parameter redundancy in univariate probability distribution families.**

DeepShape separates mathematical identity, distributional distance, shape similarity, statistical detectability and predictive utility. Its purpose is to support researchers and reviewers—not to certify worldwide originality.

[User guide and API examples](docs/USER_GUIDE.md) · [الدليل العربي](docs/USER_GUIDE_AR.md) · [راهنمای فارسی](docs/USER_GUIDE_FA.md)

## What it does

| Component | Current implementation |
|---|---|
| Catalogue | 34 original records; expanded pilot produced 339 records (34 original, 53 extra SciPy-native, 252 constructed variants) |
| Geometry | Robust median/IQR quantile shapes; grid approximation to full CDF distance |
| Novelty | LNI, FNI, ANI, NCI, RI and empirical coverage curve on finite designs |
| Identifiability | Local numerical Jacobian rank and PRI |
| Symbolic AI | Finite template search and SymPy expression verification |
| Neural retrieval | Hyperspherical autoencoder with reconstruction, metric, ranking, perturbation-invariance and tail losses |
| Inference | Conditional DKW test, sufficient sample-size bound, fixed-bank Monte Carlo |
| Global bounds | Conditional Lipschitz branch-and-bound and CDF envelopes |
| Discovery | Resumable CRAN scanner, Crossref metadata and local formula snippets |
| Applications | Aircraft air-conditioning failure data, descriptive cross-validation |
| Outputs | Streamlit, interactive 3D HTML atlas, JSON, PDF and LaTeX |

The 339 records are not 339 distinct published families. Discovery, screening and symbolic search are incomplete by design; mathematical proof requires independent verification of support and domains.

## Quick start

Requirements: Python 3.10+, pip and sufficient disk space. R is optional for verifying trusted installed R distributions; PyTorch is optional.

```bash
git clone --branch research/deepshape-0.3.0 --single-branch https://github.com/yamenetoo/Statistical-Repository.git
cd Statistical-Repository/DeepShape
```

### Windows (PowerShell)

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install --no-cache-dir ".[ui,report,test]"
.\.venv\Scripts\python.exe -m pytest -q
.\.venv\Scripts\python.exe -m deepshape.research run --out results_pilot --reps 100
.\.venv\Scripts\python.exe -m streamlit run app.py
```

Run from the project directory. Put the virtual environment on a drive with sufficient space. After activation, plain python commands below refer to that environment; otherwise replace python with its full executable path.

### Linux / macOS

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install ".[ui,report,test]"
python -m pytest -q
python -m deepshape.research run --out results_pilot --reps 100
python -m streamlit run app.py
```

For a minimal installation use python -m pip install . (core only). The research pipeline requires the ui and report extras for Plotly and ReportLab.

## First mathematical assessment

```bash
python -m deepshape list
python -m deepshape proofs
python -m deepshape assess zubair_exp --refs cegp_exp gamma weibull --metric shape --n 5 --bank 24 --out results/assessment.json
python -m deepshape rank redundant_exp 1 1
```

Zubair-G with an exponential baseline is a known special case of CEGP when its generator exponent equals 2. A small computed distance is numerical evidence; the known symbolic identity provides the mathematical relationship. The redundant exponential example has effective rate alpha × beta and local rank one.

## Optional neural experiment

```bash
python -m pip install ".[ml,ui,report,test]"
python -m deepshape.research run --out results_neural --reps 100 --epochs 20 --seed 42 --neural
```

The neural model proposes neighbors; it cannot prove equivalence or replace exact mathematical distances. These are pilot settings, not a publication-grade validation.

## Catalogue and literature discovery

```bash
python -m deepshape.research catalogue --out catalogue.json
python -m deepshape.research cran --out cran_trial --limit 10
python -m deepshape.research literature "probability distribution family" --rows 30 --out literature.json
python -m deepshape.research extract article.txt --out formulas.json
```

For a larger crawl:

```bash
python -m deepshape.research cran --out cran_full --archives --workers 3
```

This can consume substantial network, storage and computation. Archived versions of indexed packages are scanned; do not assume all historical packages or all published articles are covered. CRAN static scanning never executes downloaded R code. Crossref candidates and extracted snippets require manual mathematical verification. Use only trusted packages in an isolated R environment.

## Reading the results

| Output | Meaning |
|---|---|
| LNI | Nearest reference distance at a given candidate parameter point |
| FNI | Maximum observed LNI over the candidate design |
| ANI | Mean LNI over that design |
| NCI | Fraction of design points with LNI > delta |
| RI | Fraction with LNI ≤ delta |
| PRI | Local rank-deficiency ratio, not global identifiability |

The shape metric ignores positive affine transformations. The full metric is a finite-grid approximation to Kolmogorov distance. Both depend on the catalogue and parameter boxes.

## Generated files

The research command writes catalogue.json, monte_carlo.json, predictive.json, symbolic_discovery.json, certificate_demo.json, manifest.json, atlas.html, and assessment/report.{json,pdf,tex}. With --neural it also writes neural.json and encoder.pt. The Git source tree excludes bulky generated outputs; rerun the command locally.

## Scientific status

Pilot experiments do not establish superiority over PCA, direct quantiles or other learned embeddings. CRAN and literature crawling must be run separately; the full crawl, general symbolic discovery, broad benchmarking and full-family inference remain research tasks. The DKW guarantee applies only to i.i.d. complete data with a valid lower bound to the exact reference-set distance. The current Monte Carlo uses a fixed finite bank.

## References and reproducibility

- [CRAN Probability Distributions Task View](https://cran.r-project.org/web/views/Distributions.html)
- [SciPy statistical distributions](https://docs.scipy.org/doc/scipy/reference/stats.html)
- [Tahir & Cordeiro: Zubair-G relationship](https://doi.org/10.1007/s40745-019-00204-9)
- [Wasserstein Wormhole, ICML 2024](https://proceedings.mlr.press/v235/haviv24a.html)

When reporting results, record the Git commit, Python/dependency versions, catalogue sources, bounds, seed, resolution, optimization settings, thresholds and sampling design. Cite original distribution publications; no journal publication or DOI for DeepShape itself is asserted here. For detailed interpretation, API and troubleshooting, see the [user guide](docs/USER_GUIDE.md).

---
DeepShape Research • v0.3.0 • [Source branch](https://github.com/yamenetoo/Statistical-Repository/tree/research/deepshape-0.3.0/DeepShape)
