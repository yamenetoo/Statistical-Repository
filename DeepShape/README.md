# DeepShape Research 0.2.0

Research software for reference-relative distribution-family novelty, equivalence and redundancy. Not a proof of absolute originality. All search boxes, numerical screens and metrics are explicit; generated constructions are not independent literature claims.

## Install and reproduce

Python 3.10+:

```bash
python -m pip install ".[ml,ui,report,test]"
python -m pytest -q
python -m deepshape.research run --out results_v020 --reps 500 --epochs 20 --neural
python -m streamlit run app.py
```

For Windows use a virtual environment on the desired drive and `python -m pip install --no-cache-dir ...`. The optional `ml` extra can be omitted for CPU-only numerical research without PyTorch; omit `--neural` when running. The research command uses Plotly and ReportLab (install `ui,report`).

## Modules

- `catalogue.py`, `expanded.py`: original 34 records plus source-linked SciPy native entries and generator constructions. The screened run produced 339 records (34 originals, 53 additional native entries, 252 constructed variants). Aliases and special cases are intentional; not 339 distinct published families. A finite numerical screening is not mathematical validation of the whole parameter domain.
- `discovery.py`: current CRAN index and optional archive root/version crawl, resumable downloads and per-record errors. Static source and Rd aliases only; does not execute downloaded R. Use `tools/verify_cran.R` with a trusted installed R package and explicitly supplied parameter values or `verify_candidate` with a trusted Python adapter. The exhaustive online crawl has not been run. Crossref metadata and local equation/CDF/PDF snippet extraction are implemented; mathematical transcription and verification remain necessary.
- `symbolic.py`: finite template-based discovery of parameter maps, followed by SymPy identity checks. Supports products, quotients, sums, powers, and constants; unresolved does not imply novel. Check domains/support and reverse inclusion separately.
- `geometry.py`, `assessment.py`, `certify.py`: robust shapes and numerical family indices; conditional global branch-and-bound on compact boxes with a proven Lipschitz constant and evaluation error. Includes KS monotonic envelopes and a worked exponential rate certificate. Generic `Engine` estimates are not certified globally; exact arithmetic assumptions must be independently justified.
- `neural.py`: five losses (reconstruction, metric, ranking, monotone noise-invariance, tail). Shape standardization provides positive affine invariance. Perturbation training is not a proof of empirical sampling invariance. Held-out-family metrics are pilot experiments, not final comparative research.
- `experiments.py`: fixed-bank KS/DKW Monte Carlo with Wilson intervals; finite bank is not a continuum of parameters. Predictive utility via common folds and a predefined exponential baseline, descriptive evaluation only for sorted aircraft failures.
- `atlas.py`, `reporting.py`: interactive three-dimensional projection and PDF/LaTeX/JSON reports. Plotly exports are standalone HTML. App uses Streamlit; automated module tests do not constitute a live UI test.

## Full network workflows (explicit, potentially large)

```bash
python -m deepshape.research cran --out cran_scan --limit 10
python -m deepshape.research cran --out cran_scan_full --archives --workers 3
python -m deepshape.research literature "probability distribution family" --until 2026-12-23 --rows 100 --out literature.json
python -m deepshape.research extract article.txt --out formulas.json
python -m deepshape.research catalogue --out catalogue.json
Rscript tools/verify_cran.R stats norm mean=0 sd=1
```

The full crawl can download many GB and may take substantial time; respect server and licensing policies. Record all inaccessible archives and failed checks. It is not a guarantee of literature coverage. No automatic installation/execution of unknown CRAN packages. Network workflows have not been exhaustively run; R is not installed in the development environment. The extraction tool works on text or LaTeX; convert PDFs to text with an appropriate tool beforehand.

## Legacy API

`python -m deepshape list`, `proofs`, `application`, `assess`, `rank`, `validate`, `neural-demo` remain available. Original 0.1.0 examples and tests remain compatible. The separate `deepshape-research` CLI runs the extended workflows.

## Reproducibility

Pilot results are in `results_v020` in the downloadable archive. The Git source tree excludes bulky generated outputs; rerun the documented command. Seed 42, 500 replications per cell, 20 epochs. Do not treat pilot figures as article-grade validation or superiority over baselines. All novelty claims are relative to the reference catalogue and specified parameter boxes.
