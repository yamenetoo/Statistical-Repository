# DeepShape 0.3.0 — audit-driven release

[English](RELEASE_030.md) · [العربية](RELEASE_030_AR.md) · [فارسی](RELEASE_030_FA.md)

## Changes

- Stronger numerical PDF/CDF/PPF screens: central probability-cell integration, derivative consistency, support checks and optional tail quadrature. Engine.assess rejects failed candidate screens. Fast mode checks central mass only; no finite screen proves validity.
- novelty_bounds returns the trivial upper bound 1 when no covering-error proof is supplied. LNI intervals and any nontrivial upper bound remain conditional on valid numerical/mathematical error bounds.
- Engine accepts model, top_k and shortlist_only. Default neural prioritization still searches every supplied reference family; shortlist_only=True is explicitly approximate, and full-distribution comparisons always use the full bank.
- Corrupt CRAN cache recovery, atomic writes and optional exclusion audit. Full online crawling and the R helper remain unverified in this environment.
- Continuous exponential-rate DKW demonstration; a rejection needs a justified numerical error bound and i.i.d. complete data. Bootstrap intervals require i.i.d. design points. Rank profiles and positive nested power-generator identities are not general global-identifiability proofs.
- Direct quantile/PCA/neural comparison, a second real dataset (boot::aircondit7, 24 observations), descriptive censored exponential MLE, CSV tables and Monte Carlo HTML/PDF plots.
- English, Arabic and Persian UI labels and report generation. JSON keys and some technical labels remain English. RTL PDF requires XeLaTeX, polyglossia and an installed Noto Naskh Arabic or compatible font; HTML/TeX are still exported if PDF fails. No fonts are bundled.

## Reproduce the local audit

```bash
python -m pip install ".[ml,ui,report,plots,test]"
python -m pytest -q
python -m deepshape.research run --out results_v030 --reps 100 --epochs 20 --seed 42 --neural
python -m streamlit run app.py
```

Local test run: 37 passed, 2 SciPy numerical warnings, 43.67 s. The pilot returned 339 catalogue records (not distinct published families), 1,600 fixed-bank simulations, and 20 training epochs. Held-out retrieval: direct, PCA and neural Recall@3 all 1.0; pairwise RMSE respectively 0, approximately 3.90e-10, and 0.00463. This does not support neural superiority. The actual Zubair–exponential hybrid FNI estimate was approximately 6.53e-9 over five design points. New generated files include catalogue_exclusions.json, hybrid_assessment.json, retrieval_benchmark.json, real_applications.json, composite_exponential_demo.json, nested_power_identity.json, article_assets/, and assessment/ar and assessment/fa.

## Remaining research tasks

Full historical catalogue and literature mining, general symbolic mapping and global identifiability, fully certified floating-point computation, inference for arbitrary continuous families and censored/dependent data, Wasserstein Wormhole comparison, broader independent benchmarks and proof of scholarly originality remain open. The live Streamlit UI and R helper were not run locally; GitHub CI is a separate check. This release fixes specific defects and adds tested research modules, not a publication-ready claim.

[Complete user guide](USER_GUIDE.md)
