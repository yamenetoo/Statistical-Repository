# DeepShape — Documentation

> **0.3.0 audit update:** [Release notes and updated API](RELEASE_030.md). Numerical screening, conservative FNI bounds, optional neural prioritization of the full bank, Arabic/Persian UI labels and RTL reporting were added. Scientific limitations remain; see release notes.

[English](README.md) · [العربية](README_AR.md) · [فارسی](README_FA.md)

Welcome to the documentation for DeepShape v0.3.0, a research prototype for assessing reference-relative novelty, equivalence and parameter redundancy in continuous univariate probability distribution families.

## Choose your language

| Language | Complete research and user guide | Project overview |
|---|---|---|
| English | [User guide](USER_GUIDE.md) | [README](../README.md) |
| العربية | [دليل الاستخدام والمنهجية العلمية](USER_GUIDE_AR.md) | [الصفحة الرئيسية](../README_AR.md) |
| فارسی | [راهنمای جامع کاربر و روش‌شناسی](USER_GUIDE_FA.md) | [صفحه اصلی](../README_FA.md) |

## What is covered?

Each complete guide contains installation and CLI commands, architecture, custom distribution definitions, mathematical distances and novelty indices, symbolic verification, local parameter identifiability, conditional numerical bounds, statistical inference, deep learning, interactive atlas, CRAN and literature discovery, Monte Carlo experiments, real-data applications, report exports, reproducibility and troubleshooting.

## Quick start

From the DeepShape project directory, with Python 3.10+ and an active virtual environment:

```bash
python -m pip install ".[ui,report,test]"
python -m pytest -q
python -m deepshape.research run --out results_pilot --reps 100
python -m streamlit run app.py
```

PyTorch is optional. See the language-specific guides for Windows setup, neural experiments and interpretation of results.

**Scientific scope:** the package does not prove absolute originality. Numerical scores depend on finite parameter designs, the reference catalogue and approximation accuracy. The UI has multilingual labels and report translations; Arabic/Persian PDF requires XeLaTeX and a compatible font.

[Back to the project](../README.md)
