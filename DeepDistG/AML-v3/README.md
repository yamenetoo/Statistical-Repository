# DeepDistG: AML revision V3 computational archive

Research draft: Canonical factorization of probability maps: Free-product structure and statistical resolution.

This folder records the numerical experiment and separation calculation for the revised manuscript. All observations are synthetic and generated from explicitly specified probability maps. No personal data are included.

- 79 alternating candidate maps, 4 truths, 3 sample sizes, 500 replications per cell (6,000 samples).
- `results/monte_carlo.csv`: raw recovery and coverage counts.
- `results/separation.csv`: 25 shallower candidates and mesh error bounds.
- `code/monte_carlo.py`, `code/separation.py`: reproducible computations.

Run from this directory:

```bash
python -m pip install -r requirements.txt
python code/monte_carlo.py
python code/separation.py
```

The finite-grid recovery experiment does not guarantee recovery over continuous parameter spaces. The separation calculation uses floating point with a mathematical mesh error bound, not interval arithmetic. The research is a draft and has not undergone independent peer review. AI assisted in preparing the code. No DOI is assigned to this GitHub folder.
