# DeepDistG: AML revision V3 computational archive

Research draft: Canonical factorization of probability maps: Free-product structure and statistical resolution.

All observations are synthetic and generated from explicitly specified probability maps. No personal data are included.

- 79 alternating candidate maps, 4 truths, 3 sample sizes, 500 replications per cell (6,000 samples).
- `results/monte_carlo.csv`: raw recovery and coverage counts.
- `results/separation.csv`: 25 shallower candidates and floating-point mesh distances.
- `results/certificate_summary.json`: certified separation bounds and sufficient sample size.
- `code/monte_carlo.py`, `code/separation.py`, `code/certify_separation.py`: reproducible computations.
- `code/plot_all.py`, `code/verified_layers.py`: all analytical and statistical plots; regenerate the quadrature CSV and vector graphics.

Run from this directory:

```bash
python -m pip install -r requirements.txt
python code/monte_carlo.py
python code/separation.py
python code/certify_separation.py
python code/plot_all.py
python code/verified_layers.py
```

The exact rational certificate establishes that the unique closest shallower candidate within the stated finite library is S2.5-P2.5, with separation between 0.024491818566 and 0.024526193567. A sample size of 12,300 is sufficient for the stated DKW recovery guarantee at alpha=0.05, not necessary. The certificate script regenerates the full rational witness JSON; the plotting script regenerates the quadrature CSV. The finite-grid experiment does not guarantee recovery over continuous parameter spaces.

This is a research draft, not independently peer reviewed. AI assisted in preparing the code. No DOI is assigned to this GitHub folder.
