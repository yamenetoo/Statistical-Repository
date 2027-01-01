# Recommended single notebook — V1.2

[Open KwL_All_In_One in Colab](https://colab.research.google.com/github/yamenetoo/Statistical-Repository/blob/main/KwLccharts/notebooks/reviewer_v11/KwL_All_In_One.ipynb). Run all with defaults. It validates the analytical profile score and fits, then repeats one FR benchmark with the original benchmark B/M and seed. It stores results in revision_v12/benchmark_v12, never modifies V1.1. The notebook stops before simulation if numerical validation fails. Optional research/fast studies and full FR grid remain disabled until a budget is chosen. The old V1.1 notebook is preserved at commit 76d57e7a180242c4401f6fe5dfcd0b4e6c5078cb.

---

# KwLccharts reviewer research edition 1.1

Submission 18584. Additive research runner; existing package 1.0.0 API, original notebook, and Drive revision_v2 data are preserved.

## Recommended: single Colab notebook

[Open KwL_All_In_One in Colab](https://colab.research.google.com/github/yamenetoo/Statistical-Repository/blob/main/KwLccharts/notebooks/reviewer_v11/KwL_All_In_One.ipynb). Run all with the default benchmark plan. The notebook handles setup, plan recovery, checks, fast experiments, optional FR/tax and audit in one session. It retains existing checkpoints. FR and tax are disabled by default; enable them in their own cells. The seven separate notebooks below are retained for optional distributed execution, not required.

## Alternative: distributed Colab workers
Open 00_Setup.ipynb first. Use benchmark_v11 and profile benchmark. Run the existing tests, numerical equivalence check and minimal smoke tasks. Then run the workers 01–06 with identical RUN_ID. For a full study create a new RUN_ID and plan (profile research) only after inspecting benchmark times and results. Do not mix runs or run duplicate shards concurrently. Tax CSV, if present, must stay unchanged. No GPU is required.

| Worker | Purpose |
| --- | --- |
| 01 | Rank audit and known-parameter comparisons |
| 02 | Paired nested calibration, per-history checkpoint, 55–1000 historical observations |
| 03 | Shared historical samples, fast comparators |
| 04 | Weibull and drift time blocks |
| 05 | Full refit and matched-budget comparators |
| 06 | Tax diagnostic, completeness audit, merged output |

Drive: MyDrive/KwL_Reviewer_Revision_18584/revision_v11/RUN_ID. The plan pins the Git revision and tax hash; output directories hash the config and runner. A task checkpoint is written atomically after completion, with ID and config hash. Failed tasks are logged and retried. Interrupted in-flight tasks restart, completed tasks are skipped. Rank/Weibull jobs checkpoint at scenario level, not within the scenario. Drift jobs checkpoint at time-block level. Use distinct SHARD values (0 through SHARDS-1) for concurrent sessions, with the same SHARDS value. Do not change the configuration inside one RUN_ID.

## Statistical and computational notes
* Cached golden-section likelihood evaluations are checked against the original bounded estimator. Numerical equivalence check is empirical, not a proof of global optimality.
* Nested calibration reuses the same inner estimates and reference samples for both adjusted designs. Inner and outer evaluation sizes are independently configurable. Infeasible ranks are explicit failures; optimizer failures are missing tasks, not discarded observations. All designs use the CARL < 200 failure endpoint in Table 9; the median selection target remains 370.
* For guaranteed mode, per scenario, allocate half of 5% error to all fixed outer histories via a Bonferroni bound on binomial evaluation probabilities and half to the outer binomial bound. Screen ambiguous or infeasible charts as failures. No claim across all parameter configurations; the per-scenario statement does not prove a uniform guarantee. A research configuration and complete fixed number of histories are necessary, not sufficient, for a certificate.
* Fast-tier research uses B=19999, M=200000, R=200, inner_M=20000, 1000 guarantee histories per scenario, and 100 histories per comparison scenario. These are candidate settings. Full refit uses B=3703 and M=20000, 30 histories; all methods run together in that tier. Very large FR and nested jobs may still be impractical in Colab. Benchmark first, use bounded batches and shards. Increase precision using a new plan if needed. No publication-scale results are included.
* Rank audit averages limits on the displayed percentile scale as in Table 3; SA converts averaged percentile limits back to the corresponding theta thresholds. It uses independent references per chart. FR tier has a smaller B unless explicitly overridden. The audit also emits exact asymmetric rank-law reference values for Table 4; it does not rerun all 300 empirical legacy charts per row. Weibull model-based rows in the existing routine are in-control only. Drift uses geometric changes and reports restricted mean delay, not unrestricted ARL. Prospective guarantee cannot be established from the short tax example.
* Paired p differences are descriptive / approximate t intervals over independent histories. Detection must be compared alongside actual in-control FAR; do not claim dominance from unmatched calibration. No publication claim from completed jobs.

CLI: python -m kwlccharts.research_v11 --help. Use the same --root, --source, --profile, --overrides and --tax-csv for all workers. The audit merges raw files and reports missing tasks; do not audit while workers are writing.

