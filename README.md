# Numerai research — reproducibility package

The complete original November 12, 2026 snapshot is in `archive/Numerai_Rajam_Replicated_Study.zip`. Extract it and enter `Numerai_Rajam_Replicated_Study/` before following the original instructions below. Selected source and data files are also exposed directly for review. The archive is preserved as received; the December 6 mentor requests have not been independently verified or rerun in this repository.

---

# Numerai historical-contributor study: transparent replication package

**Study:** *Dynamic Marginal Contribution in Decentralized Quantitative Research*  
**Snapshot:** original leaderboard and historical panel files modified 20 September 2026, recovered from user-provided Drive folder on 11 November 2026.  
**Status:** the descriptive statistics and proposed permutation tests reproduce from the locked **processed** data. This is **not yet** a full acquisition-to-outputs replication from the 1.15 GB historical raw export, and the account ownership crosswalk has not been verified against the platform's owner data.

## Reproduce every included number

```bash
python -m pip install -r requirements-lock.txt
OPENBLAS_NUM_THREADS=1 python scripts/run_analysis.py --draws 100000 --seed 20261024
python scripts/create_figs.py
python scripts/create_report.py
python -m unittest discover -s tests -v
```

The program checks SHA-256 digests for the two original CSVs and one reconstructed mapping before generating the tables and simulation arrays. Every result in `outputs/results.json` and the PDF report can be recalculated without an internet connection. **Do not change or re-lock the supplied source CSVs** without documenting a new study version.

## Contents

- `data/locked/leaderboard_current.csv`: the originally uploaded 50-model leaderboard snapshot (15 columns).
- `data/locked/corj60_mmc_panel.csv`: the originally uploaded 11,930-row, 29-model historical CORJ60/MMC panel.
- `data/locked/account_mapping_reconstructed.csv`: 29 model-to-account grouping assignments **inferred from model names and old summary statistics, not independently confirmed**.
- `data/data_lock.json`: SHA-256 digests, Drive IDs, original raw file provenance and limits.
- `scripts/run_analysis.py`: reconstruction, within-round OLS, MAX/MEAN/MEDIAN top-three rotation, fixed-portfolio permutation null (100,000 draws each), inference, eight-transition block-bootstrap CI, 29 vs 21 comparison, and consecutive-round-only check.
- `outputs/results.json`: master machine-readable results.
- `outputs/29_vs_21_leaderboard_comparison.csv`: original rank and reputation comparisons with exploratory Mann-Whitney p and BH q values.
- `outputs/all_29_*`, `outputs/exclude_inferred_14_model_account_*`: per-scenario scores, top accounts, and null simulation arrays.
- `figures/`: figures used in the report.
- `docs/`: literature review, methods, caveats, publication checklist, and written findings.

## Major reproduced results

The intersection of the 29 models' 1,033 round IDs contains **136 common observed rounds**, spanning round numbers 1089-1284. The balanced panel contains **3,944 model-round rows**. It reproduces the earlier 0.55725 two-way-demeaned CORJ60/MMC correlation and MAX/MEAN/MEDIAN top-three turnover rates of 68.89% / 71.36% / 71.85%.

The 100,000-draw **MAX** account-size-preserving permutation has observed retention 0.311111, null mean 0.460415, and a two-sided **p = 0.0000199998** (+1 correction, 1 extreme draw). Removing the **inferred** 14-model account leaves 15 models and 11 account groups: retention 0.298765, null mean 0.365459, and two-sided **p = 0.003420**. Mean and median aggregation *do not* yield significant retention differences. See `outputs/results.json` for all the methods and exact numbers.

Among 50 selected leaderboard models, 29 had historical panel scores and 21 did not. Retrieved models' mean `corj60Rep` (0.01410) was lower than missing models' (0.01971). Exploratory model-level Mann-Whitney p = 0.00203 (Benjamini-Hochberg q = 0.02029 across ten metadata comparisons). **Because multiple models share accounts, these p-values do not establish account-cluster-robust significance.**

## Critical limitations

1. **Model-to-account ownership:** The reconstructed 14/4/2/1... grouping matches all three old turnover figures *exactly*, strong internal consistency but **not independent evidence of ownership**. Verify each model's original owner in Numerai account records and replace the account mapping with cited evidence. Using old summary outcomes to validate a mapping can affect subsequent inferential claims.
2. **Raw provenance:** The `historical_model_scores.csv` file (1,153,884,846 bytes) is in the user's Drive folder, but the available connector rejected download above its 256 MB limit. This package verifies the original processed panel and leaderboard, but cannot independently rebuild that panel from the raw source export. Raw data is not included here.
3. **Sampling:** The 50-model roster is a snapshot of a then-current leaderboard (not a random sample), with 21 missing historical scores. Model and account survival/selection bias are real threats.
4. **Null hypothesis:** The null reassigns *whole historical model trajectories* to account portfolios once per draw while preserving account sizes. It tests a specific exchangeability hypothesis, **not** the causal benefit of decentralization, model diversity, or forecast combination.
5. **Aggregation sensitivity:** Significance of the retention anomaly is **specific to MAX**, not MEAN/MEDIAN; present it as such in the abstract and conclusions.
6. **Time and dependence:** Of 135 adjacent *observed* common-round pairs, 22 span gaps in round numbers. The report separately tests 113 truly consecutive-round pairs. Temporal dependence can affect uncertainty; block-bootstrap intervals are descriptive.
7. **Metric semantics:** `adjusted_mmc` is analyst-constructed residual MMC after regression on CORJ60 in each round, not an official Numerai measure or a direct estimate of forecast diversity.
8. **Current scoring definitions:** A single 2026 vintage leaderboard contains reputations constructed over a rolling score window; these need not share historical definitions with older tournament rounds. Do not equate current reputation with earlier round score.
9. **Separate benchmark project:** The Numerai M5 residual predictor and Meta Model / Ender validation-era benchmark are distinct empirical tracks. They are not merged into the historical round sample.

**Interpretation:** A narrower, defensible paper can describe *how the leading account-level marginal-contribution model changes over time* and note the sensitivity/selection caveats; it cannot show that the crowd beats centralized funds.

## Sources

Original processed CSVs in [uploaded historical folder](https://drive.google.com/drive/folders/1sj09R3RbhwCLSd7LF4oFhMMrymBDD1mC); theoretical references and source URLs in `docs/LITERATURE_REVIEW.md`.
