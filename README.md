# Outcome leakage in a widely used heart failure dataset: an audit and reanalysis

The heart failure clinical records file (299 patients, 96 deaths, Faisalabad, 2015) is one of the most used health datasets on Kaggle and in the UCI repository. It is usually treated as a classification problem: predict `DEATH_EVENT` from twelve columns.

This repository audits the file before modelling it and finds that **the outcome has reached the predictors by two routes**:

1. **Follow-up time.** The `time` column is how long each patient was followed, and follow-up ended at death. On its own it predicts death with a cross-validated AUC of **0.831**, better than all eleven clinical variables together (**0.768**).
2. **Outcome-dependent imputation.** Missing serum creatinine was filled with the mean of each patient's own outcome group. **All 11 patients with a creatinine of exactly 1.18 survived; all 8 with exactly 1.83 died.** Those are the survivor and non-survivor means, truncated to two decimals.

It then does the analysis the data supports: a Cox model for time to death, the suspected imputations treated as missing and multiply imputed properly, internal validation by bootstrap. The honest answer is useful but more modest than the leaderboard suggests: an optimism-corrected **Harrell's C of 0.710**, with age, ejection fraction, creatinine, anaemia and high blood pressure carrying the signal.

Everything runs on base R plus `survival`, `splines` and `MASS`, which ship with R. No CRAN downloads. Multiple imputation and Rubin's rules are written out in full in `R/04_survival_model.R`.

```bash
Rscript run_all.R     # ~50 seconds, writes 7 figures and 14 tables
```

---

## 1. Values that were never measured

The file has no missing values, which for 299 routine clinical records is itself a reason to look. Three columns each contain one value repeated far more often than the rest of the column allows, and each repeated value is a summary statistic of its own column.

| Column | Value | Records | Survived | Died | It matches |
|---|---|---|---|---|---|
| Platelets | 263,358.03 | 25 | 15 | 10 | the mean of the other 274 values, to the cent |
| CPK | 582 | 47 | 30 | 17 | the column mean (581.84) |
| Serum creatinine | **1.18** | 11 | **11** | **0** | the mean of measured values in **survivors** (1.1852) |
| Serum creatinine | **1.83** | 8 | **0** | **8** | the mean of measured values in **non-survivors** (1.8364) |

The precision gives the creatinine imputation away. Of 299 creatinine values, only three distinct values carry two decimal places: 0.75, 1.18 and 1.83. A Fisher exact test of the imputed value against the outcome among the 19 records gives p = 1.3 × 10⁻⁵.

![Creatinine imputation](outputs/figures/01_creatinine_imputation.png)

The platelet and CPK imputations are crude but outcome-blind: imputed records die at much the same rate as measured ones (p = 0.38 and 0.50). The creatinine imputation is not. It writes the outcome into one of the two variables that a widely cited paper on this dataset identifies as sufficient on their own to predict survival.

![Imputation map](outputs/figures/02_imputation_map.png)

62 records carry at least one imputed value and 11 carry all three. Serum sodium travels with the creatinine imputations (137 with every 1.18 but one, 134 with seven of the eight 1.83s), but 134 does not reproduce any obvious summary statistic, so sodium is reported here and not treated as imputed. Two ages are recorded as 60.667, also unexplained.

---

## 2. Follow-up time predicts death because death ends follow-up

![Follow-up by outcome](outputs/figures/03_followup_by_outcome.png)

Median follow-up is **44.5 days** for patients who died and **172 days** for those who did not. Nothing clinical produces that gap. A patient who died on day 10 has `time = 10` because they died on day 10.

Repeated stratified 10-fold cross-validation (50 repeats), logistic models for `DEATH_EVENT`:

| Model | CV AUC (95% range over repeats) |
|---|---|
| Follow-up time alone | **0.831** (0.825–0.834) |
| 11 clinical variables | 0.768 (0.754–0.779) |
| 11 clinical variables + follow-up time | **0.867** (0.856–0.875) |

In the full model, each extra 30 days of follow-up multiplies the odds of death by 0.53. That coefficient is easy to read as "longer follow-up care is protective". It is the definition of the column.

**The same column hides a second problem.** A binary `DEATH_EVENT` calls every censored patient a survivor, however briefly they were seen. 43 of the 203 "survivors" were followed for under 90 days.

![Kaplan-Meier](outputs/figures/04_kaplan_meier.png)

The Kaplan-Meier estimate of survival at day 285 is **57.6%**, against the 67.9% the binary label implies. Projecting each censored patient forward under the KM curve, about **31 of the 203 "survivors" would be expected to have died** had everyone been followed to the end. A classifier trained on `DEATH_EVENT` is learning a mixture of "died" and "was not followed for long enough to be seen dying".

---

## 3. How much does the creatinine leak buy?

Measured honestly, not much, because only 6.4% of records are affected. The repair is outcome-blind and happens inside each training fold, so no test record's outcome reaches its own predictor.

| Model | As supplied | Imputation blinded |
|---|---|---|
| Creatinine + ejection fraction | 0.754 | 0.743 |
| 11 clinical variables | 0.768 | 0.763 |

Among the 19 affected records themselves, the two-variable model ranks every death above every survivor (AUC 1.000) as supplied, and 0.909 once blinded.

The size of the effect here is set by how few records were imputed, not by how harmless the method is. Applying the same mechanism to a growing share of the measured records shows what it does at scale:

![Dose-response](outputs/figures/05_leak_dose_response.png)

At half the records imputed, the two-variable model's cross-validated AUC rises from 0.734 to 0.816 without a single new measurement.

**A point that is easy to get backwards.** The fault is not that the outcome was used during imputation. A proper imputation model for a survival analysis *should* include the event indicator and the cumulative hazard (White and Royston, 2009); leaving them out biases the hazard ratio towards the null. The fault is that the outcome was used *deterministically*: every imputed survivor received exactly the survivor mean, with no draw from the conditional distribution and no imputation variance. That manufactures certainty, and the certainty is about the outcome.

---

## 4. The analysis the data supports

Time to death, censoring treated as censoring, the 91 suspected imputations set to missing and multiply imputed by chained Bayesian linear regression (40 imputations, parameter and residual draws, event indicator and Nelson-Aalen cumulative hazard included), pooled with Rubin's rules.

![Hazard ratios](outputs/figures/06_hazard_ratios.png)

| Covariate | HR, multiple imputation (95% CI) |
|---|---|
| Age, per 10 years | 1.54 (1.27–1.86) |
| Ejection fraction, per 5 points | 0.81 (0.73–0.89) |
| Serum creatinine, per doubling | 1.87 (1.41–2.48) |
| Anaemia | 1.59 (1.05–2.41) |
| High blood pressure | 1.67 (1.09–2.54) |
| Serum sodium, per 5 mEq/L | 0.84 (0.67–1.05) |
| CPK, platelets, sex, smoking, diabetes | all intervals span 1 |

The creatinine hazard ratio falls from 1.95 as supplied to 1.87 under proper imputation, the direction the leak predicts. The complete-case analysis (237 records) moves several estimates further, notably anaemia and smoking, which is what discarding a fifth of the data does to a sample this size.

**Ejection fraction violates proportional hazards** in every one of the 40 imputed datasets (median Schoenfeld p = 0.030). Splitting follow-up at day 30, its hazard ratio per 5 points is 0.93 (0.81–1.07) in the first month and **0.72 (0.63–0.83) afterwards**. Ahmad et al. (2017) reported the same pattern in the original study. The single EF hazard ratio in the table is an average over two different effects.

### Internal validation

Bootstrap optimism correction, 200 resamples inside each of 10 imputed datasets:

| | Value |
|---|---|
| Apparent Harrell's C | 0.739 |
| Optimism | 0.029 |
| **Optimism-corrected Harrell's C** | **0.710** |
| Bootstrap calibration slope | 0.84 |

A calibration slope of 0.84 means the model's predictions are about 16% too extreme for new patients and should be shrunk before any use.

![Scoreboard](outputs/figures/07_scoreboard.png)

**Read this figure carefully.** The circles are AUCs for a yes/no outcome; the diamond is Harrell's C for time to death. They are not on the same scale. Harrell's C has to order patients by *when* they die, not only *whether*, which is a harder task, and it does not reward the censoring errors that inflate the binary AUCs. The 0.710 is not a worse model than the 0.763; it is a more honest measurement of a related one.

---

## Limitations

These matter more than the findings.

- **The imputation diagnosis is an inference.** It rests on repeated values, their exact match to column and group summaries, and their precision. It is strong evidence, but nobody who prepared the file has confirmed it, and some of the 47 CPK values of 582 may be genuine.
- **The original missingness is unknown.** Multiple imputation assumes values are missing at random given the variables in the imputation model. Why these measurements were missing in 2015 is not recorded.
- **Small sample.** 96 deaths for eleven covariates is about nine events per parameter, below the usual comfort level. Intervals are wide and the calibration slope says so.
- **Internal validation only.** No external cohort exists for this file. The optimism-corrected C is the best available estimate of performance in similar patients at the same hospitals, not elsewhere.
- **Linear terms.** Continuous covariates enter linearly on the scales shown (log2 for creatinine and CPK). With this many events, flexible terms would mostly add variance.
- **One centre, one period.** 299 patients in NYHA class III and IV, aged 40 and over, admitted to two hospitals in Faisalabad between April and December 2015. Nothing here transfers to other populations without new data.

---

## Data

`data/raw/heart_failure_clinical_records_dataset.csv`, from the Kaggle dataset [Heart Failure Prediction](https://www.kaggle.com/datasets/andrewmvd/heart-failure-clinical-data), licensed **CC BY 4.0**, unchanged. The file in this repository is byte-identical to the Kaggle download (SHA-256 `9c73cea7468ff5d517801ec050fe9993da5912fce4b56f296f8df3b38dd75912`). The same data are in the UCI Machine Learning Repository, also under CC BY 4.0.

**Sources**

- Ahmad T, Munir A, Bhatti SH, Aftab M, Raza MA (2017). Survival analysis of heart failure patients: A case study. *PLoS ONE* 12(7): e0181001. https://doi.org/10.1371/journal.pone.0181001 (the original study and data)
- Chicco D, Jurman G (2020). Machine learning can predict survival of patients with heart failure from serum creatinine and ejection fraction alone. *BMC Medical Informatics and Decision Making* 20: 16. https://doi.org/10.1186/s12911-020-1023-5 (the curated version distributed on UCI and Kaggle)
- White IR, Royston P (2009). Imputing missing covariate values for the Cox model. *Statistics in Medicine* 28: 1982–1998.

---

## Repository layout

| Path | Contents |
|---|---|
| `R/00_setup.R` | paths, plotting defaults, data loader, imputation flags, AUC and C-index helpers, cross-validation |
| `R/01_audit.R` | repeated values, imputation evidence, outcome-dependence test |
| `R/02_followup_leak.R` | follow-up time as a predictor, censoring and the binary label |
| `R/03_creatinine_leak.R` | effect of the creatinine imputation, dose-response simulation |
| `R/04_survival_model.R` | multiple imputation, pooled Cox model, proportional hazards |
| `R/05_validation.R` | bootstrap optimism correction, calibration slope, scoreboard |
| `run_all.R` | reproduces everything |
| `outputs/figures/` | 7 PNGs |
| `outputs/tables/` | 14 CSVs |

Figure colours were checked for colour-vision-deficiency separation. Every figure has a corresponding CSV in `outputs/tables/`, so no result depends on reading a colour.

## Licence

Code is MIT (see `LICENSE`). The data file is CC BY 4.0 and is redistributed under that licence with the attribution above.

## AI use

I used AI coding tools (Claude, by Anthropic) to write much of the R code and this README, and I checked each result against the data myself.
