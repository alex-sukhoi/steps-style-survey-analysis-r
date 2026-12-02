# STEPS-style survey analysis in R

Design-based estimation of noncommunicable disease (NCD) risk factors from a complex household survey: **sampling weights, strata and primary sampling units (PSUs), weighted prevalence with 95% confidence intervals, age standardisation, and a comparison of two survey waves**. The workflow follows the structure of a WHO STEPS survey report and is demonstrated on public US NHANES data (2017–2018 vs August 2021–August 2023), adults aged 18–69.

![Weighted prevalence by wave and sex](figures/prevalence_by_wave_sex.png)

## What the script does

| Step | Method |
|---|---|
| Data | Downloads NHANES demographics, body measures, smoking, blood pressure and cholesterol files for two cycles (direct from CDC, falling back to `nhanesA`) |
| Indicators | STEPS-style definitions: current smoking (Step 1); overweight, obesity, raised blood pressure (Step 2); raised total cholesterol (Step 3) |
| Survey design | `svydesign(ids = ~psu, strata = ~stratum, weights = ..., nest = TRUE)`; **interview weight for Step 1 and examination weight for Step 2/3**, mirroring the separate STEPS weights; domains taken with `subset()` *after* the design is defined, so standard errors stay correct |
| Prevalence | `svyciprop()` (logit 95% CI) by wave × sex and wave × age group, with unweighted n |
| Age standardisation | `svystandardize()` to the WHO World Standard Population (2000–2025), restricted to ages 18–69 |
| Wave comparison | Difference in prevalence (percentage points) with a design-based CI from `svycontrast()`, plus an age-adjusted odds ratio from survey-weighted logistic regression (`svyglm`, quasibinomial) |
| Data quality | Sample sizes and % missing among the eligible respondents for each step |

Blood pressure is the mean of the 2nd and 3rd readings, as in STEPS. Raised total cholesterol uses ≥ 5.0 mmol/L.

## Results (adults 18–69)

**Weighted prevalence, % (95% CI)**

| label | sex | 2017-2018 | 2021-2023 |
|---|---|---|---|
| Current tobacco smoking | Men | 20.4 (17.4-23.8) | 18.7 (16.0-21.6) |
| Current tobacco smoking | Women | 16.5 (13.5-20.0) | 12.6 (10.4-15.1) |
| Current tobacco smoking | Both sexes | 18.4 (15.6-21.6) | 15.6 (13.3-18.2) |
| Obese (BMI >= 30) | Men | 42.6 (36.9-48.5) | 38.7 (34.9-42.7) |
| Obese (BMI >= 30) | Women | 41.8 (37.1-46.6) | 41.7 (36.8-46.9) |
| Obese (BMI >= 30) | Both sexes | 42.2 (38.2-46.3) | 40.2 (36.2-44.4) |
| Overweight or obese (BMI >= 25) | Men | 76.2 (71.9-80.0) | 73.3 (69.7-76.6) |
| Overweight or obese (BMI >= 25) | Women | 68.5 (64.3-72.5) | 69.3 (65.0-73.2) |
| Overweight or obese (BMI >= 25) | Both sexes | 72.3 (68.8-75.4) | 71.2 (67.6-74.6) |
| Raised BP (SBP >= 140 or DBP >= 90) | Men | 16.5 (13.9-19.5) | 13.5 (11.2-16.1) |
| Raised BP (SBP >= 140 or DBP >= 90) | Women | 12.2 (10.0-14.7) | 11.0 (9.3-13.1) |
| Raised BP (SBP >= 140 or DBP >= 90) | Both sexes | 14.3 (12.5-16.4) | 12.3 (10.6-14.2) |
| Raised total cholesterol (>= 5.0 mmol/L) | Men | 40.0 (35.3-44.8) | 41.1 (37.8-44.4) |
| Raised total cholesterol (>= 5.0 mmol/L) | Women | 44.6 (39.4-49.8) | 42.6 (39.4-45.9) |
| Raised total cholesterol (>= 5.0 mmol/L) | Both sexes | 42.3 (38.2-46.5) | 41.9 (39.1-44.7) |

**Age-standardised prevalence, % (95% CI), WHO World Standard Population**

| label | sex | 2017-2018 | 2021-2023 |
|---|---|---|---|
| Current tobacco smoking | Men | 20.9 (17.8-24.0) | 18.4 (15.9-21.0) |
| Current tobacco smoking | Women | 17.1 (13.7-20.5) | 11.8 (9.8-13.8) |
| Overweight or obese (BMI >= 25) | Men | 74.6 (71.1-78.1) | 71.9 (68.6-75.3) |
| Overweight or obese (BMI >= 25) | Women | 67.4 (63.5-71.2) | 67.5 (63.9-71.2) |
| Obese (BMI >= 30) | Men | 41.9 (36.5-47.3) | 37.9 (34.3-41.5) |
| Obese (BMI >= 30) | Women | 41.2 (37.0-45.3) | 40.4 (35.8-45.1) |
| Raised BP (SBP >= 140 or DBP >= 90) | Men | 14.8 (12.4-17.2) | 12.0 (10.3-13.8) |
| Raised BP (SBP >= 140 or DBP >= 90) | Women | 9.8 (8.3-11.2) | 9.1 (7.8-10.4) |
| Raised total cholesterol (>= 5.0 mmol/L) | Men | 39.1 (35.3-42.9) | 39.8 (36.7-42.9) |
| Raised total cholesterol (>= 5.0 mmol/L) | Women | 40.6 (36.7-44.5) | 39.3 (35.9-42.6) |

**Change between waves** – difference in percentage points (95% CI) and age-adjusted odds ratio for 2021–2023 vs 2017–2018

| label | sex | difference | odds_ratio | p |
|---|---|---|---|---|
| Current tobacco smoking | Men | -1.8 (-5.6 to +2.1) | 0.89 (0.69-1.15) | 0.354 |
| Current tobacco smoking | Women | -3.9 (-7.5 to -0.2) | 0.73 (0.54-0.99) | 0.042 |
| Current tobacco smoking | Both sexes | -2.8 (-6.3 to +0.7) | 0.81 (0.63-1.05) | 0.106 |
| Overweight or obese (BMI >= 25) | Men | -2.9 (-7.8 to +2.0) | 0.84 (0.64-1.11) | 0.208 |
| Overweight or obese (BMI >= 25) | Women | +0.7 (-4.6 to +6.1) | 1.03 (0.80-1.32) | 0.817 |
| Overweight or obese (BMI >= 25) | Both sexes | -1.0 (-5.4 to +3.4) | 0.94 (0.75-1.17) | 0.565 |
| Obese (BMI >= 30) | Men | -3.9 (-10.3 to +2.6) | 0.85 (0.64-1.12) | 0.235 |
| Obese (BMI >= 30) | Women | -0.0 (-6.4 to +6.4) | 1.00 (0.76-1.31) | 0.987 |
| Obese (BMI >= 30) | Both sexes | -1.9 (-7.3 to +3.4) | 0.92 (0.73-1.16) | 0.464 |
| Raised BP (SBP >= 140 or DBP >= 90) | Men | -3.0 (-6.5 to +0.4) | 0.78 (0.59-1.04) | 0.089 |
| Raised BP (SBP >= 140 or DBP >= 90) | Women | -1.1 (-3.9 to +1.6) | 0.92 (0.72-1.18) | 0.489 |
| Raised BP (SBP >= 140 or DBP >= 90) | Both sexes | -2.0 (-4.5 to +0.4) | 0.84 (0.69-1.03) | 0.090 |
| Raised total cholesterol (>= 5.0 mmol/L) | Men | +1.1 (-4.2 to +6.4) | 1.03 (0.82-1.30) | 0.780 |
| Raised total cholesterol (>= 5.0 mmol/L) | Women | -1.9 (-7.6 to +3.7) | 0.92 (0.72-1.17) | 0.481 |
| Raised total cholesterol (>= 5.0 mmol/L) | Both sexes | -0.4 (-5.1 to +4.2) | 0.97 (0.80-1.18) | 0.765 |

**Sample and missing data** (missing % among interviewed adults for Step 1, among examined adults for Step 2/3)

| wave | adults_interviewed | adults_examined | pct_missing_smoker | pct_missing_overweight_examined | pct_missing_raised_bp_examined | pct_missing_raised_chol_examined |
|---|---|---|---|---|---|---|
| 2017-2018 | 4810 | 4572 | 0 | 1.3 | 12.4 | 6.5 |
| 2021-2023 | 6414 | 5044 | 0.4 | 1.4 | 3.3 | 9.9 |

Full tables, including results by age group, are in [`output/`](output/).

## Caveats

- **Comparability between waves comes first.** NCHS notes that the August 2021–August 2023 cycle used an updated sample design and had lower response rates, so the weighting was evaluated further. Differences between waves should be read with this in mind; the same check (sampling frame, age range, questionnaire wording, measurement protocols) is the first step before comparing any two national surveys.
- **Raised blood pressure is defined by measurement only.** A full STEPS indicator also counts people taking blood-pressure medication; that item is not harmonised across these two NHANES cycles, so it is left out here.
- NHANES design variables are masked pseudo-strata and pseudo-PSUs released for variance estimation.
- This is a methods demonstration on public data, not an epidemiological report on the US population.

## Adapting it to a STEPS dataset

STEPS data sets contain PSU, stratum and step-specific weights (Step 1, Step 2, Step 3). Replace the loader in section 1, map those variables to `psu`, `stratum` and the two or three weights in section 3, and use the STEPS indicator definitions from the WHO STEPS Surveillance Manual. Everything downstream (prevalence tables, age standardisation, wave comparison, figure) works unchanged.

## How to run

```r
# R >= 4.1; installs survey, dplyr, tidyr, ggplot2, haven, nhanesA, svglite if missing
source("analysis.R")
```

Raw files are cached in `data_raw/` (not tracked). Run time is under a minute. Package versions used are in [`output/sessionInfo.txt`](output/sessionInfo.txt).

## Author

Oleksii Sukhoi – research statistician (population health surveys, epidemiology, psychometrics).
[LinkedIn](https://www.linkedin.com/in/oleksii-sukhoi-4b60161a7/) · [Google Scholar](https://scholar.google.com/citations?user=43OiPK4AAAAJ&hl=en) · [GitHub](https://github.com/alex-sukhoi)

Data: National Center for Health Statistics, [National Health and Nutrition Examination Survey](https://wwwn.cdc.gov/nchs/nhanes/) (public-use files; see the [August 2021–August 2023 overview and analytic guidelines](https://wwwn.cdc.gov/nchs/nhanes/ContinuousNhanes/OverviewBrief.aspx?Cycle=2021-2023)). License: MIT.
