# MA-678-Final-Project

**Who goes missing, and does it matter?** Correcting the average treatment effect in the ACTG 175 HIV trial with inverse probability weighting (IPW).

Raul Valles III · MA 678 Final Project · Fall 2026

---

## The question

ACTG 175 was a randomized trial comparing four antiretroviral regimens in adults with HIV. The outcome I care about, CD4 count at week 96, is **missing for 37.3% of patients**, and the patients we lose are mostly the ones who stopped their drug and were getting sicker.

So the question is:

> Can a model for the missingness, combined with inverse probability weighting, give an unbiased estimate of the average treatment effect of each regimen on week-96 CD4 (vs AZT alone), when patients who go off treatment are much more likely to be missing?

**Short answer:** IPW lowers every arm's mean week-96 CD4 by 10–19 cells, because the complete cases were the healthier patients. The treatment effects shrink by about 8–9 cells, which is within their uncertainty, and all three regimens still beat AZT alone. Everything rests on the missing-at-random (MAR) assumption, which can't be tested.

---

## Repository contents

```
MA-678-Final-Project/
├── README.md                     <- you are here
├── FINAL_PROJ_678.Rmd            <- the full analysis, with explanations
├── FINAL_PROJ_678.pdf            <- knitted version of the Rmd
├── actg175_ipw_analysis.R        <- the same code as a plain R script
├── R/
│   └── myboot.R                  <- bootstrap helper from my MA 685 functions
├── report/
│   ├── main.tex                  <- LaTeX write-up (Overleaf-ready)
│   └── figures/                  <- plots exported from the Rmd + the DAG
└── slides/
    └── UATE_in_ACTG175.pptx      <- class presentation
```

---

## How to run it

**1. Install the packages** (one time):

```r
install.packages(c("BART", "arm", "sandwich", "lmtest"))
```

- `BART` holds the ACTG 175 data
- `arm` is for binned residual plots
- `sandwich` and `lmtest` are for robust standard errors

`splines` ships with base R.

**2. Run the analysis.** Open `FINAL_PROJ_678.Rmd` in RStudio and knit it, or run the plain script from the repository root:

```r
source("actg175_ipw_analysis.R")
```

The only outside function used is `myboot()`, the bootstrap from my MA 685 functions file. It's included in `R/myboot.R`, so the script runs without that file. If you knit the Rmd, change its `source(...)` line to `source("R/myboot.R")`.

**3. Expect** the bootstrap chunk (`boot-run`) to take a few minutes, since it refits the missingness model 1,500 times. In the Rmd it's cached after the first run.

---

## Walkthrough of the analysis

The Rmd, the R script and the report all follow the same seven steps. Chunk names in the Rmd are in `code font`.

### 1. Data (`load`, `rename`)

The data have 2,139 patients, one row each, randomized to **AZT** (532), **AZT + ddI** (522), **AZT + ddC** (524), or **ddI** (561). I rename the raw variables and turn 0/1 codes into labeled factors. The key idea is grouping variables by *when* they were measured:

| Symbol | Meaning | Variables |
|---|---|---|
| A | Randomized arm | `arm` |
| X | Baseline covariates | baseline CD4, age, weight, Karnofsky, symptomatic, ART history, race, sex, IV drug use, MSM |
| L | Post-randomization | week-20 CD4, off treatment |
| Y | Outcome | week-96 CD4 |
| R | 1 = Y observed, 0 = missing | `R` |

Only week-96 CD4 has missing values (797 patients).

### 2. Exploring the missingness (`miss-*`)

A helper function (`pct_missing_plot`) plots the % missing for every group against the overall 37% line. What it shows:

- **Arm barely matters:** 36–40% missing in every arm.
- **Going off treatment is the big one:** 66% missing vs 21% for those who stayed on, in every arm.
- **Week-20 CD4 feeds into it:** low week-20 CD4 → more likely to stop treatment (50% vs 24%) → more likely to be missing.
- **Some baseline variables matter too:** Karnofsky score, race, and IV drug use.

**Conclusion:** the data are not MCAR. The working assumption is MAR given (A, X, L).

### 3. Randomization check (`balance-*`, `selection-*`)

- **Baseline balance:** every covariate is balanced across arms (all p > 0.3), so there's no confounding of treatment.
- **But dropping the missing patients breaks that balance.** The observed patients have higher week-20 CD4, and the shift is uneven by arm: about +15 cells in AZT vs +3 in AZT + ddI. That's the selection bias IPW corrects.

### 4. Estimand, DAG, assumptions (`p-A`)

- **Target:** the intention-to-treat effect τₐ = E[Y⁽ᵃ⁾] − E[Y⁽ᴬᶻᵀ⁾].
- **Assumptions:** consistency, NUCA (by randomization), positivity, and MAR.
- **The DAG gives two rules:**
  - Everything with an arrow into R goes in the **missingness model**.
  - Week-20 CD4 and off treatment are **mediators**, so they stay *out* of the outcome model.

### 5. Missingness models (`m1`–`m5`, `miss-compare`, `miss-or`)

Five nested logistic regressions for P(R = 1), each adding one block:

| Model | Adds | AIC | BIC |
|---|---|---|---|
| M1 | arm | 2830.8 | 2853.4 |
| M2 | + baseline covariates | 2798.2 | 2877.5 |
| M3 | + week-20 CD4 | 2790.3 | 2875.3 |
| **M4** | **+ off treatment** | **2398.7** | **2489.4** |
| M5 | + arm interactions | 2400.2 | 2524.9 |

**M4 wins and is used for the weights.** Odds ratios are for being *observed*:
- **Off treatment, OR 0.14:** going off treatment cuts the odds of being observed by 86%.
- **Non-white, OR 0.67:** 33% lower odds, even at the same health.
- **Week-20 CD4:** significant in M3 (OR 1.14) but not in M4 (1.02). It works *through* stopping treatment.

### 6. Model criticism (`binned-*`, `spline-check`, `calibration`, `weights-*`)

- **Binned residuals:** M4 is calibrated and, unlike the baseline-only M2, actually separates patients (predictions spread from about 0.21 to 0.87).
- **Splines** on week-20 CD4 and age don't improve AIC, so the linear terms are fine.
- **Positivity:** fitted probabilities range from 0.128 to 0.900.
- **Weights:** they range from 1.1 to 5.6 (median 1.28) and sum to 2,134, close to n = 2,139. The effective sample size is about 1,125.

### 7. Treatment effects (`mod-naive`, `mod-ipw`, `boot-run`, `results-table`)

The outcome model is `glm(cd4_96 ~ arm, data = data_obs, weights = obs_weight)`, with robust (sandwich) SEs plus a bootstrap that refits the whole pipeline. Differences are in mean week-96 CD4 vs AZT:

| vs AZT | Naive | IPW (SE) | 95% bootstrap CI |
|---|---|---|---|
| AZT + ddI | 53.6 | 45.1 (15.6) | (14.4, 73.7) |
| AZT + ddC | 67.2 | 58.3 (15.8) | (30.2, 88.5) |
| ddI | 41.2 | 33.0 (15.6) | (0.8, 62.8) |

---

## Limitations

- **MAR can't be tested.** The checks only measure fit to the data we have.
- **There are 76 weeks between the last CD4 measurement (week 20) and the outcome (week 96).**
- **Deaths can't be separated out.** The event variable combines AIDS, death, and a 50%+ CD4 drop. For anyone who died, IPW estimates a CD4 value they never could have had. 322 patients had an event before week 96, and 41% of them are missing.
- **Off treatment lumps together** side effects, illness, and leaving the study.

## Next steps

1. **Change the estimand** so an early event counts as the worst outcome.
2. **Rerun the IPW excluding early events.**
3. **Run g-computation or a doubly robust (AIPW) estimate** as a check on the missingness model.
4. **Do an MNAR sensitivity analysis** (delta adjustment).
5. **Fit a mixed-effects model** using all three CD4 measurements.

---

## References

- Hammer SM, et al. A trial comparing nucleoside monotherapy with combination therapy in HIV-infected adults with CD4 cell counts from 200 to 500 per cubic millimeter. *NEJM*. 1996;335(15):1081–1090.
