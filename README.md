 # ICH E9(R1) Clinical Estimand & Sensitivity Simulator

[![Shiny App](https://img.shields.io/badge/Shiny-Live_Demo-blue?logo=r&style=for-the-badge)](https://barath-raju.shinyapps.io/e9r1-estimand-explorer/)
[![Documentation](https://img.shields.io/badge/Data_Dictionary-PDF-green?style=for-the-badge)](docs/data_dictionary.pdf)
[![R](https://img.shields.io/badge/R-4.3%2B-276DC3?logo=r&style=for-the-badge)](https://www.r-project.org/)

An interactive biostatistics and regulatory data science application demonstrating **ICH E9(R1) estimands**, **MMRM longitudinal modeling**, and **dynamic tipping point sensitivity analysis** for Phase III clinical trials.

### 🔗 Live Deployment
Explore the deployed application on shinyapps.io:  
**[https://barath-raju.shinyapps.io/e9r1-estimand-explorer/](https://barath-raju.shinyapps.io/e9r1-estimand-explorer/)**




# `e9r1-estimand-explorer`
### Interactive ICH E9(R1) Clinical Estimand & Sensitivity Simulator

[![R-CMD-check](https://img.shields.io/badge/R%20Package-mmrm%20v0.3+-blue.svg)](https://cran.r-project.org/package=mmrm)
[![CDISC-Aligned](https://img.shields.io/badge/CDISC-ADaM%20BDS-green.svg)](https://www.cdisc.org/standards/foundational/adam)
[![ICH E9(R1)](https://img.shields.io/badge/Guideline-ICH%20E9(R1)-orange.svg)](https://www.ich.org/page/efficacy-guidelines)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

An audit-ready, interactive clinical trial simulation and statistical modeling workbench built in **R** (`shiny`, `bslib`, `mmrm`, `emmeans`, `plotly`). 

This platform bridges the gap between regulatory biostatistics and interactive reporting by evaluating how different **ICH E9(R1) Intercurrent Event (ICE)** handling strategies and **Missing-Not-At-Random (MNAR) Tipping Point** assumptions alter primary efficacy conclusions in longitudinal clinical trials.

---

## 📌 Clinical & Regulatory Background

Under the **ICH E9(R1) Addendum on Estimands and Sensitivity Analysis in Clinical Trials**, study protocols must pre-specify an estimand framework defining the treatment effect of interest in the presence of Intercurrent Events (ICEs).

In chronic disease indications (e.g., Immunology, Metabolic Disorders, Oncology symptom scores), two common intercurrent events frequently complicate longitudinal repeated-measures evaluations:
1. **Adverse Events (AEs)** prompting early drug discontinuation.
2. **Rescue Medication Intake** (concomitant therapy initiated due to lack of efficacy).

This repository simulates a randomized, double-blind, 24-week parallel-group trial ($N = 300$, randomized 1:1 to Active Drug vs. Placebo) with repeated visits at Baseline, Week 4, 8, 12, 16, and 24, evaluating:
* **Treatment-Policy Strategy:** Evaluates real-world effectiveness by analyzing all post-randomization observations regardless of treatment adherence or rescue therapy.
* **While-on-Treatment Strategy:** Evaluates biological efficacy purely during treatment persistence by censoring observations occurring on or after ICE occurrence.
* **Tipping Point Sensitivity Analysis:** Assesses departure from Missing At Random (MAR) assumptions by systematically imposing a progressive penalty ($\delta \in [0, 5]$) on patients discontinuing active treatment.

---

## 📊 Statistical Methodology

### 1. Mixed Model for Repeated Measures (MMRM)
At each scheduled post-baseline visit $j \in \{1, 2, 3, 4, 5\}$, change from baseline ($\text{CHG}_{ij} = \text{AVAL}_{ij} - \text{BASE}_i$) is modeled using restricted maximum likelihood (REML):

$$\text{CHG}_{ij} = \beta_0 + \beta_1 \cdot \text{BASE}_i + \alpha_{\text{ARM}(i)} + \tau_j + (\alpha \times \tau)_{\text{ARM}(i), j} + \epsilon_{ij}$$

where:
* $\text{BASE}_i$ is the baseline covariate for subject $i$.
* $\alpha_{\text{ARM}(i)}$ is the fixed effect of randomized treatment.
* $\tau_j$ is the fixed effect of nominal visit.
* $(\alpha \times \tau)_{\text{ARM}(i), j}$ is the treatment-by-visit interaction.
* $\boldsymbol{\epsilon}_i = (\epsilon_{i1}, \dots, \epsilon_{i5})^\top \sim \mathcal{N}(\mathbf{0}, \boldsymbol{\Sigma})$ with an **unstructured covariance matrix** ($\boldsymbol{\Sigma}$), estimated using Kenward-Roger / Satterthwaite adjusted degrees of freedom via the pharmaverse standard `mmrm` package.

### 2. Treatment Contrast Extraction
Least-Squares Means (LS Means) and pairwise contrasts at the primary endpoint (Week 24) are computed using `emmeans`:

$$\hat{\theta}_{\text{W24}} = \hat{\mu}_{\text{Active, W24}} - \hat{\mu}_{\text{Placebo, W24}}$$

Confidence intervals at user-specified confidence levels ($1 - \alpha$) and two-sided p-values are calculated dynamically.

### 3. Tipping Point Sensitivity Scan (MNAR)
For patients on the Active Drug arm with documented treatment discontinuation due to adverse events (`ICE_AE == TRUE`), a non-negative penalty $\delta$ is applied to their outcomes:

$$\text{CHG}_{ij}^* = \text{CHG}_{ij} + \delta, \quad \delta \in [0.0, 5.0]$$

The MMRM is refit across the grid of $\delta$ values to detect the critical inflection threshold where the primary endpoint contrast ceases to maintain statistical significance ($p \ge 0.05$).

---

## 📂 Repository Architecture

```text
e9r1-estimand-explorer/
├── .github/
│   └── workflows/
│       └── r-ci.yml                 # Automated CI/CD syntax and linting checks
├── data/
│   ├── simulate_trial.R             # Generates synthetic AR-1 longitudinal trial data
│   └── trial_data.rds               # Simulated trial dataset (N = 300, 1800 rows)
├── docs/
│   └── data_dictionary.pdf          # Regulatory data dictionary & BDS specification
├── R/
│   ├── mod_mmrm_analysis.R          # MMRM model fitting & LS means contrast engine
│   └── mod_tipping_point.R          # Tipping point grid scanner across delta parameters
├── app.R                            # Interactive R Shiny application (bslib + plotly)
├── e9r1-estimand-explorer.Rproj     # RStudio Project configuration
├── renv.lock                        # Locked library environment for 100% reproducibility
└── README.md                        # Documentation, theory, and quick-start guide
```

---

## 📑 Clinical Data Dictionary

The simulated dataset follows **CDISC ADaM BDS (Basic Data Structure)** naming conventions:

| Variable | Type | Core | Variable Label | Description / Derivation |
| :--- | :--- | :--- | :--- | :--- |
| `USUBJID` | Char | Req | Unique Subject Identifier | Subject ID format `SUBJ-XXXX` (1 to 300) |
| `ARM` | Char | Req | Description of Planned Arm | `Active Drug` vs. `Placebo` (1:1 allocation) |
| `BASE` | Num | Req | Baseline Analysis Value | Measured score at Baseline (`AVISITN == 0`) |
| `AVISIT` | Char | Req | Analysis Visit | `Baseline`, `Week 4`, `Week 8`, `Week 12`, `Week 16`, `Week 24` |
| `AVISITN` | Num | Req | Analysis Visit (Numeric) | Visit index: 0, 1, 2, 3, 4, 5 (Primary endpoint at 5) |
| `AVAL` | Num | Req | Analysis Value | Measured continuous efficacy/symptom score |
| `CHG` | Num | Req | Change from Baseline | Derived as `AVAL - BASE` |
| `ICE_AE_VISIT` | Num | Perm | Visit of Discontinuation due to AE | Visit index where subject discontinued drug; `NA` if completed |
| `ICE_RESCUE_VISIT` | Num | Perm | Visit of Rescue Medication Intake | Visit index where rescue therapy began; `NA` if never taken |
| `ICE_AE` | Log | Req | Post-Discontinuation AE Flag | `TRUE` if `AVISITN >= (ICE_AE_VISIT - 1)`; else `FALSE` |
| `ICE_RESCUE` | Log | Req | Post-Rescue Therapy Flag | `TRUE` if `AVISITN >= (ICE_RESCUE_VISIT - 1)`; else `FALSE` |

> *A printable PDF version of the formal specification is available in the [`docs/`](docs/data_dictionary.pdf) directory.*

---

## 🚀 Quick Start & Local Execution

### Prerequisites
* **R version $\ge$ 4.3.0**
* **RStudio Desktop** (recommended) or VS Code with R extension

### 1. Clone the Repository
```bash
git clone https://github.com/your-username/e9r1-estimand-explorer.git
cd e9r1-estimand-explorer
```

### 2. Restore Package Environment
Launch R or RStudio in the project root directory and restore the locked dependency environment:
```r
renv::restore()
```

### 3. Launch the Interactive App
Run the Shiny dashboard directly from the R console:
```r
shiny::runApp()
```

---

## 🛠 Tech Stack

* **Core Language:** R (v4.3+)
* **Clinical Statistical Engines:** `mmrm` (Restricted Maximum Likelihood), `emmeans` (LS Means Contrasts)
* **Frontend & Visualization:** `shiny`, `bslib` (Bootstrap 5), `plotly`, `ggplot2`, `DT`
* **Data Manipulation & Simulation:** `dplyr`, `tidyr`, `MASS`
* **Environment Governance:** `renv`

---

## 📜 Regulatory Standards Compliance
* **ICH E9:** *Statistical Principles for Clinical Trials*
* **ICH E9(R1):** *Addendum on Estimands and Sensitivity Analysis in Clinical Trials to the Guideline on Statistical Principles for Clinical Trials*
* **CDISC ADaM BDS:** *Analysis Data Model Implementation Guide (Basic Data Structure)*

---

## 👤 Author & Contact
* **Biostatistics & Statistical Programming Portfolio Project**
