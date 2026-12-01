# Cardiorenal Risk & Trajectory Explorer

An interactive counterfactual clinical visualization dashboard built in R Shiny combining **10-Year Cardiovascular Risk (AHA PREVENT)**, **20-Year Chronic Kidney Disease Filtration Trajectories (CKD-PC)**, and **Survey-Weighted U.S. Peer Benchmarks (CDC NHANES 2017--2023)**.

Live Deployment: `https://ryan-attwood.shinyapps.io/App-for-706/`

---

## 1. Installation & Running from a Clean Clone

### Prerequisites
* **R:** Version `4.3.0` or higher (tested on R `4.4.x` / `4.5.x`)
* **RStudio** (optional, recommended) or a system terminal with `Rscript`
* **Git**

### Step-by-Step Setup

1. **Clone the repository and enter the project directory:**
   ```bash
   git clone <YOUR-GITHUB-REPO-URL> cardiorenal-explorer
   cd cardiorenal-explorer
   ```

2. **Restore pinned package dependencies via `renv`:**
   All R package versions and their transitive dependencies are pinned in `renv.lock`. From an R console launched inside the repository root (or via terminal), run:
   ```bash
   Rscript -e "if (!requireNamespace('renv', quietly = TRUE)) install.packages('renv', repos = 'https://cloud.r-project.org'); renv::restore(prompt = FALSE)"
   ```

3. **Verify the required data artifacts are present:**
   Confirm that both pre-computed NHANES files exist in the root directory alongside `app.R`:
   * `nhanes_quantiles.rds`
   * `nhanes_analytic_cohort.rds`
   *(See [Section 2: Data Sources & Preparation](#2-data-sources--preparation) below if you wish to regenerate these files from raw CDC NHANES `.XPT` files.)*

4. **Launch the Shiny application:**
   ```bash
   Rscript -e "shiny::runApp('app.R', launch.browser = TRUE)"
   ```
   Or open `app.R` in RStudio and click **Run App**.

### Pinned Direct Runtime Dependencies
For quick reference, the application's direct package dependencies pinned in `renv.lock` are:

| Package | Pinned Version | Role in Application |
| :--- | :--- | :--- |
| `shiny` | `1.10.0` | Core reactive web framework and server/UI lifecycle |
| `bslib` | `0.9.0` | Bootstrap 5 multi-page navbar (`page_navbar`), cards, and hover tooltips (`tooltip`) |
| `ggplot2` | `3.5.1` | Grammar-of-graphics trajectories, stacked cross-section bars, and density curves |
| `ggiraph` | `0.8.12` | Interactive SVG rendering, hover tooltips, and clickable year-dot selection |
| `dplyr` | `1.1.4` | Stratum filtering, biomarker transformation, and cohort aggregation |
| `tidyr` | `1.3.1` | Tabular reshaping for trajectory wedges and quantile lookups |
| `purrr` | `1.0.4` | Functional iteration across biomarker metadata (`map_dfr`, `map2_int`) |
| `preventr` | `0.12.2` | Official 10-year AHA PREVENT cardiovascular risk equations |
| `renv` | `1.1.1` | Reproducible environment and dependency lockfile management |

*(Note: Ensure `renv.lock` generated on your machine matches or updates the exact versions above via `renv::snapshot()`.)*

---

## 2. Data Sources & Preparation

### Public Source Data (CDC NHANES 2017--2023)
Peer distributions and missing-biomarker median/percentile imputations use publicly available, de-identified examination and laboratory microdata from two pooled cycles of the **CDC National Health and Nutrition Examination Survey (NHANES)**:
1. **2017--March 2020 Pre-Pandemic Cycle (`P_*` files):** `P_DEMO.XPT`, `P_BMX.XPT`, `P_BPXO.XPT`, `P_TCHOL.XPT`, `P_HDL.XPT`, `P_GHB.XPT`, `P_BIOPRO.XPT`, `P_ALB_CR.XPT`, `P_DIQ.XPT`
2. **August 2021--August 2023 Cycle (`*_L` files):** `DEMO_L.XPT`, `BMX_L.XPT`, `BPXO_L.XPT`, `TCHOL_L.XPT`, `HDL_L.XPT`, `GHB_L.XPT`, `BIOPRO_L.XPT`, `ALB_CR_L.XPT`, `DIQ_L.XPT`

Raw `.XPT` transport files are publicly downloadable directly from the CDC NCHS portal: `https://wwwn.cdc.gov/nchs/nhanes/`.

### How the `.rds` Artifacts Are Constructed
Both pre-processed files (`nhanes_analytic_cohort.rds` and `nhanes_quantiles.rds`) are included in the repository so the app runs out-of-the-box from a clean clone. To rebuild them from raw `.XPT` files:

1. **Cohort Harmonization & Survey Weight Pooling:**
   * Merge component files within each cycle on respondent sequence number (`SEQN`) and restrict to non-pregnant adults aged $30\text{--}79\text{ years}$ (matching the validated age range of AHA PREVENT).
   * Harmonize mobile examination center (MEC) weights across the $3.2\text{-year}$ pre-pandemic period (`WTMECPRP`) and the $2.0\text{-year}$ 2021--2023 cycle (`WTMEC2YR`) into a pooled weight `WT_POOL` proportional to cycle duration ($\frac{3.2}{5.2} \times \text{WTMECPRP}$ and $\frac{2.0}{5.2} \times \text{WTMEC2YR}$).
2. **Derived Biomarkers & Stratification Variables:**
   * `bmi`: Body Mass Index (`BMXBMI`, $\text{kg/m}^2$).
   * `sbp`: Mean oscillometric systolic blood pressure across up to three readings (`BPXOSY1`--`BPXOSY3`, $\text{mmHg}$).
   * `non_hdl`: Total cholesterol (`LBXTC`) minus HDL cholesterol (`LBDHDD`, $\text{mg/dL}$).
   * `hba1c`: Glycohemoglobin (`LBXGH`, $\%$).
   * `egfr`: Computed from serum creatinine (`LBXSCR`), age, and sex via the race-free **2021 CKD-EPI Creatinine Equation** ($\text{mL/min/1.73 m}^2$).
   * `uacr`: Urine albumin-to-creatinine ratio (`URDACT`, $\text{mg/g}$).
   * Stratification keys: `age_grp` (`"30-39"`, `"40-49"`, `"50-59"`, `"60-69"`, `"70-79"`), `sex` (`"Male"`, `"Female"`), and `dm_status` (`"No Diabetes"`, `"Prediabetes"`, `"Diabetes"`, classified using self-reported `DIQ010` and `HbA1c` cutpoints at $5.7\%$ and $6.5\%$).
3. **Exported Artifacts:**
   * `nhanes_analytic_cohort.rds`: Participant-level harmonized table (`age_grp`, `sex`, `dm_status`, `WT_POOL`, and the 6 continuous biomarkers) used for live survey-weighted kernel density estimation and ordinal peer percentile calculation.
   * `nhanes_quantiles.rds`: Pre-aggregated stratum lookup table storing unweighted peer counts (`n_unweighted`) and survey-weighted percentiles (`p10`, `p25`, `p50`, `p75`, `p90`) for every `(age_grp, sex, dm_status, biomarker)` cell, used to impute missing (`Unknown`) labs and construct $10\text{th}\text{--}90\text{th}$ percentile epistemic uncertainty bands.

*(If your repository includes the preprocessing script, e.g., `scripts/prepare_nhanes.R`, run `Rscript scripts/prepare_nhanes.R` to regenerate both `.rds` files in the project root.)*

---

## 3. Architecture Overview

### Main Application Components
The single-file Shiny architecture (`app.R`) is organized into four modular layers:

1. **Data & Stratum Lookup Layer (Section 1 & Section 6 Reactives):**
   Loads `nhanes_quantiles.rds` and `nhanes_analytic_cohort.rds` once at startup into memory. Per-panel reactive factories (`make_profile_reactives()`) filter peers dynamically by `(age_decade, sex, dm_status)` and cache survey-weighted density curves via `bindCache()`.
2. **Clinical Prediction & Attribution Engine (Section 2 & Section 3):**
   * `calc_ckdepi_2021()`: Converts serum creatinine ($\text{mg/dL}$) to race-free eGFR ($\text{mL/min/1.73 m}^2$).
   * `calc_ascvd_10yr()`: Computes 10-year atherosclerotic cardiovascular disease probability via `preventr::estimate_risk()` (with a smooth log-odds fallback when sliders exceed strict `preventr` bounds such as $\text{BMI} \ge 40\text{ kg/m}^2$), then applies randomized trial relative risk multipliers ($0.86$) for SGLT2i and GLP-1 RA therapies.
   * `ascvd_breakdown()`: Evaluates all $2^6 = 64$ counterfactual coalitions between an idealized physiological reference profile and the active profile to compute exact **Shapley value attributions** that sum cleanly to total risk via largest-remainder rounding (`round_risk_components()`).
   * `calc_egfr_slopes()`: Computes 20-year chronic kidney filtration loss decomposed into normal aging ($-0.85\text{ mL/min/yr}$) plus excess annual penalties from elevated systolic BP, HbA1c, and albuminuria (`uACR`), attenuated by ACEi/ARB, SGLT2i, and GLP-1 RA multipliers.
3. **Reusable Control Deck & Clinical Guidance UI (Section 4):**
   `build_control_deck(prefix)` generates a 4-column interactive control deck beneath every view featuring static CSS linear-gradient slider tracks (`make_track_gradient()`) mapped to Viridis clinical zones (Yellow = Normal/Safe, Teal = Borderline/Elevated, Purple = High Risk), live dynamic classification pills (`classify_biomarker_status()`), `Unknown` lab imputation toggles, and full-slider/badge `bslib::tooltip()` plain-language definitions.
4. **Multi-Page Counterfactual Visualization Views (Section 5):**
   Built on `bslib::page_navbar()` with an entry Splash Gate (`0. Profile Intake`) and three full-screen outcome views (`1. 10-Yr Heart & Stroke Risk`, `2. 20-Yr Kidney Projection`, and `3. U.S. Peer Benchmarks`).

### Data Flow: Source Files to Views

```text
[nhanes_quantiles.rds]        [nhanes_analytic_cohort.rds]
          |                                 |
          +----------------+----------------+
                           |
                           v
       [0. Profile Intake Splash Screen (p0_*)]
                           |
        Click "Lock Baseline & Generate My Risk Profile"
                           |
          +----------------+----------------------------------+
          |                                                   |
          v                                                   v
[comparison_baseline()]                     [Independent Panel Profiles: p1, p2, p3]
(Shared Factual Anchor)                                       |
          |                                  +----------------+----------------+
          |                                  |                                 |
          |                        [resolved_fast()]                 [cached_densities()]
          |                    (60fps Instant Status Pills)        (bindCache by Stratum)
          |                                  |                                 |
          |                           debounce(180ms)                          |
          |                                  |                                 |
          |                                  v                                 |
          |                        [resolved_plot()]                           |
          |                                  |                                 |
          +-----------------+----------------+----------------+----------------+
                            |                                 |
          +-----------------+----------------+                |
          v                                  v                v
[View 1: 10-Yr ASCVD Risk]       [View 2: 20-Yr Kidney]     [View 3: NHANES Peers]
- 10x10 Person Icon Grid         - Chart 2A: 20-Yr Ribbon   - 6-Facet Viridis Density
- Baseline vs Current Strip      - Clickable Year Dots <--> - Ordinal Peer Percentiles
- Exact 2^6 Shapley Cards        - Chart 2B: Year X Bars    - Dashed Baseline Ghost Curve
```

* **Dual-Speed Reactive Pipeline (Anti-Flashing):** Moving any slider updates `resolved_fast()` immediately so text status pills next to slider labels respond at 60fps, while `resolved_plot()` debounces updates by `180ms` before triggering heavy `ggiraph` SVG rebuilds. Combined with `bindCache()` on NHANES kernel densities, this eliminates mid-drag screen flashing.

### How the Views Are Linked
1. **Gated Intake-to-Explorer Initialization (`p0` $\rightarrow$ `comparison_baseline` + `p1`/`p2`/`p3`):**
   On session launch, Tabs 1--3 are hidden via `bslib::nav_hide()` and downstream reactives pause behind `req(profile_initialized())`. Clicking **Lock Baseline & Generate My Risk Profile** snapshots the user's intake values into `comparison_baseline()`, copies those initial settings into the control decks of Tabs 1, 2, and 3, reveals all tabs (`nav_show()`), and navigates to Tab 1.
2. **Shared Counterfactual Baseline Across Independent Decks:**
   Each outcome tab (`p1`, `p2`, `p3`) operates its own local "What-If" control deck so exploring extreme scenarios on one page never triggers hidden cross-tab reactive loops. However, **all three views link back to the shared `comparison_baseline()`**:
   * **Tab 1** compares active ASCVD risk against `comparison_baseline()` in the 3-card comparison strip (`Intake / Locked Baseline`, `Current Setting`, and `Difference`).
   * **Tab 2** plots `Comparison Baseline` (dotted trajectory line in Chart 2A and left bar in Chart 2B) side-by-side against `Current Setting`.
   * **Tab 3** overlays a dashed `Baseline Peer Curve` ghost outline whenever the user changes Age decade, Sex, or Blood Sugar Status away from `comparison_baseline()`.
   * Every outcome tab provides **Reset Page to Baseline** (snapping that page's sliders back to `comparison_baseline()`) and **Save Current as New Baseline** (updating `comparison_baseline()` across all views).
3. **Bidirectional Brushing & Linking Within Tab 2 (Chart 2A $\leftrightarrow$ Year Slider $\leftrightarrow$ Chart 2B):**
   Clicking any interactive year point (`data_id = "year:X"`) on any of the three curves in **Chart 2A** triggers a custom JavaScript listener (`ckd_year_click`) that updates the `slice_yr` slider (`1`--`20`). Moving `slice_yr` (either directly or via plot click) simultaneously updates the vertical dashed slice marker on **Chart 2A**, the **Exact Projected eGFR at Year X** numeric banner, and the **Chart 2B** stacked bar decomposition of Remaining vs. Lost Kidney Function.

---

## 4. Tagged Releases

This repository maintains tagged Git releases marking key milestones in our iterative design and evaluation process:

* **`v0.1.0-pilot` — Usability Study Prototype:**
  The gated multi-page prototype evaluated during moderated think-aloud usability testing with pilot participants (`BMI706_Megan_Eval` and `BMI706_Note_Srinidhi`).
* **`v1.0.0` — Final Post-Evaluation Release:**
  Incorporates all technical and usability improvements motivated by pilot feedback, including:
  * Independent per-tab reactive state + `180ms` plot debouncing + `bindCache()` NHANES density caching to eliminate SVG re-render flashing.
  * Full-slider, label, and status-badge hover tooltips (`bslib::tooltip`) providing plain-English definitions of clinical terms (`ASCVD`, `eGFR`, `uACR`, `Non-HDL-C`, `HbA1c`, and protective medications) with auto-hide on pointer drag.
  * Prominent side-by-side **Locked Baseline vs. Current Setting** comparison cards and one-click **Reset Page to Baseline** controls.
  * Interactive hover/click nodes across all three renal projection curves (`Healthy`, `Comparison Baseline`, `Current`) and redesigned solid-vs-faded **Remaining vs. Lost Kidney Function** bars in Chart 2B.
  * Survey-weighted ordinal **Peer Percentiles** (`XXth pct`) and dashed baseline reference curves when demographic strata change on Tab 3.

To inspect or run a specific release tag locally:
```bash
git fetch --tags
git checkout v0.1.0-pilot   # Or: git checkout v1.0.0
```

---

## 5. AI Use Statement

In accordance with course policy, we disclose the following use of generative AI tools during project development:

* **Tools Used:**
  * **Google Gemini (Gemini 3 Flash / Pro Web)** 
* **How AI Tools Were Used:**
  * **UI/UX Prototyping & Styling:** Assisting with `bslib::page_navbar()` layout structure, custom CSS linear gradients for static Viridis risk-zone slider tracks (`.irs-line`), Bootstrap hover tooltip integration, and JavaScript event listeners for `ggiraph` year-dot clicking and tooltip dismissal during slider drag.
  * **Reactive Architecture & Debugging:** Diagnosing `rsconnect` Quarto auto-detection deployment errors, refactoring cross-tab observers into independent panel profiles with `debounce()` and `bindCache()` to resolve screen flashing observed during pilot testing, and implementing largest-remainder Shapley rounding (`round_risk_components()`).
  * **Usability Synthesis & Documentation:** Summarizing themes across moderated usability session notes into actionable UI changes and drafting initial structure for repository documentation.
* **Human Oversight & Verification:**
  All clinical risk equations (2021 CKD-EPI, AHA PREVENT via `preventr`, and CKD-PC slope parameterizations), NHANES survey-weight pooling logic, study moderation protocols, usability evaluations, and final visual design decisions were reviewed, tested, and verified by the project team.
* **Coding Agent Instruction Files:**
  Any instruction files used to configure coding agents (such as `CLAUDE.md` or `AGENTS.md`, if applicable) are committed directly to the root of this repository.

---

## 6. Third-Party Libraries & Licenses

All third-party R packages and bundled client-side libraries used in this project are strictly **open-source**:

### R Packages (Runtime & Data Preparation)

| Library | Source / URL | License | Usage |
| :--- | :--- | :--- | :--- |
| **R (Base)** | `https://www.r-project.org/` | `GPL-2` / `GPL-3` | Core statistical computing runtime |
| **shiny** | `https://cran.r-project.org/package=shiny` | `GPL-3` | Reactive web application framework |
| **bslib** | `https://cran.r-project.org/package=bslib` | `MIT` | Bootstrap 5 UI components, navbar, cards, and tooltips |
| **ggplot2** | `https://cran.r-project.org/package=ggplot2` | `MIT` | Static plot construction for trajectories, bars, and densities |
| **ggiraph** | `https://cran.r-project.org/package=ggiraph` | `GPL-3` | Interactive SVG rendering and hover/click bindings |
| **dplyr** | `https://cran.r-project.org/package=dplyr` | `MIT` | Data manipulation and stratum filtering |
| **tidyr** | `https://cran.r-project.org/package=tidyr` | `MIT` | Data tidying and pivoting |
| **purrr** | `https://cran.r-project.org/package=purrr` | `MIT` | Functional programming utilities |
| **preventr** | `https://cran.r-project.org/package=preventr` | `MIT` | Implementation of the AHA PREVENT cardiovascular risk equations |
| **renv** | `https://cran.r-project.org/package=renv` | `MIT` | Dependency pinning and reproducible `renv.lock` management |
| **haven** *(Data Prep)* | `https://cran.r-project.org/package=haven` | `MIT` | Reading raw CDC NHANES SAS Transport (`.XPT`) files |
| **Hmisc** / **survey** *(Data Prep, if used)* | `https://cran.r-project.org/package=survey` | `GPL-2` / `GPL-3` | Survey-weighted quantile estimation for NHANES reference tables |

### Bundled Front-End Assets (via `shiny` & `bslib`)

| Asset | Bundled By | License | Usage |
| :--- | :--- | :--- | :--- |
| **Bootstrap 5** | `bslib` | `MIT` | Responsive grid layout, cards, badges, and tooltip popovers |
| **Ion.RangeSlider** | `shiny` | `MIT` | Interactive slider inputs customized with static risk-zone CSS tracks |
| **Font Awesome Free** | `shiny::icon()` / `fontawesome` | `CC BY 4.0` (Icons) / `MIT` (Code) | Person icons (`10x10` array) and info/reset UI icons |