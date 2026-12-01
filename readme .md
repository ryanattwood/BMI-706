# Cardiorenal Risk & Trajectory Explorer

Interactive clinical visualization dashboard built in R Shiny for exploring 10-year cardiovascular risk (AHA PREVENT), 20-year kidney function trajectories (CKD-PC), and U.S. peer benchmarks (CDC NHANES 2017–2023).

**Live App:** `https://ryan-attwood.shinyapps.io/App-for-706/`

---

## 1. Install & Run (Clean Clone)

**Requirements:** R ($\ge 4.3$) and Git. Exact dependency versions are pinned below using `remotes::install_version()`.

```bash
# 1. Clone the repository
git clone https://github.com/ryanattwood/BMI-706.git
cd BMI-706

# 2. Install pinned R package versions
Rscript -e "
if (!requireNamespace('remotes', quietly = TRUE)) install.packages('remotes', repos = 'https://cloud.r-project.org')
pkgs <- c(shiny = '1.9.1', bslib = '0.8.0', ggplot2 = '3.5.1', ggiraph = '0.8.10', dplyr = '1.1.4', tidyr = '1.3.1', purrr = '1.0.2', preventr = '0.11.0')
for (p in names(pkgs)) remotes::install_version(p, version = pkgs[[p]], repos = 'https://cloud.r-project.org', upgrade = 'never')
"

# 3. Run the application
Rscript -e "shiny::runApp('app.R', launch.browser = TRUE)"
```

---

## 2. Data Sources & Preparation

The repository includes two ready-to-use files (`nhanes_analytic_cohort.rds` and `nhanes_quantiles.rds`) in the root directory, so no manual download is required to run the app.

**How data were prepared from public CDC NHANES files (`https://wwwn.cdc.gov/nchs/nhanes/`):**
1. Downloaded examination and lab `.XPT` files from the **2017–March 2020** (`P_*`) and **2021–2023** (`*_L`) cycles (Demographics, Body Measures, Blood Pressure, Cholesterol, HbA1c, Standard Biochemistry, Urine Albumin/Creatinine, and Diabetes Questionnaire).
2. Merged records by `SEQN`, restricted to non-pregnant adults aged 30–79, and pooled MEC survey weights (`WT_POOL`) proportionally across the 3.2-year and 2.0-year cycles.
3. Derived `bmi`, `sbp`, `non_hdl` (Total $-$ HDL cholesterol), `hba1c`, `egfr` (2021 CKD-EPI race-free creatinine equation), and `uacr`, grouped by `age_grp`, `sex`, and `dm_status`.
4. Saved harmonized microdata to `nhanes_analytic_cohort.rds` (for weighted density curves and peer percentiles) and pre-computed weighted percentiles (`p10`–`p90`) to `nhanes_quantiles.rds` (for `Unknown` lab median imputation and uncertainty bounds).

---

## 3. Architecture Overview

### Main Components (`app.R`)
* **Data & Caching Layer:** Loads both `.rds` files at startup, filters matched NHANES peers by `(age_grp, sex, dm_status)`, and caches survey-weighted density curves via `bindCache()`.
* **Clinical Model Engine:** Computes 2021 CKD-EPI eGFR, 10-year ASCVD risk (`preventr` + trial hazard multipliers + exact $2^6$ Shapley attribution), and 20-year CKD-PC annual eGFR decline slopes.
* **Control Deck & Guidance UI:** Generates color-coded static slider tracks (Yellow = Normal, Teal = Borderline, Purple = High Risk), live status badges, `Unknown` lab toggles, and hover tooltips (`bslib::tooltip`).
* **Views:** Built with `bslib::page_navbar()` containing a gated intake screen (`0. Profile Intake`) and three outcome tabs (`1. 10-Yr Heart & Stroke Risk`, `2. 20-Yr Kidney Projection`, `3. U.S. Peer Benchmarks`).

### Data Flow & How Views Are Linked
```text
[.rds Data Files] --> [0. Profile Intake] --(Lock Baseline)--> [comparison_baseline()]
                                                                       |
       +-------------------------------+-------------------------------+
       v                               v                               v
[1. ASCVD Risk (p1)]          [2. Kidney Projection (p2)]     [3. NHANES Peers (p3)]
10x10 Grid + Shapley Cards    20-Yr Trajectory <--> Yr Bars   6-Facet Density + %iles
```
1. **Splash Gate to Shared Baseline:** Tabs 1–3 stay hidden until the user submits **0. Profile Intake**, which saves their initial inputs into `comparison_baseline()` and initializes each tab's local sliders (`p1`, `p2`, `p3`).
2. **Independent Sliders + Shared Counterfactual Anchor:** Each tab has its own What-If slider deck (updating status pills immediately and plots after a `180ms` debounce to prevent flicker), while all three tabs compare back to `comparison_baseline()` (via Tab 1's comparison cards, Tab 2's dotted baseline curve/bar, Tab 3's dashed baseline peer curve, and each tab's **Reset Page to Baseline** / **Save Current as New Baseline** buttons).
3. **Linked Sub-Views on Tab 2:** Clicking any year dot on **Chart 2A** updates the **Select Projection Year** slider (`1`–`20`), which updates the vertical slice line, exact eGFR banner, and **Chart 2B** stacked bar breakdown.

---

## 4. Tagged Releases

* **`v0.1.0-pilot`**: Initial prototype evaluated in moderated user testing.
* **`v1.0.0`**: Final version incorporating pilot feedback (anti-flashing cache/debounce, full-slider plain-language hover tooltips, side-by-side baseline comparison cards, one-click baseline reset, all-curve hover nodes, redesigned remaining-vs-lost kidney bars, and NHANES peer percentiles).

---

## 5. AI Use Statement

* **Tools Used:** Google Gemini.
* **Usage:** Assisted with `bslib` layout/CSS slider styling, reactive debouncing/caching to fix plot flashing, `rsconnect` deployment troubleshooting, summarizing pilot usability notes, and drafting documentation. All clinical equations, data processing, and design decisions were verified by the team. Any coding agent instruction files (if used) are committed to the repository root.

---

## 6. Third-Party Libraries & Licenses

All libraries used are open-source:

| Library | Pinned Version | License | Role |
| :--- | :--- | :--- | :--- |
| `shiny` | `1.9.1` | `GPL-3` | Web application framework (bundles `Ion.RangeSlider`, `MIT`) |
| `bslib` | `0.8.0` | `MIT` | Navbar UI, cards, and tooltips (bundles `Bootstrap 5`, `MIT`) |
| `ggplot2` | `3.5.1` | `MIT` | Visualization grammar for trajectories, bars, and densities |
| `ggiraph` | `0.8.10` | `GPL-3` | Interactive SVG tooltips and click events |
| `dplyr` | `1.1.4` | `MIT` | Data filtering and summarization |
| `tidyr` | `1.3.1` | `MIT` | Data reshaping |
| `purrr` | `1.0.2` | `MIT` | Functional iteration |
| `preventr` | `0.11.0` | `MIT` | AHA PREVENT 10-year cardiovascular risk equations |
| `remotes` | `2.5.0` | `MIT` | Installing pinned CRAN package versions |
| `haven` *(data prep)* | `2.5.4` | `MIT` | Reading raw CDC NHANES `.XPT` transport files |
| `Font Awesome Free` | `6.x` | `CC BY 4.0` / `MIT` | UI and $10 \times 10$ person array icons via `shiny::icon()` |