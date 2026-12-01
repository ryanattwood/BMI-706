# =========================================================================
# app.R - Cardiorenal Risk & Trajectory Explorer
# Features Gated Splash + Multi-Page UI + Static Risk-Zone Slider Tracks
# Requires: nhanes_quantiles.rds & nhanes_analytic_cohort.rds in working dir
# =========================================================================

library(shiny)
library(bslib)
library(ggplot2)
library(ggiraph)
library(dplyr)
library(tidyr)
library(purrr)

# -------------------------------------------------------------------------
# 1. LOAD PRE-COMPUTED NHANES RDS FILES
# -------------------------------------------------------------------------
if (!file.exists("nhanes_quantiles.rds") || !file.exists("nhanes_analytic_cohort.rds")) {
  stop("Make sure both 'nhanes_quantiles.rds' and 'nhanes_analytic_cohort.rds' are in your working directory!")
}

nhanes_ref <- readRDS("nhanes_quantiles.rds") %>%
  mutate(across(c(age_grp, sex, dm_status), as.character))

nhanes_cohort <- readRDS("nhanes_analytic_cohort.rds") %>%
  mutate(across(c(age_grp, sex, dm_status), as.character))

has_preventr <- requireNamespace("preventr", quietly = TRUE)

# -------------------------------------------------------------------------
# 2. CLINICAL THRESHOLDS, SLIDER COLOR HELPERS & NHANES DENSITY AUC
# -------------------------------------------------------------------------
biomarker_meta <- tibble(
  biomarker = c("bmi", "sbp", "non_hdl", "hba1c", "egfr", "uacr"),
  label     = factor(
    c("BMI (kg/m²)", "Systolic BP (mmHg)", "Non-HDL-C (mg/dL)",
      "HbA1c (%)", "eGFR (mL/min/1.73m²)", "uACR (mg/g)"),
    levels = c("BMI (kg/m²)", "Systolic BP (mmHg)", "Non-HDL-C (mg/dL)",
               "HbA1c (%)", "eGFR (mL/min/1.73m²)", "uACR (mg/g)")
  ),
  xmin      = c(15,  85,  50,  4.2, 15,  1),
  xmax      = c(50,  200, 260, 12.0, 125, 450),
  cut1      = c(25,  120, 130, 5.7, 60,  30),
  cut2      = c(30,  140, 160, 6.5, 90,  300),
  reverse   = c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE)
)

# Classify active biomarker value for the text status pill next to the label
classify_biomarker_status <- function(var, val, is_unk = FALSE) {
  if (is.na(val)) return(list(text = "N/A", cls = "status-unk"))
  
  res <- switch(
    var,
    "bmi" = if (val < 18.5) {
      list(text = "Underweight (<18.5)", cls = "status-border")
    } else if (val < 25) {
      list(text = "Normal (18.5–24.9)", cls = "status-normal")
    } else if (val < 30) {
      list(text = "Overweight (25–29.9)", cls = "status-border")
    } else {
      list(text = "Obesity (≥30)", cls = "status-high")
    },
    "sbp" = if (val < 120) {
      list(text = "Normal (<120)", cls = "status-normal")
    } else if (val < 130) {
      list(text = "Elevated (120–129)", cls = "status-border")
    } else if (val < 140) {
      list(text = "Stage 1 HTN (130–139)", cls = "status-border")
    } else {
      list(text = "Stage 2 HTN (≥140)", cls = "status-high")
    },
    "non_hdl" = if (val < 130) {
      list(text = "Optimal (<130)", cls = "status-normal")
    } else if (val < 160) {
      list(text = "Borderline (130–159)", cls = "status-border")
    } else {
      list(text = "High (≥160)", cls = "status-high")
    },
    "hba1c" = if (val < 5.7) {
      list(text = "Normal (<5.7%)", cls = "status-normal")
    } else if (val < 6.5) {
      list(text = "Prediabetes (5.7–6.4%)", cls = "status-border")
    } else if (val < 7.0) {
      list(text = "Controlled DM (6.5–6.9%)", cls = "status-border")
    } else {
      list(text = "Elevated DM (≥7.0%)", cls = "status-high")
    },
    "egfr" = if (val >= 90) {
      list(text = "Normal (≥90)", cls = "status-normal")
    } else if (val >= 60) {
      list(text = "Mildly Decreased (60–89)", cls = "status-border")
    } else {
      list(text = "CKD Range (<60)", cls = "status-high")
    },
    "scr" = if (val <= 1.2) {
      list(text = "Normal Cr", cls = "status-normal")
    } else if (val <= 1.65) {
      list(text = "Borderline Cr", cls = "status-border")
    } else {
      list(text = "Elevated Cr", cls = "status-high")
    },
    "uacr" = if (val < 30) {
      list(text = "Normal (<30)", cls = "status-normal")
    } else if (val < 300) {
      list(text = "Moderately Increased (30–299)", cls = "status-border")
    } else {
      list(text = "Severely Increased (≥300)", cls = "status-high")
    }
  )
  
  if (is_unk) {
    res$text <- sprintf("Imputed %.1f • %s", val, res$text)
    res$cls  <- "status-unk"
  }
  res
}

# Build static multi-stop CSS linear-gradient mapped directly onto .irs-line
make_track_gradient <- function(min_v, max_v, cut1, cut2, reverse = FALSE, low_cut = NULL) {
  span_v <- max_v - min_v
  pct <- function(x) round(100 * (x - min_v) / span_v, 2)
  
  col_norm <- "#fde725" # Viridis Normal / Safe (Yellow)
  col_bord <- "#22a884" # Viridis Borderline / Elevated (Teal-Green)
  col_high <- "#440154" # Viridis High Risk (Deep Purple)
  
  if (!is.null(low_cut)) {
    p0 <- pct(low_cut)
    p1 <- pct(cut1)
    p2 <- pct(cut2)
    sprintf(
      "linear-gradient(90deg, %s 0%%, %s %.2f%%, %s %.2f%%, %s %.2f%%, %s %.2f%%, %s %.2f%%, %s %.2f%%, %s 100%%)",
      col_bord, col_bord, p0, col_norm, p0, col_norm, p1, col_bord, p1, col_bord, p2, col_high, p2, col_high
    )
  } else if (!reverse) {
    p1 <- pct(cut1)
    p2 <- pct(cut2)
    sprintf(
      "linear-gradient(90deg, %s 0%%, %s %.2f%%, %s %.2f%%, %s %.2f%%, %s %.2f%%, %s 100%%)",
      col_norm, col_norm, p1, col_bord, p1, col_bord, p2, col_high, p2, col_high
    )
  } else {
    p1 <- pct(cut1)
    p2 <- pct(cut2)
    sprintf(
      "linear-gradient(90deg, %s 0%%, %s %.2f%%, %s %.2f%%, %s %.2f%%, %s %.2f%%, %s 100%%)",
      col_high, col_high, p1, col_bord, p1, col_bord, p2, col_norm, p2, col_norm
    )
  }
}

# Wrap sliderInput with a permanent static clinical risk gradient on the bar
risk_slider_wrap <- function(wrap_id, slider_tag, min_v, max_v, cut1, cut2,
                             target_hint, reverse = FALSE, low_cut = NULL) {
  grad_css <- make_track_gradient(min_v, max_v, cut1, cut2, reverse = reverse, low_cut = low_cut)
  div(
    id = wrap_id,
    class = "risk-slider-box",
    style = sprintf("--track-gradient: %s;", grad_css),
    slider_tag,
    div(class = "zone-caption", target_hint)
  )
}

build_auc_density <- function(df_sub, bio_row) {
  var_col <- bio_row$biomarker
  df_valid <- df_sub %>%
    filter(!is.na(.data[[var_col]]), !is.na(WT_POOL), WT_POOL > 0)
  
  x_vals <- pmin(bio_row$xmax, pmax(bio_row$xmin, df_valid[[var_col]]))
  w_vals <- df_valid$WT_POOL / sum(df_valid$WT_POOL)
  if (length(x_vals) < 10) return(tibble())
  
  dens <- density(
    x_vals,
    weights = w_vals,
    from    = bio_row$xmin,
    to      = bio_row$xmax,
    n       = 256,
    adjust  = 1.15
  )
  
  tibble(
    biomarker = var_col,
    label     = bio_row$label,
    x         = dens$x,
    y         = dens$y / max(dens$y, na.rm = TRUE)
  ) %>%
    mutate(
      zone = case_when(
        !bio_row$reverse & x <  bio_row$cut1 ~ "Normal",
        !bio_row$reverse & x <  bio_row$cut2 ~ "Borderline / Elevated",
        !bio_row$reverse                     ~ "High Risk",
        bio_row$reverse  & x <  bio_row$cut1 ~ "High Risk",
        bio_row$reverse  & x <  bio_row$cut2 ~ "Borderline / Elevated",
        TRUE                                 ~ "Normal"
      ),
      zone = factor(
        zone,
        levels = c("Normal", "Borderline / Elevated", "High Risk")
      )
    )
}

# -------------------------------------------------------------------------
# 3. CLINICAL PREDICTION MODELS (2021 CKD-EPI, AHA PREVENT, CKD-PC)
# -------------------------------------------------------------------------
calc_ckdepi_2021 <- function(scr, age, sex) {
  kappa <- ifelse(sex == "Female", 0.7, 0.9)
  alpha <- ifelse(sex == "Female", -0.241, -0.302)
  scr_k <- scr / kappa
  egfr  <- 142 * (pmin(scr_k, 1)^alpha) * (pmax(scr_k, 1)^(-1.200)) *
    (0.9938^age) * ifelse(sex == "Female", 1.012, 1.0)
  round(pmin(120, pmax(15, egfr)), 1)
}

calc_ascvd_10yr <- function(age, sex, bmi, sbp, non_hdl, hba1c, egfr, uacr,
                            dm, smoker, statin, bp_tx, sglt2, glp1) {
  prob_base <- NA_real_
  if (has_preventr) {
    try({
      res <- preventr::estimate_risk(
        age     = age,
        sex     = tolower(sex),
        sbp     = pmin(200, pmax(90, sbp)),
        bp_tx   = bp_tx,
        total_c = pmin(320, pmax(130, round(non_hdl + 48))),
        hdl_c   = 48,
        statin  = statin,
        dm      = (dm == "Diabetes"),
        smoking = smoker,
        egfr    = pmin(140, pmax(15, egfr)),
        bmi     = pmin(39.9, pmax(18.5, bmi)),
        hba1c   = pmin(15, pmax(4.5, hba1c)),
        uacr    = pmin(25000, pmax(0.1, uacr)),
        model   = "prevent",
        time    = "10yr",
        quiet   = TRUE
      )
      if (is.data.frame(res) && "ascvd" %in% names(res)) {
        prob_base <- as.numeric(res$ascvd[1])
      }
    }, silent = TRUE)
  }
  
  if (is.na(prob_base)) {
    age_c   <- (age - 55) / 10
    sbp_hi  <- pmax(0, sbp - 110) / 20
    egfr_lo <- pmax(0, 60 - egfr) / 15
    nhdl_c  <- (non_hdl - 130) / 40
    a1c_c   <- pmax(0, hba1c - 5.3)
    uacr_ln <- log(pmax(1, uacr) / 10)
    bmi_hi  <- pmax(0, bmi - 25) / 5
    b0      <- ifelse(sex == "Male", -2.95, -3.30)
    
    lp <- b0 +
      0.78 * age_c +
      0.34 * sbp_hi +
      0.22 * nhdl_c +
      0.19 * a1c_c +
      0.26 * egfr_lo +
      0.16 * uacr_ln +
      0.08 * bmi_hi +
      0.42 * (dm == "Diabetes") +
      0.48 * smoker -
      0.18 * statin -
      0.12 * bp_tx
    
    prob_base <- 1 / (1 + exp(-lp))
  }
  
  hr_mult <- ifelse(sglt2, 0.86, 1.0) * ifelse(glp1, 0.86, 1.0)
  pmin(0.95, pmax(0.01, prob_base * hr_mult))
}

calc_egfr_slopes <- function(sbp, hba1c, uacr, acei, sglt2, glp1) {
  base_aging <- 0.85
  pen_bp     <- pmax(0, (sbp - 120) * 0.022) * ifelse(acei, 0.72, 1.0)
  pen_a1c    <- pmax(0, (hba1c - 5.6) * 0.34) * ifelse(glp1, 0.78, 1.0)
  pen_uacr   <- pmax(0, log10(pmax(5, uacr) / 5) * 1.15) *
    ifelse(acei, 0.70, 1.0) * ifelse(sglt2, 0.58, 1.0)
  
  list(
    base       = base_aging,
    bp         = pen_bp,
    a1c        = pen_a1c,
    uacr       = pen_uacr,
    total_loss = base_aging + pen_bp + pen_a1c + pen_uacr
  )
}

round_risk_components <- function(values, total) {
  rounded <- floor(values)
  remainder <- total - sum(rounded)
  if (remainder > 0) {
    indices <- order(values - rounded, decreasing = TRUE)[seq_len(remainder)]
    rounded[indices] <- rounded[indices] + 1
  }
  rounded
}

# -------------------------------------------------------------------------
# 4. REUSABLE CONTROL DECK BUILDER WITH STATIC RISK-ZONE SLIDER TRACKS
# -------------------------------------------------------------------------
build_control_deck <- function(prefix, is_splash = FALSE) {
  id <- function(name) paste0(prefix, "_", name)
  
  zone_key_ui <- div(
    class = "d-flex align-items-center gap-2 small text-muted",
    span("Static Slider Zone Map:"),
    span(class = "status-pill status-normal", "Normal / Safe"),
    span(class = "status-pill status-border", "Borderline / Elevated"),
    span(class = "status-pill status-high", "High Risk")
  )
  
  header_ui <- if (is_splash) {
    card_header(
      class = "d-flex flex-wrap justify-content-between align-items-center gap-2 py-3 bg-light",
      div(
        tags$strong(class = "fs-6", "Baseline Clinical & Biomarker Intake"),
        div(class = "text-muted small",
            "Missing a lab? Check '[? Unknown]' to impute matched U.S. peer medians from CDC NHANES.")
      ),
      zone_key_ui
    )
  } else {
    card_header(
      class = "d-flex flex-wrap justify-content-between align-items-center gap-2 py-2 bg-light",
      div(
        tags$strong("Interactive 'What-If' Control Deck"),
        span(class = "text-muted small ms-2", "Slide the handle directly into the safe zone to see real-time changes")
      ),
      div(
        class = "d-flex flex-wrap align-items-center gap-3",
        zone_key_ui,
        actionButton(id("lock_baseline"), "Lock Current as New Baseline", class = "btn-sm btn-outline-primary")
      )
    )
  }
  
  card(
    class = if (is_splash) "control-deck-card shadow border-0" else "control-deck-card shadow-sm mt-2",
    header_ui,
    card_body(
      class = if (is_splash) "p-3" else "py-2 px-3",
      layout_columns(
        col_widths = c(3, 3, 3, 3),
        
        # COLUMN 1: DEMOGRAPHICS & BODY MEASURES
        div(
          class = "control-col",
          div(class = "control-col-title", "1. Demographics & BMI"),
          fluidRow(
            column(7, sliderInput(id("age"), "Age (30–79 yrs)", 30, 79, 55, step = 1, width = "100%")),
            column(5, selectInput(id("sex"), "Sex", c("Male", "Female"), selected = "Male", width = "100%"))
          ),
          fluidRow(
            column(7, selectInput(id("dm"), "Glycemic Status", c("No Diabetes", "Prediabetes", "Diabetes"), selected = "No Diabetes", width = "100%")),
            column(5, div(class = "pt-4", checkboxInput(id("smoker"), "Smoker", value = FALSE)))
          ),
          div(class = "d-flex justify-content-between align-items-center Lab-hdr mt-1",
              tags$label("Body Mass Index (BMI)"),
              uiOutput(id("status_bmi"), inline = TRUE)),
          radioButtons(id("bmi_mode"), NULL,
                       choices = c("BMI Slider" = "direct", "Ht & Wt" = "hw"),
                       selected = "direct", inline = TRUE),
          conditionalPanel(
            condition = sprintf("input['%s'] == 'direct'", id("bmi_mode")),
            risk_slider_wrap(
              wrap_id = id("wrap_bmi"),
              slider_tag = sliderInput(id("bmi"), NULL, 18, 48, 27.5, step = 0.5, ticks = FALSE, width = "100%"),
              min_v = 18, max_v = 48, cut1 = 25, cut2 = 30, low_cut = 18.5,
              target_hint = "Healthy: 18.5–24.9 | Overwt: 25–29.9 | Obese: ≥30"
            )
          ),
          conditionalPanel(
            condition = sprintf("input['%s'] == 'hw'", id("bmi_mode")),
            fluidRow(
              column(4, numericInput(id("ht_ft"), "Ft", 5, min = 4, max = 7)),
              column(4, numericInput(id("ht_in"), "In", 10, min = 0, max = 11)),
              column(4, numericInput(id("wt_lb"), "Lbs", 192, min = 80, max = 450))
            ),
            div(class = "zone-caption text-start mt-1", "Healthy BMI Target: 18.5–24.9 kg/m²")
          )
        ),
        
        # COLUMN 2: VASCULAR, LIPID & GLYCEMIC LABS
        div(
          class = "control-col",
          div(class = "control-col-title", "2. Vascular & Metabolic Labs"),
          
          # SYSTOLIC BP
          div(class = "d-flex justify-content-between align-items-center Lab-hdr",
              div(class = "d-flex align-items-center gap-1 flex-wrap",
                  tags$label("Systolic BP (mmHg)"),
                  uiOutput(id("status_sbp"), inline = TRUE)),
              checkboxInput(id("unk_sbp"), "[? Unknown]", FALSE)),
          risk_slider_wrap(
            wrap_id = id("wrap_sbp"),
            slider_tag = sliderInput(id("sbp"), NULL, 90, 195, 128, step = 2, ticks = FALSE, width = "100%"),
            min_v = 90, max_v = 195, cut1 = 120, cut2 = 140,
            target_hint = "Normal: <120 | Elevated/Stg 1: 120–139 | Stg 2: ≥140"
          ),
          
          # NON-HDL CHOLESTEROL
          div(class = "d-flex justify-content-between align-items-center Lab-hdr mt-2",
              div(class = "d-flex align-items-center gap-1 flex-wrap",
                  tags$label("Non-HDL Chol (mg/dL)"),
                  uiOutput(id("status_nhdl"), inline = TRUE)),
              checkboxInput(id("unk_nhdl"), "[? Unknown]", FALSE)),
          risk_slider_wrap(
            wrap_id = id("wrap_nhdl"),
            slider_tag = sliderInput(id("non_hdl"), NULL, 60, 250, 140, step = 5, ticks = FALSE, width = "100%"),
            min_v = 60, max_v = 250, cut1 = 130, cut2 = 160,
            target_hint = "Optimal: <130 (<100 high risk) | Borderline: 130–159 | High: ≥160"
          ),
          
          # HBA1C
          div(class = "d-flex justify-content-between align-items-center Lab-hdr mt-2",
              div(class = "d-flex align-items-center gap-1 flex-wrap",
                  tags$label("HbA1c (%)"),
                  uiOutput(id("status_a1c"), inline = TRUE)),
              checkboxInput(id("unk_a1c"), "[? Unknown]", FALSE)),
          risk_slider_wrap(
            wrap_id = id("wrap_a1c"),
            slider_tag = sliderInput(id("hba1c"), NULL, 4.8, 11.5, 5.6, step = 0.1, ticks = FALSE, width = "100%"),
            min_v = 4.8, max_v = 11.5, cut1 = 5.7, cut2 = 6.5,
            target_hint = "Normal: <5.7% | Prediabetes: 5.7–6.4% | Diabetes: ≥6.5% (Goal <7%)"
          )
        ),
        
        # COLUMN 3: RENAL FILTRATION & ALBUMINURIA
        div(
          class = "control-col",
          div(class = "control-col-title", "3. Kidney Filtration & uACR"),
          
          # EGFR / SERUM CREATININE
          div(class = "d-flex justify-content-between align-items-center Lab-hdr",
              div(class = "d-flex align-items-center gap-1 flex-wrap",
                  tags$label("Kidney Filtration"),
                  uiOutput(id("status_egfr"), inline = TRUE)),
              checkboxInput(id("unk_egfr"), "[? Unknown]", FALSE)),
          radioButtons(id("renal_mode"), NULL,
                       choices = c("Direct eGFR" = "egfr", "Creatinine (CKD-EPI)" = "scr"),
                       selected = "egfr", inline = TRUE),
          conditionalPanel(
            condition = sprintf("input['%s'] == 'egfr'", id("renal_mode")),
            risk_slider_wrap(
              wrap_id = id("wrap_egfr"),
              slider_tag = sliderInput(id("egfr"), NULL, 15, 120, 82, step = 1, ticks = FALSE, width = "100%"),
              min_v = 15, max_v = 120, cut1 = 60, cut2 = 90, reverse = TRUE,
              target_hint = "Higher is better — CKD: <60 | Mild Decrease: 60–89 | Normal: ≥90"
            )
          ),
          conditionalPanel(
            condition = sprintf("input['%s'] == 'scr'", id("renal_mode")),
            risk_slider_wrap(
              wrap_id = id("wrap_scr"),
              slider_tag = sliderInput(id("scr"), NULL, 0.4, 4.0, 1.05, step = 0.05, ticks = FALSE, width = "100%"),
              min_v = 0.4, max_v = 4.0, cut1 = 1.25, cut2 = 1.65,
              target_hint = "Typical Adult Cr: ~0.6–1.1 (F) / ~0.7–1.3 (M) mg/dL"
            )
          ),
          
          # URINE ACR
          div(class = "d-flex justify-content-between align-items-center Lab-hdr mt-2",
              div(class = "d-flex align-items-center gap-1 flex-wrap",
                  tags$label("Urine ACR (mg/g)"),
                  uiOutput(id("status_uacr"), inline = TRUE)),
              checkboxInput(id("unk_uacr"), "[? Unknown]", FALSE)),
          risk_slider_wrap(
            wrap_id = id("wrap_uacr"),
            slider_tag = sliderInput(id("uacr"), NULL, 5, 440, 15, step = 5, ticks = FALSE, width = "100%"),
            min_v = 5, max_v = 440, cut1 = 30, cut2 = 300,
            target_hint = "Normal (A1): <30 | Moderate (A2): 30–299 | Severe (A3): ≥300"
          )
        ),
        
        # COLUMN 4: CURRENT / TARGET THERAPIES
        div(
          class = "control-col",
          div(class = "control-col-title",
              if (is_splash) "4. Current Medications" else "4. Target Therapies (What-If)"),
          p(class = "small text-muted mb-2",
            if (is_splash) "Check any organ-protective therapies you currently take at baseline:"
            else "Toggle therapies to simulate risk & slope improvements vs. your baseline:"),
          div(class = "therapy-box",
              checkboxInput(id("statin"), "Statin (Lipid-Lowering)", FALSE),
              checkboxInput(id("acei"), "ACEi / ARB (BP & Glomerular)", FALSE),
              checkboxInput(id("sglt2"), "SGLT2 Inhibitor (Cardiorenal)", FALSE),
              checkboxInput(id("glp1"), "GLP-1 RA (Cardiometabolic)", FALSE)
          ),
          div(
            class = "mt-2 p-2 rounded small",
            style = "background:#f1f5f9; color:#334155; font-size:0.74rem; line-height:1.35;",
            tags$strong("Static Risk Zones: "),
            "Every slider bar permanently shows ",
            tags$strong("Yellow (Safe/Normal)"), ", ",
            tags$strong("Teal (Borderline)"), ", and ",
            tags$strong("Purple (High Risk)"),
            " so you can slide your marker straight into the safe range."
          )
        )
      )
    )
  )
}

# -------------------------------------------------------------------------
# 5. GATED SPLASH + MULTI-PAGE UI (bslib::page_navbar)
# -------------------------------------------------------------------------
ui <- page_navbar(
  id = "main_nav",
  title = "Cardiorenal Risk & Trajectory Explorer",
  selected = "tab_intake",
  theme = bs_theme(version = 5, bootswatch = "flatly", primary = "#1e293b"),
  fillable = FALSE,
  
  header = tagList(
    tags$head(tags$script(HTML("
      document.addEventListener('click', function(event) {
        const mark = event.target.closest('#ckd_ribbon_plot [data-id]');
        if (!mark) return;
        const id = mark.getAttribute('data-id');
        if (id.startsWith('year:')) {
          Shiny.setInputValue('ckd_year_click', Number(id.slice(5)), {priority: 'event'});
        }
      }, true);
      
      // Dim slider track slightly only when [? Unknown] checkbox is active
      Shiny.addCustomMessageHandler('updateSliderUnknown', function(msg) {
        Object.keys(msg).forEach(function(wrapId) {
          const el = document.getElementById(wrapId);
          if (!el) return;
          el.classList.toggle('is-unk', Boolean(msg[wrapId]));
        });
      });
    "))),
    tags$head(tags$style(HTML("
      #ckd_ribbon_plot [data-id^='year:'] { cursor: pointer; }
      
      /* Splash Page Hero Styling */
      .splash-wrap {
        max-width: 1320px;
        margin: 0 auto;
        padding: 1.15rem 1rem 2.5rem;
      }
      .splash-hero {
        background: linear-gradient(135deg, #0f172a 0%, #1e293b 65%, #0f766e 100%);
        color: #ffffff;
        border-radius: 14px;
        padding: 1.65rem 2.1rem;
        margin-bottom: 1.15rem;
        box-shadow: 0 10px 25px -5px rgba(15, 23, 42, 0.2);
      }
      .splash-pill {
        display: inline-block;
        background: rgba(255, 255, 255, 0.14);
        border: 1px solid rgba(255, 255, 255, 0.24);
        border-radius: 999px;
        padding: 0.22rem 0.85rem;
        font-size: 0.76rem;
        font-weight: 600;
        letter-spacing: 0.03em;
        text-transform: uppercase;
        margin-bottom: 0.55rem;
      }
      .launch-btn {
        font-size: 1.08rem;
        font-weight: 700;
        padding: 0.8rem 2.3rem;
        border-radius: 999px;
        background-color: #0f766e;
        border-color: #0f766e;
        box-shadow: 0 6px 16px rgba(15, 118, 110, 0.32);
        transition: transform 0.15s ease, background-color 0.15s ease;
      }
      .launch-btn:hover {
        background-color: #115e59;
        border-color: #115e59;
        transform: translateY(-1px);
      }
      
      /* =====================================================================
         STATIC MULTI-ZONE SLIDER TRACKS (NO OVERLAY FILL COVERING THE ZONES)
         ===================================================================== */
      .risk-slider-box {
        margin-bottom: 0.3rem;
      }
      /* Full background track permanently displays the clinical risk zones */
      .risk-slider-box .irs--shiny .irs-line {
        background: var(--track-gradient) !important;
        height: 11px !important;
        top: 24px !important;
        border-radius: 999px !important;
        border: 1px solid rgba(15, 23, 42, 0.28) !important;
        opacity: 1;
        transition: opacity 0.2s ease, filter 0.2s ease;
      }
      /* Hide the left-to-thumb solid fill bar so all color zones stay 100% visible */
      .risk-slider-box .irs--shiny .irs-bar {
        display: none !important;
      }
      /* Dim track gently if user checks [? Unknown] */
      .risk-slider-box.is-unk .irs--shiny .irs-line {
        opacity: 0.32;
        filter: grayscale(45%);
      }
      /* High-contrast crisp white/slate handle riding directly over the static zones */
      .risk-slider-box .irs--shiny .irs-handle {
        width: 20px !important;
        height: 20px !important;
        top: 19.5px !important;
        background-color: #ffffff !important;
        border: 3.5px solid #0f172a !important;
        box-shadow: 0 2px 5px rgba(15, 23, 42, 0.4) !important;
        cursor: grab;
      }
      .risk-slider-box .irs--shiny .irs-handle:hover,
      .risk-slider-box .irs--shiny .irs-handle.state_hover {
        background-color: #f8fafc !important;
        transform: scale(1.06);
      }
      /* Clean dark value callout pill above handle */
      .risk-slider-box .irs--shiny .irs-single {
        background-color: #0f172a !important;
        color: #ffffff !important;
        font-weight: 700 !important;
        font-size: 0.72rem !important;
        padding: 1px 6px !important;
        border-radius: 4px !important;
      }
      .risk-slider-box .irs--shiny .irs-min,
      .risk-slider-box .irs--shiny .irs-max {
        font-size: 0.65rem !important;
        color: #64748b !important;
        background: transparent !important;
      }
      .zone-caption {
        font-size: 0.69rem;
        color: #64748b;
        margin-top: -3px;
        line-height: 1.2;
      }
      .status-pill {
        display: inline-block;
        padding: 0.1rem 0.45rem;
        border-radius: 999px;
        font-size: 0.69rem;
        font-weight: 700;
        line-height: 1.25;
        white-space: nowrap;
      }
      .status-normal {
        background-color: #fef9c3;
        color: #713f12;
        border: 1px solid #eab308;
      }
      .status-border {
        background-color: #ccfbf1;
        color: #115e59;
        border: 1px solid #14b8a6;
      }
      .status-high {
        background-color: #f3e8ff;
        color: #440154;
        border: 1px solid #7e22ce;
      }
      .status-unk {
        background-color: #e2e8f0;
        color: #334155;
        border: 1px solid #94a3b8;
      }
      
      /* Outcome Page Styling */
      .ascvd-overview {
        --ascvd-at-risk: #440154ff;
        --ascvd-normal: #fde725ff;
        --ascvd-unknown: #22a884ff;
        display: grid;
        grid-template-columns: minmax(260px, 370px) minmax(300px, 1fr);
        gap: 2rem;
        align-items: start;
        justify-content: center;
        max-width: 1120px;
        margin: 0 auto;
      }
      @media (max-width: 768px) {
        .ascvd-overview { grid-template-columns: 1fr; }
      }
      .ascvd-icons { width: 100%; container-type: inline-size; }
      .ascvd-summary { width: 100%; }
      .shapley-grid {
        display: grid;
        grid-template-columns: repeat(auto-fit, minmax(230px, 1fr));
        gap: 0.5rem;
        margin-top: 0.5rem;
      }
      .ascvd-component {
        border: 1px solid #e2e8f0; border-radius: 8px; background: #f8fafc;
        padding: 0.45rem 0.6rem;
      }
      .ascvd-component-heading { display: flex; justify-content: space-between; gap: 0.4rem; }
      .ascvd-component-heading span { white-space: nowrap; font-weight: 700; }
      .ascvd-component-icons { display: flex; flex-wrap: wrap; gap: 0.2rem; margin-top: 0.25rem; }
      .ascvd-legend {
        display: flex; flex-wrap: wrap; justify-content: center; gap: 1rem;
        list-style: none; margin: 0.6rem 0 0; padding: 0;
      }
      .ascvd-legend li { display: flex; align-items: center; gap: 0.4rem; }
      .ascvd-score { color: var(--ascvd-at-risk); font-size: 2.8rem; font-weight: 800; line-height: 1; }
      .icon-grid-100 {
        display: grid; grid-template-columns: repeat(10, minmax(0, 1fr));
        gap: 0.25rem; padding: 0.65rem;
        background: #f8fafc; border-radius: 10px; border: 1px solid #e2e8f0;
      }
      .person-cell {
        font-size: clamp(1rem, 8.5cqw, 1.45rem);
        line-height: 1.15; text-align: center; transition: color 0.25s ease;
      }
      .risk-mod     { color: var(--ascvd-at-risk); }
      .risk-unknown { color: var(--ascvd-unknown); }
      .risk-safe    { color: var(--ascvd-normal); }
      .ckd-year-ticks {
        position: relative; height: 1.35rem; margin: -0.45rem 8px 0;
        font-size: 0.7rem; white-space: nowrap;
      }
      .ckd-year-ticks span {
        position: absolute; top: 0; transform: translateX(-50%); text-align: center;
      }
      .ckd-year-ticks span::before {
        content: ''; display: block; width: 1px; height: 4px; margin: 0 auto;
        background: #94a3b8;
      }
      .ckd-year-ticks .major::before { height: 7px; background: #475569; }
      .legend-dot { background-color: currentColor; display: inline-block; width: 11px; height: 11px; border-radius: 50%; flex: 0 0 11px; }
      
      .control-col {
        background: #ffffff;
        border: 1px solid #e2e8f0;
        border-radius: 8px;
        padding: 0.6rem 0.75rem;
        height: 100%;
      }
      .control-col-title {
        font-size: 0.78rem;
        font-weight: 700;
        text-transform: uppercase;
        letter-spacing: 0.03em;
        color: #475569;
        border-bottom: 1px solid #f1f5f9;
        padding-bottom: 0.3rem;
        margin-bottom: 0.5rem;
      }
      .control-deck-card .shiny-input-container { margin-bottom: 0.35rem; }
      .Lab-hdr label { font-size: 0.8rem; font-weight: 600; margin-bottom: 0; }
      .Lab-hdr .shiny-input-container { margin-bottom: 0 !important; width: auto !important; }
      .Lab-hdr .checkbox { margin-top: 0; margin-bottom: 0; font-size: 0.75rem; }
      .therapy-box {
        background: #f8fafc;
        border: 1px solid #e2e8f0;
        border-radius: 6px;
        padding: 0.5rem 0.65rem;
      }
    ")))
  ),
  
  # =========================================================================
  # PAGE 0 (SPLASH GATE): BASELINE PATIENT PROFILE INTAKE
  # =========================================================================
  nav_panel(
    title = "0. Profile Intake",
    value = "tab_intake",
    div(
      class = "splash-wrap",
      div(
        class = "splash-hero",
        span(class = "splash-pill", "Step 1 of 2 • Baseline Clinical Intake"),
        tags$h2(class = "fw-bold mb-2", "Welcome to the Cardiorenal Risk & Trajectory Explorer"),
        tags$p(
          class = "mb-0 opacity-90",
          style = "max-width: 900px; font-size: 1.0rem;",
          "Enter your current demographics, blood pressure, metabolic labs, and kidney function below. ",
          "Each slider track permanently maps the ",
          tags$strong("Safe / Normal (Yellow)"), ", ",
          tags$strong("Borderline (Teal)"), ", and ",
          tags$strong("High Risk (Purple)"),
          " ranges so you can see where your baseline sits—and later slide straight into the safe zone to explore real-time improvements."
        )
      ),
      
      build_control_deck("p0", is_splash = TRUE),
      
      div(
        class = "text-center mt-4",
        actionButton(
          "launch_explorer",
          label = tagList("Lock Baseline & Generate My Risk Profile ", shiny::icon("arrow-right")),
          class = "btn btn-primary launch-btn"
        ),
        tags$p(
          class = "text-muted small mt-2 mb-0",
          "Once generated, you can drag any slider into the safe zone or test 'What-If' medications directly beneath every chart."
        )
      )
    )
  ),
  
  # =========================================================================
  # PAGE 1: 10-YEAR ASCVD RISK + DIRECT SLIDER DECK BELOW
  # =========================================================================
  nav_panel(
    title = "1. 10-Yr Cardiovascular Risk (PREVENT™)",
    value = "tab_ascvd",
    div(
      class = "container-fluid py-2",
      card(
        full_screen = TRUE,
        class = "shadow-sm",
        card_header(
          class = "d-flex justify-content-between align-items-center",
          tags$strong("10-Year ASCVD Risk Profile & Exact Shapley Attribution (AHA PREVENT™)"),
          uiOutput("ascvd_baseline_delta_badge")
        ),
        card_body(
          div(
            class = "ascvd-overview",
            div(
              class = "ascvd-icons",
              uiOutput("ascvd_grid_ui"),
              tags$ul(
                class = "ascvd-legend small",
                tags$li(span(class = "legend-dot risk-mod"), "At Risk"),
                tags$li(span(class = "legend-dot risk-safe"), "Normal"),
                tags$li(span(class = "legend-dot risk-unknown"), "Unknown (Imputed)")
              )
            ),
            div(
              class = "ascvd-summary",
              div(class = "d-flex align-items-baseline justify-content-between flex-wrap gap-2",
                  div(
                    div(class = "small fw-semibold text-uppercase text-muted", "10-Year ASCVD Risk Score"),
                    uiOutput("ascvd_score_ui")
                  ),
                  p(class = "small text-muted mb-0", "Each person icon represents 1% probability (1 in 100 peers).")
              ),
              hr(class = "my-2"),
              div(class = "small fw-semibold text-muted mb-1", "Exact Shapley Factor Contributions (Sums to Total Risk):"),
              uiOutput("ascvd_shapley_ui", class = "small")
            )
          )
        )
      ),
      build_control_deck("p1")
    )
  ),
  
  # =========================================================================
  # PAGE 2: 20-YEAR RENAL TRAJECTORY + DIRECT SLIDER DECK BELOW
  # =========================================================================
  nav_panel(
    title = "2. 20-Yr Renal Trajectory (CKD-PC)",
    value = "tab_ckd",
    div(
      class = "container-fluid py-2",
      card(
        full_screen = TRUE,
        class = "shadow-sm",
        card_header(
          class = "d-flex flex-wrap justify-content-between align-items-center gap-2",
          tags$strong("20-Year Renal Filtration Trajectory & Cross-Sectional Difference Composition (CKD-PC)"),
          div(
            class = "d-flex flex-wrap align-items-center column-gap-4 row-gap-2",
            div(
              style = "width: 220px;",
              sliderInput("slice_yr", NULL, min = 1, max = 20, value = 10, step = 1,
                          pre = "Cross-Section Year: ", ticks = FALSE),
              div(
                class = "ckd-year-ticks", `aria-hidden` = "true",
                lapply(seq_len(20), function(year) {
                  major <- year %in% c(1, 5, 10, 15, 20)
                  span(class = if (major) "major",
                       style = sprintf("left: %.4f%%;", 100 * (year - 1) / 19),
                       if (major) year)
                })
              )
            ),
            uiOutput("ckd_slopes")
          )
        ),
        card_body(
          class = "py-2",
          layout_columns(
            col_widths = c(7, 5),
            girafeOutput("ckd_ribbon_plot", height = "370px"),
            girafeOutput("ckd_cross_section_bar", height = "370px")
          )
        )
      ),
      build_control_deck("p2")
    )
  ),
  
  # =========================================================================
  # PAGE 3: NHANES PEER DISTRIBUTIONS + DIRECT SLIDER DECK BELOW
  # =========================================================================
  nav_panel(
    title = "3. U.S. Peer Benchmarks (NHANES)",
    value = "tab_nhanes",
    div(
      class = "container-fluid py-2",
      card(
        full_screen = TRUE,
        class = "shadow-sm",
        card_header(
          class = "d-flex justify-content-between align-items-center",
          tags$strong("Matched U.S. Peer Distributions (NHANES 2017–2023) with Clinical Risk AUC Zones"),
          uiOutput("nhanes_stratum_badge")
        ),
        card_body(
          class = "py-2",
          girafeOutput("nhanes_auc_plot", height = "360px")
        )
      ),
      build_control_deck("p3")
    )
  )
)

# -------------------------------------------------------------------------
# 6. SERVER WITH GATED SPLASH, STATIC SLIDER TRACKS & CROSS-PAGE SYNC
# -------------------------------------------------------------------------
server <- function(input, output, session) {
  
  profile_initialized <- reactiveVal(FALSE)
  
  nav_hide("main_nav", "tab_ascvd")
  nav_hide("main_nav", "tab_ckd")
  nav_hide("main_nav", "tab_nhanes")
  
  defaults <- list(
    age        = 55,
    sex        = "Male",
    dm         = "No Diabetes",
    smoker     = FALSE,
    bmi_mode   = "direct",
    bmi        = 27.5,
    ht_ft      = 5,
    ht_in      = 10,
    wt_lb      = 192,
    sbp        = 128,
    unk_sbp    = FALSE,
    non_hdl    = 140,
    unk_nhdl   = FALSE,
    hba1c      = 5.6,
    unk_a1c    = FALSE,
    renal_mode = "egfr",
    egfr       = 82,
    scr        = 1.05,
    unk_egfr   = FALSE,
    uacr       = 15,
    unk_uacr   = FALSE,
    statin     = FALSE,
    acei       = FALSE,
    sglt2      = FALSE,
    glp1       = FALSE
  )
  
  control_specs <- list(
    age        = "slider",
    sex        = "select",
    dm         = "select",
    smoker     = "checkbox",
    bmi_mode   = "radio",
    bmi        = "slider",
    ht_ft      = "numeric",
    ht_in      = "numeric",
    wt_lb      = "numeric",
    sbp        = "slider",
    unk_sbp    = "checkbox",
    non_hdl    = "slider",
    unk_nhdl   = "checkbox",
    hba1c      = "slider",
    unk_a1c    = "checkbox",
    renal_mode = "radio",
    egfr       = "slider",
    scr        = "slider",
    unk_egfr   = "checkbox",
    uacr       = "slider",
    unk_uacr   = "checkbox",
    statin     = "checkbox",
    acei       = "checkbox",
    sglt2      = "checkbox",
    glp1       = "checkbox"
  )
  
  pages <- c("p0", "p1", "p2", "p3")
  profiles <- setNames(lapply(pages, function(page) do.call(reactiveValues, defaults)), pages)
  
  update_single_control <- function(session, input_id, type, val) {
    switch(
      type,
      "slider"   = updateSliderInput(session, input_id, value = val),
      "select"   = updateSelectInput(session, input_id, selected = val),
      "checkbox" = updateCheckboxInput(session, input_id, value = val),
      "radio"    = updateRadioButtons(session, input_id, selected = val),
      "numeric"  = updateNumericInput(session, input_id, value = val)
    )
  }
  
  for (pg in pages) {
    for (var_name in names(control_specs)) {
      local({
        my_pg   <- pg
        my_var  <- var_name
        my_id   <- paste0(my_pg, "_", my_var)
        profile <- profiles[[my_pg]]
        
        observeEvent(input[[my_id]], {
          new_val <- input[[my_id]]
          if (is.null(new_val) || (length(new_val) == 1 && is.na(new_val))) return()
          
          profile[[my_var]] <- new_val
        }, ignoreInit = TRUE, priority = 10)
      })
    }
  }
  
  make_profile_reactives <- function(profile) {
    active_bmi <- reactive({
      if (profile$bmi_mode == "hw") {
        ht_m  <- ((profile$ht_ft * 12) + profile$ht_in) * 0.0254
        wt_kg <- profile$wt_lb * 0.453592
        round(wt_kg / (ht_m^2), 1)
      } else {
        profile$bmi
      }
    })

    active_egfr <- reactive({
      if (profile$renal_mode == "scr") {
        calc_ckdepi_2021(profile$scr, profile$age, profile$sex)
      } else {
        profile$egfr
      }
    })

    age_decade <- reactive({
      as.character(cut(profile$age, breaks = c(29, 39, 49, 59, 69, 79),
                       labels = c("30-39", "40-49", "50-59", "60-69", "70-79")))
    })

    matched_nhanes <- reactive({
      nhanes_ref %>%
        filter(age_grp == age_decade(), sex == profile$sex, dm_status == profile$dm)
    })

    matched_cohort_microdata <- reactive({
      nhanes_cohort %>%
        filter(age_grp == age_decade(), sex == profile$sex, dm_status == profile$dm)
    })

    resolved_inputs <- reactive({
      ref <- matched_nhanes()
      get_q <- function(var, col) {
        val <- ref %>% filter(biomarker == var) %>% pull(!!sym(col))
        if (length(val) == 0 || is.na(val[1])) 0 else val[1]
      }
      egfr_val <- active_egfr()

      list(
        bmi       = active_bmi(),
        sbp_med   = if (profile$unk_sbp)  get_q("sbp", "p50")     else profile$sbp,
        sbp_low   = if (profile$unk_sbp)  get_q("sbp", "p10")     else profile$sbp,
        sbp_high  = if (profile$unk_sbp)  get_q("sbp", "p90")     else profile$sbp,
        nhdl_med  = if (profile$unk_nhdl) get_q("non_hdl", "p50") else profile$non_hdl,
        nhdl_low  = if (profile$unk_nhdl) get_q("non_hdl", "p10") else profile$non_hdl,
        nhdl_high = if (profile$unk_nhdl) get_q("non_hdl", "p90") else profile$non_hdl,
        a1c_med   = if (profile$unk_a1c)  get_q("hba1c", "p50")   else profile$hba1c,
        a1c_low   = if (profile$unk_a1c)  get_q("hba1c", "p10")   else profile$hba1c,
        a1c_high  = if (profile$unk_a1c)  get_q("hba1c", "p90")   else profile$hba1c,
        egfr_med  = if (profile$unk_egfr) get_q("egfr", "p50")    else egfr_val,
        egfr_low  = if (profile$unk_egfr) get_q("egfr", "p90")    else egfr_val,
        egfr_high = if (profile$unk_egfr) get_q("egfr", "p10")    else egfr_val,
        uacr_med  = if (profile$unk_uacr) get_q("uacr", "p50")    else profile$uacr,
        uacr_low  = if (profile$unk_uacr) get_q("uacr", "p10")    else profile$uacr,
        uacr_high = if (profile$unk_uacr) get_q("uacr", "p90")    else profile$uacr
      )
    })
    list(age_decade = age_decade, matched_nhanes = matched_nhanes,
         matched_cohort_microdata = matched_cohort_microdata,
         resolved_inputs = resolved_inputs)
  }

  profile_data <- lapply(profiles, make_profile_reactives)

  # Render live clinical status badges next to every slider label across all 4 decks
  for (pg in pages) {
    local({
      my_pg <- pg
      profile <- profiles[[my_pg]]
      data <- profile_data[[my_pg]]
      
      # Update unknown-value styling only for this panel.
      observe({
        payload <- list()
        payload[[paste0(my_pg, "_wrap_sbp")]]  <- profile$unk_sbp
        payload[[paste0(my_pg, "_wrap_nhdl")]] <- profile$unk_nhdl
        payload[[paste0(my_pg, "_wrap_a1c")]]  <- profile$unk_a1c
        payload[[paste0(my_pg, "_wrap_egfr")]] <- profile$unk_egfr
        payload[[paste0(my_pg, "_wrap_scr")]]  <- profile$unk_egfr
        payload[[paste0(my_pg, "_wrap_uacr")]] <- profile$unk_uacr
        session$sendCustomMessage("updateSliderUnknown", payload)
      })

      output[[paste0(my_pg, "_status_bmi")]] <- renderUI({
        inp <- data$resolved_inputs()
        st  <- classify_biomarker_status("bmi", inp$bmi, FALSE)
        lbl <- if (profile$bmi_mode == "hw") sprintf("%.1f • %s", inp$bmi, st$text) else st$text
        span(class = paste("status-pill", st$cls), lbl)
      })
      
      output[[paste0(my_pg, "_status_sbp")]] <- renderUI({
        inp <- data$resolved_inputs()
        st  <- classify_biomarker_status("sbp", inp$sbp_med, profile$unk_sbp)
        span(class = paste("status-pill", st$cls), st$text)
      })
      
      output[[paste0(my_pg, "_status_nhdl")]] <- renderUI({
        inp <- data$resolved_inputs()
        st  <- classify_biomarker_status("non_hdl", inp$nhdl_med, profile$unk_nhdl)
        span(class = paste("status-pill", st$cls), st$text)
      })
      
      output[[paste0(my_pg, "_status_a1c")]] <- renderUI({
        inp <- data$resolved_inputs()
        st  <- classify_biomarker_status("hba1c", inp$a1c_med, profile$unk_a1c)
        span(class = paste("status-pill", st$cls), st$text)
      })
      
      output[[paste0(my_pg, "_status_egfr")]] <- renderUI({
        inp <- data$resolved_inputs()
        st  <- classify_biomarker_status("egfr", inp$egfr_med, profile$unk_egfr)
        lbl <- if (profile$renal_mode == "scr" && !profile$unk_egfr) {
          sprintf("eGFR %.0f • %s", inp$egfr_med, st$text)
        } else {
          st$text
        }
        span(class = paste("status-pill", st$cls), lbl)
      })
      
      output[[paste0(my_pg, "_status_uacr")]] <- renderUI({
        inp <- data$resolved_inputs()
        st  <- classify_biomarker_status("uacr", inp$uacr_med, profile$unk_uacr)
        span(class = paste("status-pill", st$cls), st$text)
      })
    })
  }
  
  comparison_baseline <- reactiveVal(NULL)

  snapshot_profile <- function(pg) {
    profile <- profiles[[pg]]
    inp <- profile_data[[pg]]$resolved_inputs()
    list(
      age = profile$age, sex = profile$sex, dm = profile$dm, smoker = profile$smoker,
      bmi = inp$bmi, sbp = inp$sbp_med, non_hdl = inp$nhdl_med,
      hba1c = inp$a1c_med, egfr = inp$egfr_med, uacr = inp$uacr_med,
      statin = profile$statin, acei = profile$acei, sglt2 = profile$sglt2, glp1 = profile$glp1
    )
  }

  observeEvent(input$launch_explorer, {
    intake_profile <- profiles$p0
    for (var_name in names(control_specs)) {
      val <- input[[paste0("p0_", var_name)]]
      if (is.null(val) || (length(val) == 1 && is.na(val))) {
        val <- intake_profile[[var_name]]
      }
      intake_profile[[var_name]] <- val
      for (pg in pages[-1]) {
        panel_profile <- profiles[[pg]]
        panel_profile[[var_name]] <- val
        update_single_control(session, paste0(pg, "_", var_name), control_specs[[var_name]], val)
      }
    }

    comparison_baseline(snapshot_profile("p0"))
    profile_initialized(TRUE)
    showNotification("Intake baseline saved for ASCVD and CKD.", type = "message", duration = 3)

    nav_show("main_nav", "tab_ascvd")
    nav_show("main_nav", "tab_ckd")
    nav_show("main_nav", "tab_nhanes")
    nav_select("main_nav", "tab_ascvd")
  })

  lock_current_profile <- function(pg) {
    req(profile_initialized())
    comparison_baseline(snapshot_profile(pg))
    showNotification("Updated the shared comparison baseline for ASCVD and CKD.",
                     type = "message", duration = 3)
  }

  observeEvent(input$p1_lock_baseline, lock_current_profile("p1"))
  observeEvent(input$p2_lock_baseline, lock_current_profile("p2"))
  observeEvent(input$p3_lock_baseline, lock_current_profile("p3"))

  observeEvent(input$ckd_year_click, {
    updateSliderInput(session, "slice_yr", value = input$ckd_year_click)
  })
  
  output$nhanes_stratum_badge <- renderUI({
    req(profile_initialized())
    ref <- profile_data$p3$matched_nhanes()
    n_peers <- max(ref$n_unweighted, na.rm = TRUE)
    span(class = "badge bg-secondary",
         sprintf("Matched Stratum: %s | Age %s | %s (n = %d NHANES peers)",
                 profiles$p3$sex, profile_data$p3$age_decade(), profiles$p3$dm, n_peers))
  })
  
  # -----------------------------------------------------------------------
  # PAGE 1 OUTPUTS: ASCVD ICON ARRAY & EXACT SHAPLEY ATTRIBUTION
  # -----------------------------------------------------------------------
  ascvd_breakdown <- reactive({
    req(profile_initialized(), comparison_baseline())
    inp  <- profile_data$p1$resolved_inputs()
    base <- comparison_baseline()
    
    reference <- c(bmi = 23, sbp = 110, non_hdl = 95, hba1c = 5.1, egfr = 95, uacr = 5)
    current   <- c(bmi = inp$bmi, sbp = inp$sbp_med, non_hdl = inp$nhdl_med,
                   hba1c = inp$a1c_med, egfr = inp$egfr_med, uacr = inp$uacr_med)
    labels    <- c("BMI", "Systolic blood pressure", "Non-HDL cholesterol", "HbA1c",
                   "Estimated kidney filtration (eGFR)", "Urine albumin-to-creatinine ratio")
    
    unknown <- c(FALSE, profiles$p1$unk_sbp, profiles$p1$unk_nhdl,
                 profiles$p1$unk_a1c, profiles$p1$unk_egfr, profiles$p1$unk_uacr)
    
    n <- length(current)
    bits <- bitwShiftL(1L, seq_len(n) - 1L)
    masks <- 0L:(2^n - 1L)
    included <- outer(masks, bits, function(mask, bit) bitwAnd(mask, bit) != 0L)
    subset_sizes <- rowSums(included)
    
    predict_percent <- function(values) {
      100 * calc_ascvd_10yr(
        profiles$p1$age, profiles$p1$sex, values[["bmi"]], values[["sbp"]], values[["non_hdl"]],
        values[["hba1c"]], values[["egfr"]], values[["uacr"]], profiles$p1$dm,
        profiles$p1$smoker, profiles$p1$statin, profiles$p1$acei, profiles$p1$sglt2, profiles$p1$glp1
      )
    }
    
    risk <- vapply(seq_along(masks), function(i) {
      values <- reference
      selected <- names(current)[included[i, ]]
      values[selected] <- current[selected]
      predict_percent(values)
    }, numeric(1))
    
    contributions <- vapply(seq_len(n), function(j) {
      without <- which(!included[, j])
      with <- without + bits[j]
      weights <- 1 / (n * choose(n - 1, subset_sizes[without]))
      sum(weights * (risk[with] - risk[without]))
    }, numeric(1))
    
    baseline_score <- round(100 * calc_ascvd_10yr(
      base$age, base$sex, base$bmi, base$sbp, base$non_hdl,
      base$hba1c, base$egfr, base$uacr, base$dm,
      base$smoker, base$statin, base$acei, base$sglt2, base$glp1
    ), 1)
    
    total <- tail(risk, 1)
    displayed_total <- round(total, 1)
    at_risk <- round(displayed_total)
    components <- c(risk[1], contributions[!unknown], sum(contributions[unknown]))
    points <- round_risk_components(components * 10, round(displayed_total * 10)) / 10
    icons <- round_risk_components(components, at_risk)
    
    list(
      score = displayed_total,
      baseline_score = baseline_score,
      at_risk = at_risk,
      unknown_icons = min(at_risk, max(0, tail(icons, 1))),
      rows = tibble(
        label = c("Starting risk (reference profile)", labels[!unknown]),
        points = head(points, -1),
        icons = head(icons, -1)
      )
    )
  })
  
  output$ascvd_baseline_delta_badge <- renderUI({
    req(profile_initialized())
    b <- ascvd_breakdown()
    diff_val <- round(b$score - b$baseline_score, 1)
    if (diff_val < 0) {
      span(class = "badge bg-success", sprintf("Current: %.1f%% (%.1f%% vs. Comparison Baseline %.1f%%)", b$score, diff_val, b$baseline_score))
    } else if (diff_val > 0) {
      span(class = "badge bg-danger", sprintf("Current: %.1f%% (+%.1f%% vs. Comparison Baseline %.1f%%)", b$score, diff_val, b$baseline_score))
    } else {
      span(class = "badge bg-secondary", sprintf("Comparison Baseline: %.1f%%", b$baseline_score))
    }
  })
  
  output$ascvd_score_ui <- renderUI({
    req(profile_initialized())
    div(class = "ascvd-score", sprintf("%.1f%%", ascvd_breakdown()$score))
  })
  
  output$ascvd_grid_ui <- renderUI({
    req(profile_initialized())
    breakdown <- ascvd_breakdown()
    states <- c(rep("risk-mod", breakdown$at_risk - breakdown$unknown_icons),
                rep("risk-unknown", breakdown$unknown_icons),
                rep("risk-safe", 100 - breakdown$at_risk))
    div(
      class = "icon-grid-100",
      lapply(states, function(state) {
        tags$span(class = paste("person-cell", state), `aria-hidden` = "true", shiny::icon("person"))
      })
    )
  })
  
  output$ascvd_shapley_ui <- renderUI({
    req(profile_initialized())
    rows <- ascvd_breakdown()$rows
    div(
      class = "shapley-grid",
      lapply(seq_len(nrow(rows)), function(i) {
        icons <- rows$icons[i]
        points <- rows$points[i]
        div(
          class = "ascvd-component",
          div(class = "ascvd-component-heading",
              tags$strong(rows$label[i]),
              span(if (i == 1L) sprintf("%.1f%%", points) else sprintf("%+.1f%%", points))),
          if (icons != 0) {
            div(
              class = "ascvd-component-icons risk-mod",
              `aria-hidden` = "true",
              if (icons < 0) span("−"),
              lapply(seq_len(abs(icons)), function(k) shiny::icon("person"))
            )
          }
        )
      })
    )
  })
  
  # -----------------------------------------------------------------------
  # PAGE 2 OUTPUTS: 20-YR KIDNEY TRAJECTORY & CROSS-SECTION BAR
  # -----------------------------------------------------------------------
  ckd_setting_slopes <- reactive({
    req(profile_initialized(), comparison_baseline())
    inp  <- profile_data$p2$resolved_inputs()
    base <- comparison_baseline()
    slp_curr <- calc_egfr_slopes(inp$sbp_med, inp$a1c_med, inp$uacr_med,
                                 profiles$p2$acei, profiles$p2$sglt2, profiles$p2$glp1)
    slp_base <- calc_egfr_slopes(base$sbp, base$hba1c, base$uacr,
                                 base$acei, base$sglt2, base$glp1)
    list(current = slp_curr, baseline = slp_base)
  })
  
  output$ckd_slopes <- renderUI({
    req(profile_initialized())
    slopes <- ckd_setting_slopes()
    div(
      class = "d-flex flex-wrap align-items-center gap-2",
      span(class = "badge rounded-pill text-white", style = "background-color: #047857;",
           sprintf("Healthy: -%.2f/yr", slopes$current$base)),
      span(class = "badge rounded-pill text-white bg-secondary",
           sprintf("Comparison Baseline: -%.2f/yr", slopes$baseline$total_loss)),
      span(class = "badge rounded-pill text-white bg-dark",
           sprintf("Current: -%.2f/yr", slopes$current$total_loss))
    )
  })
  
  output$ckd_ribbon_plot <- renderGirafe({
    req(profile_initialized(), comparison_baseline())
    inp      <- profile_data$p2$resolved_inputs()
    base     <- comparison_baseline()
    yr_slice <- input$slice_yr
    
    slopes   <- ckd_setting_slopes()
    slp_curr <- slopes$current
    slp_base <- slopes$baseline
    slp_low  <- calc_egfr_slopes(inp$sbp_low, inp$a1c_low, inp$uacr_low,
                                 profiles$p2$acei, profiles$p2$sglt2, profiles$p2$glp1)
    slp_high <- calc_egfr_slopes(inp$sbp_high, inp$a1c_high, inp$uacr_high,
                                 profiles$p2$acei, profiles$p2$sglt2, profiles$p2$glp1)
    
    df_time <- tibble(year = 0:20) %>%
      mutate(
        e0              = inp$egfr_med,
        healthy_line    = pmax(5, e0 - slp_curr$base * year),
        wedge_bp_bot    = pmax(5, healthy_line - slp_curr$bp * year),
        wedge_a1c_bot   = pmax(5, wedge_bp_bot - slp_curr$a1c * year),
        target_line     = pmax(5, wedge_a1c_bot - slp_curr$uacr * year),
        status_quo_line = pmax(5, base$egfr - slp_base$total_loss * year),
        unc_upper       = pmax(5, inp$egfr_low  - slp_low$total_loss * year),
        unc_lower       = pmax(5, inp$egfr_high - slp_high$total_loss * year)
      )
    
    wedges_df <- bind_rows(
      df_time %>% transmute(year, ymax = healthy_line, ymin = wedge_bp_bot,
                            Wedge = "Excess BP Penalty",
                            tip = sprintf("BP Penalty: -%0.2f mL/min/yr", slp_curr$bp)),
      df_time %>% transmute(year, ymax = wedge_bp_bot, ymin = wedge_a1c_bot,
                            Wedge = "Glycemic (HbA1c) Penalty",
                            tip = sprintf("HbA1c Penalty: -%0.2f mL/min/yr", slp_curr$a1c)),
      df_time %>% transmute(year, ymax = wedge_a1c_bot, ymin = target_line,
                            Wedge = "Albuminuria (uACR) Penalty",
                            tip = sprintf("uACR Glomerular Penalty: -%0.2f mL/min/yr", slp_curr$uacr))
    )
    
    any_unk <- profiles$p2$unk_sbp || profiles$p2$unk_a1c || profiles$p2$unk_egfr || profiles$p2$unk_uacr
    
    p <- ggplot() +
      geom_ribbon_interactive(
        data = wedges_df,
        aes(x = year, ymin = ymin, ymax = ymax, fill = Wedge, tooltip = tip),
        alpha = 0.55
      )
    
    if (any_unk) {
      p <- p + geom_ribbon_interactive(
        data = df_time,
        aes(x = year, ymin = unc_lower, ymax = unc_upper),
        fill = "#f59e0b", alpha = 0.28,
        tooltip = "Epistemic Uncertainty Cone (10th-90th NHANES Percentiles)"
      )
    }
    
    p <- p +
      geom_hline(yintercept = 15, color = "#b91c1c", linewidth = 0.8) +
      annotate("text", x = Inf, y = 15, label = "Kidney Failure Threshold",
               hjust = -0.05, vjust = 0.5, color = "#b91c1c", size = 3) +
      geom_vline(xintercept = yr_slice, linetype = "longdash",
                 color = "#1e293b", linewidth = 1.0) +
      annotate("label", x = yr_slice, y = 113, label = sprintf("Year %d", yr_slice),
               size = 3.1, fontface = "bold", fill = "#f1f5f9", color = "#0f172a") +
      geom_line(
        data = df_time, aes(x = year, y = healthy_line, linetype = "Healthy Conditions"),
        color = "#10b981", linewidth = 1.0
      ) +
      geom_line(
        data = df_time, aes(x = year, y = status_quo_line, linetype = "Comparison Baseline"),
        color = "#64748b", linewidth = 1.8
      ) +
      geom_line(
        data = df_time, aes(x = year, y = target_line, linetype = "Current Setting"),
        color = "#0f172a", linewidth = 1.3
      ) +
      geom_point_interactive(
        data = filter(df_time, year >= 1),
        aes(x = year, y = target_line,
            data_id = paste0("year:", year),
            tooltip = sprintf("Click to select Year %d (eGFR: %.1f)", year, target_line)),
        size = 2.5, color = "#0f172a"
      ) +
      scale_linetype_manual(
        name = NULL,
        values = c("Healthy Conditions" = "dashed", "Comparison Baseline" = "dotted",
                   "Current Setting" = "solid"),
        breaks = c("Healthy Conditions", "Comparison Baseline", "Current Setting"),
        guide = guide_legend(
          order = 1, nrow = 1,
          override.aes = list(colour = c("#10b981", "#64748b", "#0f172a"))
        )
      ) +
      scale_fill_manual(values = c(
        "Excess BP Penalty"          = "#fb7185",
        "Glycemic (HbA1c) Penalty"   = "#c084fc",
        "Albuminuria (uACR) Penalty" = "#fbbf24"
      ), guide = guide_legend(order = 2, nrow = 1)) +
      scale_y_continuous(limits = c(0, 120), breaks = seq(0, 120, 20)) +
      coord_cartesian(clip = "off") +
      labs(
        title = "A. 20-Year Filtration Trajectory (Click Any Year Dot)",
        x = "Years from Baseline (t = 0 to 20)",
        y = "eGFR (mL/min/1.73m²)",
        fill = NULL
      ) +
      theme_minimal(base_size = 11) +
      theme(
        plot.title = element_text(face = "bold", size = 11.5),
        legend.position = "bottom",
        legend.box = "vertical",
        plot.margin = margin(5.5, 110, 5.5, 5.5),
        legend.text = element_text(size = 8.5),
        panel.grid.minor = element_blank()
      )
    
    girafe(
      ggobj = p, width_svg = 7.2, height_svg = 4.1,
      options = list(opts_hover(css = "opacity:0.9;"))
    )
  })
  
  output$ckd_cross_section_bar <- renderGirafe({
    req(profile_initialized(), comparison_baseline())
    inp      <- profile_data$p2$resolved_inputs()
    base     <- comparison_baseline()
    yr_slice <- input$slice_yr
    e0       <- inp$egfr_med
    
    slp_curr <- calc_egfr_slopes(inp$sbp_med, inp$a1c_med, inp$uacr_med,
                                 profiles$p2$acei, profiles$p2$sglt2, profiles$p2$glp1)
    slp_base <- calc_egfr_slopes(base$sbp, base$hba1c, base$uacr,
                                 base$acei, base$sglt2, base$glp1)
    
    decompose_at_year <- function(e_start, slp, scenario_label) {
      raw_aging <- slp$base * yr_slice
      raw_bp    <- slp$bp   * yr_slice
      raw_a1c   <- slp$a1c  * yr_slice
      raw_uacr  <- slp$uacr * yr_slice
      raw_tot   <- raw_aging + raw_bp + raw_a1c + raw_uacr
      
      rem_egfr    <- max(5, e_start - raw_tot)
      actual_drop <- e_start - rem_egfr
      scale_f     <- if (raw_tot > 0) actual_drop / raw_tot else 0
      
      tibble(
        Scenario = scenario_label,
        Component = factor(
          c("Excess BP Penalty", "Glycemic (HbA1c) Penalty", "Albuminuria (uACR) Penalty",
            "Normal Aging (-0.85/yr)", "Projected eGFR"),
          levels = c("Excess BP Penalty", "Glycemic (HbA1c) Penalty", "Albuminuria (uACR) Penalty",
                     "Normal Aging (-0.85/yr)", "Projected eGFR")
        ),
        ml_min = c(
          raw_bp    * scale_f,
          raw_a1c   * scale_f,
          raw_uacr  * scale_f,
          raw_aging * scale_f,
          rem_egfr
        )
      )
    }
    
    bar_df <- bind_rows(
      decompose_at_year(base$egfr, slp_base, "Intake\nBaseline"),
      decompose_at_year(e0,        slp_curr, "Current\nSetting")
    ) %>%
      mutate(
        Scenario = factor(Scenario, levels = c("Intake\nBaseline", "Current\nSetting")),
        tip = sprintf("%s (%s at Year %d): %0.1f mL/min/1.73m²",
                      gsub("\n", " ", Scenario), Component, yr_slice, ml_min)
      )
    
    rem_sq   <- bar_df %>% filter(Scenario == "Intake\nBaseline", Component == "Projected eGFR") %>% pull(ml_min)
    rem_tgt  <- bar_df %>% filter(Scenario == "Current\nSetting", Component == "Projected eGFR") %>% pull(ml_min)
    net_gain <- round(rem_tgt - rem_sq, 1)
    gain_sub <- if (net_gain > 0) {
      sprintf("Net Kidney Function Saved at Yr %d: +%0.1f mL/min", yr_slice, net_gain)
    } else if (net_gain < 0) {
      sprintf("Net Difference vs. Comparison Baseline: %0.1f mL/min", net_gain)
    } else {
      sprintf("Adjust sliders below to see Year %d eGFR difference", yr_slice)
    }
    
    preserved_labels <- bar_df %>%
      filter(Component == "Projected eGFR")
    
    p_bar <- ggplot(bar_df, aes(x = Scenario, y = ml_min, fill = Component)) +
      geom_col_interactive(aes(tooltip = tip, data_id = Component), width = 0.58, color = "#ffffff", linewidth = 0.3) +
      geom_hline(yintercept = base$egfr, linetype = "dotted", color = "#475569", linewidth = 0.7) +
      geom_text(
        data = preserved_labels,
        aes(x = Scenario, y = ml_min / 2, label = sprintf("%0.1f", ml_min)),
        inherit.aes = FALSE, color = "#ffffff", fontface = "bold", size = 3.6
      ) +
      scale_fill_manual(
        values = c(
          "Excess BP Penalty"          = "#fb7185",
          "Glycemic (HbA1c) Penalty"   = "#c084fc",
          "Albuminuria (uACR) Penalty" = "#fbbf24",
          "Normal Aging (-0.85/yr)"    = "#cbd5e1",
          "Projected eGFR"             = "#0f766e"
        ),
        guide = guide_legend(ncol = 2)
      ) +
      scale_y_continuous(limits = c(0, 120), breaks = seq(0, 120, 20)) +
      labs(
        title    = sprintf("B. Year %d Cross-Section Breakdown", yr_slice),
        subtitle = gain_sub,
        x        = NULL,
        y        = "eGFR at Year 0 (mL/min/1.73 m²)",
        fill     = NULL
      ) +
      theme_minimal(base_size = 11) +
      theme(
        plot.title    = element_text(face = "bold", size = 11.5),
        plot.subtitle = element_text(size = 9.5, color = "#0f766e", face = "bold"),
        legend.position = "bottom",
        legend.text   = element_text(size = 8),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank()
      )
    
    girafe(
      ggobj = p_bar, width_svg = 5.0, height_svg = 4.1,
      options = list(opts_hover(css = "opacity:0.9;stroke:#0f172a;stroke-width:1.2px;"))
    )
  })
  
  # -----------------------------------------------------------------------
  # PAGE 3 OUTPUTS: SURVEY-WEIGHTED NHANES DISTRIBUTIONS WITH VIRIDIS AUC
  # -----------------------------------------------------------------------
  output$nhanes_auc_plot <- renderGirafe({
    req(profile_initialized())
    sub_df <- profile_data$p3$matched_cohort_microdata()
    ref    <- profile_data$p3$matched_nhanes()
    inp    <- profile_data$p3$resolved_inputs()
    
    dens_all <- map_dfr(seq_len(nrow(biomarker_meta)), function(i) {
      build_auc_density(sub_df, biomarker_meta[i, ])
    })
    
    user_markers <- biomarker_meta %>%
      mutate(
        val         = c(inp$bmi, inp$sbp_med, inp$nhdl_med, inp$a1c_med, inp$egfr_med, inp$uacr_med),
        val_clamped = pmin(xmax, pmax(xmin, val)),
        is_unk      = c(FALSE, profiles$p3$unk_sbp, profiles$p3$unk_nhdl, profiles$p3$unk_a1c, profiles$p3$unk_egfr, profiles$p3$unk_uacr)
      ) %>%
      left_join(ref, by = "biomarker") %>%
      mutate(
        tip = sprintf(
          "%s\nPatient Value: %0.1f %s\nNHANES Peer Median: %0.1f (IQR: %0.1f–%0.1f | 10th–90th: %0.1f–%0.1f)",
          as.character(label), val, ifelse(is_unk, "[Imputed Peer Median]", ""),
          p50, p25, p75, p10, p90
        )
      )
    
    p <- ggplot() +
      geom_ribbon_interactive(
        data = dens_all,
        aes(x = x, ymin = 0, ymax = y, fill = zone, group = interaction(label, zone),
            tooltip = paste0(label, " — ", zone)),
        alpha = 0.68
      ) +
      geom_line(data = dens_all, aes(x = x, y = y, group = label),
                color = "#1e293b", linewidth = 0.55) +
      geom_vline(data = user_markers, aes(xintercept = p50),
                 color = "#334155", linetype = "dotted", linewidth = 0.75) +
      geom_vline_interactive(
        data = user_markers,
        aes(xintercept = val_clamped, tooltip = tip),
        color = "#0f172a", linewidth = 1.25
      ) +
      geom_point_interactive(
        data = user_markers,
        aes(x = val_clamped, y = 1.03, shape = is_unk, tooltip = tip),
        size = 3.6, color = "#0f172a", fill = "#ffffff", stroke = 1.2
      ) +
      facet_wrap(~ label, scales = "free_x", ncol = 3) +
      scale_fill_manual(
        name = "Clinical Risk AUC Zone:",
        values = c(
          "Normal"                = "#fde725ff",
          "Borderline / Elevated" = "#22a884ff",
          "High Risk"             = "#440154ff"
        )
      ) +
      scale_shape_manual(
        name = "Patient Marker:",
        values = c("FALSE" = 19, "TRUE" = 21),
        labels = c("FALSE" = "Known Patient Input (Solid Line)", "TRUE" = "Imputed NHANES Median ([? Unknown])")
      ) +
      scale_y_continuous(limits = c(0, 1.15), breaks = NULL) +
      labs(
        x = NULL, y = "Relative Peer Frequency",
        caption = "Shaded AUC = Survey-weighted NHANES peer distribution colored by clinical guidelines | Dotted line = Peer Median (50th) | Solid line = Patient Value"
      ) +
      theme_minimal(base_size = 11.5) +
      theme(
        legend.position = "top",
        strip.text = element_text(face = "bold", size = 11),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank()
      )
    
    girafe(ggobj = p, width_svg = 12.0, height_svg = 3.8,
           options = list(opts_hover(css = "opacity:0.9;stroke:#0f172a;stroke-width:1.5px;")))
  })
}

shinyApp(ui, server)