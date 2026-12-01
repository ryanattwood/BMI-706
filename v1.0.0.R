# =========================================================================
# app.R - Cardiorenal Risk & Trajectory Explorer
# Full-Slider & Value Hover Tooltips + Independent Decks + Zero-Flash UI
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
# 2. CLINICAL THRESHOLDS, PLAIN-LANGUAGE DEFINITIONS & DENSITY HELPERS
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

# Central plain-language glossary shared across labels, badges, sliders, and cards
clinical_defs <- list(
  dm      = "Blood Sugar Status: Whether a clinician has diagnosed Prediabetes or Diabetes.",
  bmi     = "BMI (Body Mass Index): Weight relative to height. Healthy target is 18.5–24.9 kg/m²; 25–29.9 is overweight; ≥30 is obesity.",
  sbp     = "Systolic Blood Pressure: Top number in a blood pressure reading — pressure in arteries when the heart beats. Normal is below 120 mmHg.",
  non_hdl = "Non-HDL Cholesterol: Total Cholesterol minus 'good' HDL cholesterol — measures all plaque-forming cholesterol particles. Optimal is below 130 mg/dL.",
  hba1c   = "HbA1c (Hemoglobin A1c): Average blood sugar over the past 2–3 months. Normal is below 5.7%; 5.7–6.4% is prediabetes; ≥6.5% indicates diabetes.",
  egfr    = "Kidney Filtration (eGFR): Estimated Glomerular Filtration Rate — how well kidneys filter waste from blood. HIGHER is healthier: ≥90 is normal; <60 indicates chronic kidney disease.",
  scr     = "Blood Creatinine: Waste product filtered by the kidneys used to calculate eGFR. Lower values (~0.6–1.2 mg/dL) reflect stronger kidney filtration.",
  uacr    = "Urine Protein (uACR): Urine Albumin-to-Creatinine Ratio — measures protein leaking into urine, an early sign of kidney filter strain. Normal is below 30 mg/g.",
  statin  = "Statin Therapy: Cholesterol-lowering medication (e.g., atorvastatin, rosuvastatin) that reduces arterial plaque and heart attack/stroke risk.",
  acei    = "ACEi / ARB Therapy: Blood pressure medication (e.g., lisinopril, losartan) that lowers pressure inside delicate kidney filters.",
  sglt2   = "SGLT2 Inhibitor: Kidney- and heart-protective pill (e.g., empagliflozin, dapagliflozin) shown in trials to slow kidney decline and cut cardiovascular risk.",
  glp1    = "GLP-1 Receptor Agonist: Metabolic & heart-protective therapy (e.g., semaglutide, liraglutide) that lowers blood sugar, weight, and cardiovascular risk.",
  ref_row = "Starting Risk: Estimated 10-year heart attack or stroke risk for a person of the same age, sex, smoking, and diabetes status when all six modifiable biomarkers sit at ideal healthy reference levels."
)

# Attach hover tooltip to any UI element (card headers, checkboxes, labels, badges, or entire sliders)
with_hover_tip <- function(ui_el, text, placement = "top") {
  bslib::tooltip(
    ui_el,
    text,
    placement = placement,
    options = list(trigger = "hover", delay = list(show = 120, hide = 60))
  )
}

# Standalone (i) badge for card titles
info_tip <- function(text, placement = "top") {
  with_hover_tip(
    tags$span(
      class = "info-icon-btn",
      tabindex = "0",
      `aria-label` = text,
      shiny::icon("circle-info")
    ),
    text,
    placement = placement
  )
}

# Survey-weighted percentile rank of a patient's value within their matched NHANES peer group
calc_peer_percentile <- function(df_sub, var_col, val) {
  df_valid <- df_sub %>%
    filter(!is.na(.data[[var_col]]), !is.na(WT_POOL), WT_POOL > 0)
  if (nrow(df_valid) == 0 || is.na(val)) return(NA_integer_)
  x <- df_valid[[var_col]]
  w <- df_valid$WT_POOL
  pct <- 100 * sum(w[x <= val]) / sum(w)
  as.integer(pmin(99, pmax(1, round(pct))))
}

# Classify active biomarker value for the live clinical range badge next to each label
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
      list(text = "Stage 1 High BP (130–139)", cls = "status-border")
    } else {
      list(text = "Stage 2 High BP (≥140)", cls = "status-high")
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
    res$text <- sprintf("Peer Median %.1f • %s", val, res$text)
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

# Wrap entire slider container in bslib::tooltip so hovering ANYWHERE on the slider shows the explanation
risk_slider_wrap <- function(wrap_id, slider_tag, min_v, max_v, cut1, cut2,
                             target_hint, tooltip_text = NULL,
                             reverse = FALSE, low_cut = NULL) {
  grad_css <- make_track_gradient(min_v, max_v, cut1, cut2, reverse = reverse, low_cut = low_cut)
  box <- div(
    id = wrap_id,
    class = "risk-slider-box",
    style = sprintf("--track-gradient: %s;", grad_css),
    slider_tag,
    div(class = "zone-caption", target_hint)
  )
  if (!is.null(tooltip_text)) {
    with_hover_tip(box, tooltip_text, placement = "top")
  } else {
    box
  }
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
# 4. REUSABLE CONTROL DECK BUILDER WITH FULL-SLIDER & BADGE HOVER TOOLTIPS
# -------------------------------------------------------------------------
build_control_deck <- function(prefix, is_splash = FALSE) {
  id <- function(name) paste0(prefix, "_", name)
  
  # Single outer hover wrapper covers the label, the (i) icon, AND the live status/value pill
  label_with_tip <- function(lbl_text, tip_text, status_id) {
    with_hover_tip(
      div(
        class = "d-flex align-items-center gap-1 flex-wrap hover-label-target",
        tags$label(lbl_text),
        tags$span(class = "info-icon-btn", shiny::icon("circle-info")),
        uiOutput(status_id, inline = TRUE)
      ),
      tip_text
    )
  }
  
  zone_key_ui <- div(
    class = "d-flex align-items-center gap-2 small text-muted",
    span("Range Key:"),
    with_hover_tip(
      span(class = "status-pill status-normal hover-label-target", "Normal / Safe"),
      "Values in the yellow zone meet healthy clinical guideline targets."
    ),
    with_hover_tip(
      span(class = "status-pill status-border hover-label-target", "Borderline / Elevated"),
      "Values in the teal zone are mildly or moderately outside optimal guideline targets."
    ),
    with_hover_tip(
      span(class = "status-pill status-high hover-label-target", "High Risk"),
      "Values in the purple zone carry substantially higher cardiovascular or kidney risk."
    )
  )
  
  header_ui <- if (is_splash) {
    card_header(
      class = "d-flex flex-wrap justify-content-between align-items-center gap-2 py-3 bg-light",
      div(
        tags$strong(class = "fs-6", "Baseline Health & Lab Intake"),
        div(class = "text-muted small",
            "Hover over any slider, label, or value badge for a plain-English explanation. Missing a lab? Check 'Unknown' to substitute the matched U.S. peer median.")
      ),
      zone_key_ui
    )
  } else {
    card_header(
      class = "d-flex flex-wrap justify-content-between align-items-center gap-2 py-2 bg-light",
      div(
        tags$strong("Interactive 'What-If' Sliders"),
        span(class = "text-muted small ms-2", "Hover any slider or badge for definitions • Drag handles into the yellow safe zone to test changes")
      ),
      div(
        class = "d-flex flex-wrap align-items-center gap-2",
        zone_key_ui,
        actionButton(id("reset_baseline"), "Reset Page to Baseline",
                     icon = shiny::icon("rotate-left"),
                     class = "btn-sm btn-outline-secondary"),
        actionButton(id("lock_baseline"), "Save Current as New Baseline",
                     class = "btn-sm btn-outline-primary")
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
          div(class = "control-col-title", "1. Background & Body Size"),
          fluidRow(
            column(7, sliderInput(id("age"), "Age (30–79 yrs)", 30, 79, 55, step = 1, width = "100%")),
            column(5, selectInput(id("sex"), "Sex", c("Male", "Female"), selected = "Male", width = "100%"))
          ),
          fluidRow(
            column(
              7,
              with_hover_tip(
                div(
                  selectInput(
                    id("dm"),
                    tagList("Blood Sugar Status ", tags$span(class = "info-icon-btn", shiny::icon("circle-info"))),
                    c("No Diabetes", "Prediabetes", "Diabetes"),
                    selected = "No Diabetes", width = "100%"
                  )
                ),
                clinical_defs$dm
              )
            ),
            column(5, div(class = "pt-4", checkboxInput(id("smoker"), "Current Smoker", value = FALSE)))
          ),
          div(class = "d-flex justify-content-between align-items-center Lab-hdr mt-1",
              label_with_tip("BMI (kg/m²)", clinical_defs$bmi, id("status_bmi"))),
          radioButtons(id("bmi_mode"), NULL,
                       choices = c("BMI Slider" = "direct", "Height & Weight" = "hw"),
                       selected = "direct", inline = TRUE),
          conditionalPanel(
            condition = sprintf("input['%s'] == 'direct'", id("bmi_mode")),
            risk_slider_wrap(
              wrap_id = id("wrap_bmi"),
              slider_tag = sliderInput(id("bmi"), NULL, 18, 48, 27.5, step = 0.5, ticks = FALSE, width = "100%"),
              min_v = 18, max_v = 48, cut1 = 25, cut2 = 30, low_cut = 18.5,
              target_hint = "Healthy: 18.5–24.9 | Overweight: 25–29.9 | Obesity: ≥30",
              tooltip_text = clinical_defs$bmi
            )
          ),
          conditionalPanel(
            condition = sprintf("input['%s'] == 'hw'", id("bmi_mode")),
            with_hover_tip(
              div(
                fluidRow(
                  column(4, numericInput(id("ht_ft"), "Ft", 5, min = 4, max = 7)),
                  column(4, numericInput(id("ht_in"), "In", 10, min = 0, max = 11)),
                  column(4, numericInput(id("wt_lb"), "Lbs", 192, min = 80, max = 450))
                ),
                div(class = "zone-caption text-start mt-1", "Healthy BMI Target: 18.5–24.9 kg/m²")
              ),
              clinical_defs$bmi
            )
          )
        ),
        
        # COLUMN 2: VASCULAR, LIPID & GLYCEMIC LABS
        div(
          class = "control-col",
          div(class = "control-col-title", "2. Blood Pressure, Cholesterol & Sugar"),
          
          # SYSTOLIC BP
          div(class = "d-flex justify-content-between align-items-center Lab-hdr",
              label_with_tip("Systolic BP (mmHg)", clinical_defs$sbp, id("status_sbp")),
              with_hover_tip(
                div(checkboxInput(id("unk_sbp"), "Unknown", FALSE)),
                "Check if Systolic BP is unknown — substitutes the median from matched U.S. peers."
              )),
          risk_slider_wrap(
            wrap_id = id("wrap_sbp"),
            slider_tag = sliderInput(id("sbp"), NULL, 90, 195, 128, step = 2, ticks = FALSE, width = "100%"),
            min_v = 90, max_v = 195, cut1 = 120, cut2 = 140,
            target_hint = "Normal: <120 | Elevated/Stage 1: 120–139 | Stage 2: ≥140",
            tooltip_text = clinical_defs$sbp
          ),
          
          # NON-HDL CHOLESTEROL
          div(class = "d-flex justify-content-between align-items-center Lab-hdr mt-2",
              label_with_tip("Non-HDL Chol (mg/dL)", clinical_defs$non_hdl, id("status_nhdl")),
              with_hover_tip(
                div(checkboxInput(id("unk_nhdl"), "Unknown", FALSE)),
                "Check if Non-HDL Cholesterol is unknown — substitutes the median from matched U.S. peers."
              )),
          risk_slider_wrap(
            wrap_id = id("wrap_nhdl"),
            slider_tag = sliderInput(id("non_hdl"), NULL, 60, 250, 140, step = 5, ticks = FALSE, width = "100%"),
            min_v = 60, max_v = 250, cut1 = 130, cut2 = 160,
            target_hint = "Optimal: <130 | Borderline: 130–159 | High: ≥160",
            tooltip_text = clinical_defs$non_hdl
          ),
          
          # HBA1C
          div(class = "d-flex justify-content-between align-items-center Lab-hdr mt-2",
              label_with_tip("HbA1c (%)", clinical_defs$hba1c, id("status_a1c")),
              with_hover_tip(
                div(checkboxInput(id("unk_a1c"), "Unknown", FALSE)),
                "Check if HbA1c is unknown — substitutes the median from matched U.S. peers."
              )),
          risk_slider_wrap(
            wrap_id = id("wrap_a1c"),
            slider_tag = sliderInput(id("hba1c"), NULL, 4.8, 11.5, 5.6, step = 0.1, ticks = FALSE, width = "100%"),
            min_v = 4.8, max_v = 11.5, cut1 = 5.7, cut2 = 6.5,
            target_hint = "Normal: <5.7% | Prediabetes: 5.7–6.4% | Diabetes: ≥6.5% (Goal <7%)",
            tooltip_text = clinical_defs$hba1c
          )
        ),
        
        # COLUMN 3: RENAL FILTRATION & ALBUMINURIA
        div(
          class = "control-col",
          div(class = "control-col-title", "3. Kidney Function Labs"),
          
          # EGFR / SERUM CREATININE
          div(class = "d-flex justify-content-between align-items-center Lab-hdr",
              label_with_tip("Kidney Filtration (eGFR)", clinical_defs$egfr, id("status_egfr")),
              with_hover_tip(
                div(checkboxInput(id("unk_egfr"), "Unknown", FALSE)),
                "Check if Kidney Filtration (eGFR/Creatinine) is unknown — substitutes the median from matched U.S. peers."
              )),
          radioButtons(id("renal_mode"), NULL,
                       choices = c("Direct eGFR" = "egfr", "Blood Creatinine" = "scr"),
                       selected = "egfr", inline = TRUE),
          conditionalPanel(
            condition = sprintf("input['%s'] == 'egfr'", id("renal_mode")),
            risk_slider_wrap(
              wrap_id = id("wrap_egfr"),
              slider_tag = sliderInput(id("egfr"), NULL, 15, 120, 82, step = 1, ticks = FALSE, width = "100%"),
              min_v = 15, max_v = 120, cut1 = 60, cut2 = 90, reverse = TRUE,
              target_hint = "Higher is better — Kidney Disease: <60 | Mild Decrease: 60–89 | Normal: ≥90",
              tooltip_text = clinical_defs$egfr
            )
          ),
          conditionalPanel(
            condition = sprintf("input['%s'] == 'scr'", id("renal_mode")),
            risk_slider_wrap(
              wrap_id = id("wrap_scr"),
              slider_tag = sliderInput(id("scr"), NULL, 0.4, 4.0, 1.05, step = 0.05, ticks = FALSE, width = "100%"),
              min_v = 0.4, max_v = 4.0, cut1 = 1.25, cut2 = 1.65,
              target_hint = "Typical Adult Creatinine: ~0.6–1.1 (F) / ~0.7–1.3 (M) mg/dL",
              tooltip_text = clinical_defs$scr
            )
          ),
          
          # URINE ACR
          div(class = "d-flex justify-content-between align-items-center Lab-hdr mt-2",
              label_with_tip("Urine Protein (uACR, mg/g)", clinical_defs$uacr, id("status_uacr")),
              with_hover_tip(
                div(checkboxInput(id("unk_uacr"), "Unknown", FALSE)),
                "Check if Urine Protein (uACR) is unknown — substitutes the median from matched U.S. peers."
              )),
          risk_slider_wrap(
            wrap_id = id("wrap_uacr"),
            slider_tag = sliderInput(id("uacr"), NULL, 5, 440, 15, step = 5, ticks = FALSE, width = "100%"),
            min_v = 5, max_v = 440, cut1 = 30, cut2 = 300,
            target_hint = "Normal: <30 | Moderate Leak: 30–299 | High Leak: ≥300",
            tooltip_text = clinical_defs$uacr
          )
        ),
        
        # COLUMN 4: CURRENT / TARGET THERAPIES
        div(
          class = "control-col",
          div(class = "control-col-title",
              if (is_splash) "4. Current Medications" else "4. Protective Medications (What-If)"),
          p(class = "small text-muted mb-2",
            if (is_splash) "Hover any medication to read how it works; check any currently taken:"
            else "Hover any medication to read how it works; check to simulate risk reduction:"),
          div(
            class = "therapy-box",
            with_hover_tip(
              div(checkboxInput(
                id("statin"),
                tagList("Statin (Cholesterol) ", tags$span(class = "info-icon-btn", shiny::icon("circle-info"))),
                FALSE
              )),
              clinical_defs$statin
            ),
            with_hover_tip(
              div(checkboxInput(
                id("acei"),
                tagList("ACEi / ARB (BP & Kidney) ", tags$span(class = "info-icon-btn", shiny::icon("circle-info"))),
                FALSE
              )),
              clinical_defs$acei
            ),
            with_hover_tip(
              div(checkboxInput(
                id("sglt2"),
                tagList("SGLT2 Inhibitor ", tags$span(class = "info-icon-btn", shiny::icon("circle-info"))),
                FALSE
              )),
              clinical_defs$sglt2
            ),
            with_hover_tip(
              div(checkboxInput(
                id("glp1"),
                tagList("GLP-1 Receptor Agonist ", tags$span(class = "info-icon-btn", shiny::icon("circle-info"))),
                FALSE
              )),
              clinical_defs$glp1
            )
          ),
          div(
            class = "mt-2 p-2 rounded small",
            style = "background:#f1f5f9; color:#334155; font-size:0.74rem; line-height:1.35;",
            tags$strong("Tip: "),
            "Hover anywhere over a slider bar, value badge, or medication row for a plain-English definition. On Kidney Filtration (eGFR), ",
            tags$strong("higher is healthier (≥90)"), "."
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
        if (id && id.startsWith('year:')) {
          Shiny.setInputValue('ckd_year_click', Number(id.slice(5)), {priority: 'event'});
        }
      }, true);
      
      // Auto-dismiss slider hover tooltip the instant the user presses down to drag a slider handle
      // so the tooltip never covers the live numeric bubble while sliding
      document.addEventListener('pointerdown', function(event) {
        const sliderBox = event.target.closest('.risk-slider-box');
        if (sliderBox && window.bootstrap && bootstrap.Tooltip) {
          try {
            const tip = bootstrap.Tooltip.getInstance(sliderBox);
            if (tip) tip.hide();
          } catch (e) {}
        }
      }, true);
      
      // Dim slider track slightly only when Unknown checkbox is active
      Shiny.addCustomMessageHandler('updateSliderUnknown', function(msg) {
        Object.keys(msg).forEach(function(wrapId) {
          const el = document.getElementById(wrapId);
          if (!el) return;
          el.classList.toggle('is-unk', Boolean(msg[wrapId]));
        });
      });
    "))),
    tags$head(tags$style(HTML("
      /* Eliminate Shiny container gray fade/flicker during fast reactive updates */
      .recalculating, .shiny-bound-output.recalculating {
        opacity: 1 !important;
        transition: none !important;
      }
      /* Ensure Bootstrap hover tooltips never intercept mouse clicks on slider handles */
      .tooltip { pointer-events: none !important; }
      .tooltip-inner { max-width: 310px; text-align: left; font-size: 0.78rem; line-height: 1.35; }
      
      #ckd_ribbon_plot [data-id^='year:'] { cursor: pointer; }
      
      .hover-label-target { cursor: help; }
      .info-icon-btn {
        color: #64748b;
        font-size: 0.78rem;
        cursor: help;
        margin-left: 2px;
        transition: color 0.15s ease;
      }
      .hover-label-target:hover .info-icon-btn,
      .info-icon-btn:hover, .info-icon-btn:focus {
        color: #0f766e;
        outline: none;
      }
      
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
      
      /* Static Multi-Zone Slider Tracks */
      .risk-slider-box { margin-bottom: 0.3rem; }
      .risk-slider-box .irs--shiny .irs-line {
        background: var(--track-gradient) !important;
        height: 11px !important;
        top: 24px !important;
        border-radius: 999px !important;
        border: 1px solid rgba(15, 23, 42, 0.28) !important;
        opacity: 1;
        cursor: pointer;
        transition: opacity 0.2s ease, filter 0.2s ease;
      }
      .risk-slider-box .irs--shiny .irs-bar { display: none !important; }
      .risk-slider-box.is-unk .irs--shiny .irs-line {
        opacity: 0.32;
        filter: grayscale(45%);
      }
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
      .status-normal { background-color: #fef9c3; color: #713f12; border: 1px solid #eab308; }
      .status-border { background-color: #ccfbf1; color: #115e59; border: 1px solid #14b8a6; }
      .status-high   { background-color: #f3e8ff; color: #440154; border: 1px solid #7e22ce; }
      .status-unk    { background-color: #e2e8f0; color: #334155; border: 1px solid #94a3b8; }
      
      /* Outcome Page 1: Side-by-Side Comparison Boxes + Icon Array */
      .ascvd-overview {
        --ascvd-at-risk: #440154ff;
        --ascvd-normal: #fde725ff;
        --ascvd-unknown: #22a884ff;
        display: grid;
        grid-template-columns: minmax(260px, 360px) minmax(320px, 1fr);
        gap: 1.8rem;
        align-items: start;
        justify-content: center;
        max-width: 1160px;
        margin: 0 auto;
      }
      @media (max-width: 768px) {
        .ascvd-overview { grid-template-columns: 1fr; }
      }
      .ascvd-icons { width: 100%; container-type: inline-size; }
      .ascvd-summary { width: 100%; }
      .compare-strip {
        display: grid;
        grid-template-columns: repeat(3, minmax(0, 1fr));
        gap: 0.6rem;
        margin-bottom: 0.65rem;
      }
      .compare-card {
        background: #f8fafc;
        border: 1px solid #e2e8f0;
        border-radius: 10px;
        padding: 0.55rem 0.75rem;
      }
      .compare-card.active-card {
        background: #faf5ff;
        border-color: #d8b4fe;
      }
      .compare-lbl {
        font-size: 0.7rem;
        font-weight: 700;
        text-transform: uppercase;
        letter-spacing: 0.02em;
        color: #64748b;
      }
      .compare-val {
        font-size: 1.75rem;
        font-weight: 800;
        line-height: 1.1;
        color: #1e293b;
      }
      .compare-val.purple { color: #440154; }
      .compare-val.good   { color: #047857; }
      .compare-val.bad    { color: #b91c1c; }
      
      .shapley-grid {
        display: grid;
        grid-template-columns: repeat(auto-fit, minmax(230px, 1fr));
        gap: 0.45rem;
        margin-top: 0.45rem;
      }
      .ascvd-component {
        border: 1px solid #e2e8f0; border-radius: 8px; background: #f8fafc;
        padding: 0.42rem 0.6rem;
      }
      .ascvd-component-heading { display: flex; justify-content: space-between; gap: 0.4rem; }
      .ascvd-component-heading span { white-space: nowrap; font-weight: 700; }
      .ascvd-component-icons { display: flex; flex-wrap: wrap; gap: 0.2rem; margin-top: 0.22rem; }
      .ascvd-legend {
        display: flex; flex-wrap: wrap; justify-content: center; gap: 0.9rem;
        list-style: none; margin: 0.55rem 0 0; padding: 0;
      }
      .ascvd-legend li { display: flex; align-items: center; gap: 0.35rem; }
      .icon-grid-100 {
        display: grid; grid-template-columns: repeat(10, minmax(0, 1fr));
        gap: 0.25rem; padding: 0.65rem;
        background: #f8fafc; border-radius: 10px; border: 1px solid #e2e8f0;
      }
      .person-cell {
        font-size: clamp(1rem, 8.5cqw, 1.45rem);
        line-height: 1.15; text-align: center;
      }
      .risk-mod     { color: var(--ascvd-at-risk); }
      .risk-unknown { color: var(--ascvd-unknown); }
      .risk-safe    { color: var(--ascvd-normal); }
      
      /* Page 2 Year Selector Box & Readout Strip */
      .year-selector-box {
        background: #f1f5f9;
        border: 1px solid #cbd5e1;
        border-radius: 10px;
        padding: 0.35rem 0.85rem 0.45rem;
        min-width: 245px;
      }
      .year-selector-lbl {
        font-size: 0.72rem;
        font-weight: 700;
        text-transform: uppercase;
        color: #0f172a;
        margin-bottom: -4px;
      }
      .ckd-year-ticks {
        position: relative; height: 1.2rem; margin: -0.5rem 8px 0;
        font-size: 0.68rem; white-space: nowrap;
      }
      .ckd-year-ticks span {
        position: absolute; top: 0; transform: translateX(-50%); text-align: center;
      }
      .ckd-year-ticks span::before {
        content: ''; display: block; width: 1px; height: 4px; margin: 0 auto;
        background: #94a3b8;
      }
      .ckd-year-ticks .major::before { height: 7px; background: #475569; }
      .yr-readout-strip {
        display: flex; flex-wrap: wrap; gap: 0.5rem; align-items: center;
        background: #f8fafc; border: 1px solid #e2e8f0; border-radius: 8px;
        padding: 0.35rem 0.75rem; margin-bottom: 0.4rem; font-size: 0.82rem;
      }
      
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
      .Lab-hdr label { font-size: 0.8rem; font-weight: 600; margin-bottom: 0; cursor: help; }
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
        span(class = "splash-pill", "Step 1 of 2 • Baseline Health Intake"),
        tags$h2(class = "fw-bold mb-2", "Welcome to the Cardiorenal Risk & Trajectory Explorer"),
        tags$p(
          class = "mb-0 opacity-90",
          style = "max-width: 920px; font-size: 1.0rem;",
          "Enter baseline health details below. ",
          tags$strong("Hover anywhere over a slider, label, or value badge"),
          " for a plain-language definition. Each slider bar permanently maps ",
          tags$strong("Normal / Safe (Yellow)"), ", ",
          tags$strong("Borderline (Teal)"), ", and ",
          tags$strong("High Risk (Purple)"),
          " ranges so you can see how each measurement is classified right away."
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
          "Your baseline stays saved so you can test 'What-If' lifestyle and medication changes side-by-side on every page."
        )
      )
    )
  ),
  
  # =========================================================================
  # PAGE 1: 10-YEAR HEART ATTACK & STROKE RISK (ASCVD)
  # =========================================================================
  nav_panel(
    title = "1. 10-Yr Heart & Stroke Risk",
    value = "tab_ascvd",
    div(
      class = "container-fluid py-2",
      card(
        full_screen = TRUE,
        class = "shadow-sm",
        card_header(
          class = "d-flex justify-content-between align-items-center flex-wrap gap-2",
          with_hover_tip(
            div(
              class = "hover-label-target",
              tags$strong("10-Year Heart Attack & Stroke Risk (ASCVD — AHA PREVENT™) "),
              tags$span(class = "info-icon-btn", shiny::icon("circle-info"))
            ),
            "ASCVD stands for Atherosclerotic Cardiovascular Disease: the 10-year probability of experiencing a heart attack or stroke based on the American Heart Association PREVENT equations.",
            placement = "bottom"
          ),
          span(class = "text-muted small", "1 person icon = 1 out of 100 similar people over 10 years")
        ),
        card_body(
          div(
            class = "ascvd-overview",
            div(
              class = "ascvd-icons",
              uiOutput("ascvd_grid_ui"),
              tags$ul(
                class = "ascvd-legend small",
                tags$li(span(class = "legend-dot risk-mod"), "At Risk (Known Labs)"),
                tags$li(span(class = "legend-dot risk-safe"), "Event-Free (Normal)"),
                tags$li(span(class = "legend-dot risk-unknown"), "Unknown Lab (Peer Median)")
              )
            ),
            div(
              class = "ascvd-summary",
              uiOutput("ascvd_compare_strip_ui"),
              with_hover_tip(
                div(
                  class = "small fw-semibold text-muted mb-1 hover-label-target",
                  "How Each Factor Contributes to Current Risk ",
                  tags$span(class = "info-icon-btn", shiny::icon("circle-info"))
                ),
                "Exact Shapley attribution: shows the starting risk for a healthy reference profile of the same age/sex, plus how many percentage points each lab adds or subtracts to reach the total score."
              ),
              uiOutput("ascvd_shapley_ui", class = "small")
            )
          )
        )
      ),
      build_control_deck("p1")
    )
  ),
  
  # =========================================================================
  # PAGE 2: 20-YEAR KIDNEY FUNCTION PROJECTION (CKD-PC)
  # =========================================================================
  nav_panel(
    title = "2. 20-Yr Kidney Projection",
    value = "tab_ckd",
    div(
      class = "container-fluid py-2",
      card(
        full_screen = TRUE,
        class = "shadow-sm",
        card_header(
          class = "d-flex flex-wrap justify-content-between align-items-center gap-2",
          with_hover_tip(
            div(
              class = "hover-label-target",
              tags$strong("20-Year Kidney Filtration (eGFR) Trajectory & Year Breakdown "),
              tags$span(class = "info-icon-btn", shiny::icon("circle-info"))
            ),
            "Projects kidney filtration (eGFR) over 20 years. Higher eGFR is healthier (≥90 is normal; below 15 is kidney failure). Colored wedges show extra yearly loss from elevated blood pressure, blood sugar, or urine protein.",
            placement = "bottom"
          ),
          div(
            class = "d-flex flex-wrap align-items-center column-gap-3 row-gap-2",
            with_hover_tip(
              div(
                class = "year-selector-box",
                div(class = "year-selector-lbl", "Select Projection Year (1–20):"),
                sliderInput("slice_yr", NULL, min = 1, max = 20, value = 10, step = 1,
                            pre = "Year ", ticks = FALSE, width = "100%"),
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
              "Slide (or click any year dot on Chart A) to choose which future year is broken down in Chart B.",
              placement = "bottom"
            ),
            uiOutput("ckd_slopes")
          )
        ),
        card_body(
          class = "py-2",
          uiOutput("ckd_year_readout_ui"),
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
  # PAGE 3: U.S. PEER BENCHMARKS (CDC NHANES)
  # =========================================================================
  nav_panel(
    title = "3. U.S. Peer Benchmarks",
    value = "tab_nhanes",
    div(
      class = "container-fluid py-2",
      card(
        full_screen = TRUE,
        class = "shadow-sm",
        card_header(
          class = "d-flex flex-wrap justify-content-between align-items-center gap-2",
          with_hover_tip(
            div(
              class = "hover-label-target",
              tags$strong("How This Profile Compares with Matched U.S. Peers (CDC NHANES 2017–2023) "),
              tags$span(class = "info-icon-btn", shiny::icon("circle-info"))
            ),
            "Each curve shows the distribution of real U.S. adults matched by age decade, sex, and diabetes status. Background colors show Normal (Yellow), Borderline (Teal), and High Risk (Purple) clinical zones.",
            placement = "bottom"
          ),
          uiOutput("nhanes_stratum_badge")
        ),
        card_body(
          class = "py-2",
          girafeOutput("nhanes_auc_plot", height = "380px")
        )
      ),
      build_control_deck("p3")
    )
  )
)

# -------------------------------------------------------------------------
# 6. SERVER: INDEPENDENT PANEL PROFILES + DEBOUNCED ZERO-FLASH RENDERING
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
          if (!identical(profile[[my_var]], new_val)) {
            profile[[my_var]] <- new_val
          }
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
    
    cached_densities <- reactive({
      sub_df <- matched_cohort_microdata()
      map_dfr(seq_len(nrow(biomarker_meta)), function(i) {
        build_auc_density(sub_df, biomarker_meta[i, ])
      })
    }) %>% bindCache(age_decade(), profile$sex, profile$dm)
    
    resolved_fast <- reactive({
      ref <- matched_nhanes()
      get_q <- function(var, col) {
        val <- ref %>% filter(biomarker == var) %>% pull(!!sym(col))
        if (length(val) == 0 || is.na(val[1])) 0 else val[1]
      }
      egfr_val <- active_egfr()
      
      list(
        age       = profile$age,
        sex       = profile$sex,
        dm        = profile$dm,
        smoker    = profile$smoker,
        statin    = profile$statin,
        acei      = profile$acei,
        sglt2     = profile$sglt2,
        glp1      = profile$glp1,
        unk_sbp   = profile$unk_sbp,
        unk_nhdl  = profile$unk_nhdl,
        unk_a1c   = profile$unk_a1c,
        unk_egfr  = profile$unk_egfr,
        unk_uacr  = profile$unk_uacr,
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
    
    resolved_plot <- resolved_fast %>% debounce(180)
    
    list(
      age_decade               = age_decade,
      matched_nhanes           = matched_nhanes,
      matched_cohort_microdata = matched_cohort_microdata,
      cached_densities         = cached_densities,
      resolved_fast            = resolved_fast,
      resolved_plot            = resolved_plot
    )
  }
  
  profile_data <- lapply(profiles, make_profile_reactives)
  
  for (pg in pages) {
    local({
      my_pg   <- pg
      profile <- profiles[[my_pg]]
      data    <- profile_data[[my_pg]]
      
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
        inp <- data$resolved_fast()
        st  <- classify_biomarker_status("bmi", inp$bmi, FALSE)
        lbl <- if (profile$bmi_mode == "hw") sprintf("%.1f • %s", inp$bmi, st$text) else st$text
        span(class = paste("status-pill", st$cls), lbl)
      })
      
      output[[paste0(my_pg, "_status_sbp")]] <- renderUI({
        inp <- data$resolved_fast()
        st  <- classify_biomarker_status("sbp", inp$sbp_med, profile$unk_sbp)
        span(class = paste("status-pill", st$cls), st$text)
      })
      
      output[[paste0(my_pg, "_status_nhdl")]] <- renderUI({
        inp <- data$resolved_fast()
        st  <- classify_biomarker_status("non_hdl", inp$nhdl_med, profile$unk_nhdl)
        span(class = paste("status-pill", st$cls), st$text)
      })
      
      output[[paste0(my_pg, "_status_a1c")]] <- renderUI({
        inp <- data$resolved_fast()
        st  <- classify_biomarker_status("hba1c", inp$a1c_med, profile$unk_a1c)
        span(class = paste("status-pill", st$cls), st$text)
      })
      
      output[[paste0(my_pg, "_status_egfr")]] <- renderUI({
        inp <- data$resolved_fast()
        st  <- classify_biomarker_status("egfr", inp$egfr_med, profile$unk_egfr)
        lbl <- if (profile$renal_mode == "scr" && !profile$unk_egfr) {
          sprintf("eGFR %.0f • %s", inp$egfr_med, st$text)
        } else {
          st$text
        }
        span(class = paste("status-pill", st$cls), lbl)
      })
      
      output[[paste0(my_pg, "_status_uacr")]] <- renderUI({
        inp <- data$resolved_fast()
        st  <- classify_biomarker_status("uacr", inp$uacr_med, profile$unk_uacr)
        span(class = paste("status-pill", st$cls), st$text)
      })
    })
  }
  
  comparison_baseline <- reactiveVal(NULL)
  
  snapshot_profile <- function(pg) {
    profile <- profiles[[pg]]
    inp     <- profile_data[[pg]]$resolved_fast()
    raw_controls <- setNames(lapply(names(control_specs), function(v) profile[[v]]), names(control_specs))
    list(
      raw     = raw_controls,
      age     = profile$age,
      sex     = profile$sex,
      dm      = profile$dm,
      smoker  = profile$smoker,
      bmi     = inp$bmi,
      sbp     = inp$sbp_med,
      non_hdl = inp$nhdl_med,
      hba1c   = inp$a1c_med,
      egfr    = inp$egfr_med,
      uacr    = inp$uacr_med,
      statin  = profile$statin,
      acei    = profile$acei,
      sglt2   = profile$sglt2,
      glp1    = profile$glp1
    )
  }
  
  apply_raw_to_page <- function(pg, raw_list) {
    panel_profile <- profiles[[pg]]
    for (var_name in names(control_specs)) {
      val <- raw_list[[var_name]]
      panel_profile[[var_name]] <- val
      update_single_control(session, paste0(pg, "_", var_name), control_specs[[var_name]], val)
    }
  }
  
  observeEvent(input$launch_explorer, {
    intake_profile <- profiles$p0
    for (var_name in names(control_specs)) {
      val <- input[[paste0("p0_", var_name)]]
      if (is.null(val) || (length(val) == 1 && is.na(val))) {
        val <- intake_profile[[var_name]]
      }
      intake_profile[[var_name]] <- val
    }
    
    snap <- snapshot_profile("p0")
    for (pg in c("p1", "p2", "p3")) {
      apply_raw_to_page(pg, snap$raw)
    }
    
    comparison_baseline(snap)
    profile_initialized(TRUE)
    showNotification("Intake baseline locked! Hover any slider for definitions or drag to test 'What-If' scenarios.",
                     type = "message", duration = 3)
    
    nav_show("main_nav", "tab_ascvd")
    nav_show("main_nav", "tab_ckd")
    nav_show("main_nav", "tab_nhanes")
    nav_select("main_nav", "tab_ascvd")
  })
  
  lock_current_profile <- function(pg) {
    req(profile_initialized())
    comparison_baseline(snapshot_profile(pg))
    showNotification("Saved current settings as the new Comparison Baseline.",
                     type = "message", duration = 2.5)
  }
  
  reset_page_to_baseline <- function(pg) {
    req(profile_initialized(), comparison_baseline())
    apply_raw_to_page(pg, comparison_baseline()$raw)
    showNotification("Reset this page's controls to the locked Comparison Baseline.",
                     type = "message", duration = 2)
  }
  
  observeEvent(input$p1_lock_baseline,  lock_current_profile("p1"))
  observeEvent(input$p2_lock_baseline,  lock_current_profile("p2"))
  observeEvent(input$p3_lock_baseline,  lock_current_profile("p3"))
  
  observeEvent(input$p1_reset_baseline, reset_page_to_baseline("p1"))
  observeEvent(input$p2_reset_baseline, reset_page_to_baseline("p2"))
  observeEvent(input$p3_reset_baseline, reset_page_to_baseline("p3"))
  
  observeEvent(input$ckd_year_click, {
    updateSliderInput(session, "slice_yr", value = input$ckd_year_click)
  })
  
  # -----------------------------------------------------------------------
  # PAGE 1 OUTPUTS: ASCVD ICON ARRAY, SIDE-BY-SIDE COMPARISON & SHAPLEY
  # -----------------------------------------------------------------------
  ascvd_breakdown <- reactive({
    req(profile_initialized(), comparison_baseline())
    inp  <- profile_data$p1$resolved_plot()
    base <- comparison_baseline()
    
    reference <- c(bmi = 23, sbp = 110, non_hdl = 95, hba1c = 5.1, egfr = 95, uacr = 5)
    current   <- c(bmi = inp$bmi, sbp = inp$sbp_med, non_hdl = inp$nhdl_med,
                   hba1c = inp$a1c_med, egfr = inp$egfr_med, uacr = inp$uacr_med)
    labels    <- c("BMI", "Systolic blood pressure", "Non-HDL cholesterol", "HbA1c",
                   "Kidney filtration (eGFR)", "Urine protein (uACR)")
    defs_vec  <- c(clinical_defs$bmi, clinical_defs$sbp, clinical_defs$non_hdl,
                   clinical_defs$hba1c, clinical_defs$egfr, clinical_defs$uacr)
    
    unknown <- c(FALSE, inp$unk_sbp, inp$unk_nhdl, inp$unk_a1c, inp$unk_egfr, inp$unk_uacr)
    
    n <- length(current)
    bits <- bitwShiftL(1L, seq_len(n) - 1L)
    masks <- 0L:(2^n - 1L)
    included <- outer(masks, bits, function(mask, bit) bitwAnd(mask, bit) != 0L)
    subset_sizes <- rowSums(included)
    
    predict_percent <- function(values) {
      100 * calc_ascvd_10yr(
        inp$age, inp$sex, values[["bmi"]], values[["sbp"]], values[["non_hdl"]],
        values[["hba1c"]], values[["egfr"]], values[["uacr"]], inp$dm,
        inp$smoker, inp$statin, inp$acei, inp$sglt2, inp$glp1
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
        label   = c("Starting risk (healthy reference profile)", labels[!unknown]),
        tip_txt = c(clinical_defs$ref_row, defs_vec[!unknown]),
        points  = head(points, -1),
        icons   = head(icons, -1)
      )
    )
  })
  
  output$ascvd_compare_strip_ui <- renderUI({
    req(profile_initialized())
    b <- ascvd_breakdown()
    diff_val <- round(b$score - b$baseline_score, 1)
    diff_cls <- if (diff_val < 0) "good" else if (diff_val > 0) "bad" else ""
    diff_txt <- if (diff_val < 0) {
      sprintf("%.1f pts", diff_val)
    } else if (diff_val > 0) {
      sprintf("+%.1f pts", diff_val)
    } else {
      "0.0 pts (No change)"
    }
    
    div(
      class = "compare-strip",
      with_hover_tip(
        div(
          class = "compare-card hover-label-target",
          div(class = "compare-lbl", "Intake / Locked Baseline"),
          div(class = "compare-val", sprintf("%.1f%%", b$baseline_score)),
          div(class = "small text-muted", sprintf("~%d in 100 people", round(b$baseline_score)))
        ),
        "Your saved baseline 10-year heart attack or stroke risk before testing 'What-If' slider changes."
      ),
      with_hover_tip(
        div(
          class = "compare-card active-card hover-label-target",
          div(class = "compare-lbl", "Current Setting"),
          div(class = "compare-val purple", sprintf("%.1f%%", b$score)),
          div(class = "small text-muted", sprintf("~%d in 100 people", b$at_risk))
        ),
        "Updated 10-year heart attack or stroke risk reflecting the current slider and medication settings below."
      ),
      with_hover_tip(
        div(
          class = "compare-card hover-label-target",
          div(class = "compare-lbl", "Difference (Percentage Pts)"),
          div(class = paste("compare-val", diff_cls), diff_txt),
          div(class = "small text-muted",
              if (diff_val < 0) "Lower 10-yr risk" else if (diff_val > 0) "Higher 10-yr risk" else "Matches baseline")
        ),
        "Absolute change in percentage points between your Current Setting and your Locked Baseline."
      )
    )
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
        icons  <- rows$icons[i]
        points <- rows$points[i]
        with_hover_tip(
          div(
            class = "ascvd-component hover-label-target",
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
          ),
          rows$tip_txt[i]
        )
      })
    )
  })
  
  # -----------------------------------------------------------------------
  # PAGE 2 OUTPUTS: 20-YR KIDNEY TRAJECTORY & CLEARER CROSS-SECTION BAR
  # -----------------------------------------------------------------------
  ckd_setting_slopes <- reactive({
    req(profile_initialized(), comparison_baseline())
    inp  <- profile_data$p2$resolved_plot()
    base <- comparison_baseline()
    slp_curr <- calc_egfr_slopes(inp$sbp_med, inp$a1c_med, inp$uacr_med,
                                 inp$acei, inp$sglt2, inp$glp1)
    slp_base <- calc_egfr_slopes(base$sbp, base$hba1c, base$uacr,
                                 base$acei, base$sglt2, base$glp1)
    list(current = slp_curr, baseline = slp_base, inp = inp, base = base)
  })
  
  output$ckd_slopes <- renderUI({
    req(profile_initialized())
    slopes <- ckd_setting_slopes()
    with_hover_tip(
      div(
        class = "d-flex flex-column align-items-start gap-1 hover-label-target",
        div(class = "small fw-bold text-muted",
            "Yearly Decline Rate ",
            tags$span(class = "info-icon-btn", shiny::icon("circle-info"))),
        div(
          class = "d-flex flex-wrap align-items-center gap-1",
          span(class = "badge rounded-pill text-white", style = "background-color: #047857;",
               sprintf("Healthy: -%.2f/yr", slopes$current$base)),
          span(class = "badge rounded-pill text-white bg-secondary",
               sprintf("Baseline: -%.2f/yr", slopes$baseline$total_loss)),
          span(class = "badge rounded-pill text-white bg-dark",
               sprintf("Current: -%.2f/yr", slopes$current$total_loss))
        )
      ),
      "More negative numbers mean faster yearly loss of kidney filtration (mL/min per year).",
      placement = "bottom"
    )
  })
  
  output$ckd_year_readout_ui <- renderUI({
    req(profile_initialized())
    s  <- ckd_setting_slopes()
    yr <- input$slice_yr
    
    val_healthy <- max(5, s$inp$egfr_med - s$current$base * yr)
    val_base    <- max(5, s$base$egfr    - s$baseline$total_loss * yr)
    val_curr    <- max(5, s$inp$egfr_med - s$current$total_loss * yr)
    diff_curr   <- round(val_curr - val_base, 1)
    
    div(
      class = "yr-readout-strip justify-content-between",
      div(
        tags$strong(sprintf("Exact Projected eGFR at Year %d:", yr)),
        span(class = "ms-3 fw-semibold", style = "color:#047857;",
             sprintf("Healthy Conditions: %.1f", val_healthy)),
        span(class = "ms-3 fw-semibold text-secondary",
             sprintf("Comparison Baseline: %.1f", val_base)),
        span(class = "ms-3 fw-bold text-dark",
             sprintf("Current Setting: %.1f mL/min", val_curr))
      ),
      div(
        class = "fw-bold",
        style = if (diff_curr > 0) "color:#047857;" else if (diff_curr < 0) "color:#b91c1c;" else "color:#64748b;",
        if (diff_curr > 0) sprintf("Current vs. Baseline: +%.1f mL/min saved", diff_curr)
        else if (diff_curr < 0) sprintf("Current vs. Baseline: %.1f mL/min", diff_curr)
        else "Current matches Baseline"
      )
    )
  })
  
  output$ckd_ribbon_plot <- renderGirafe({
    req(profile_initialized(), comparison_baseline())
    s        <- ckd_setting_slopes()
    inp      <- s$inp
    base     <- s$base
    slp_curr <- s$current
    slp_base <- s$baseline
    yr_slice <- input$slice_yr
    
    slp_low  <- calc_egfr_slopes(inp$sbp_low, inp$a1c_low, inp$uacr_low,
                                 inp$acei, inp$sglt2, inp$glp1)
    slp_high <- calc_egfr_slopes(inp$sbp_high, inp$a1c_high, inp$uacr_high,
                                 inp$acei, inp$sglt2, inp$glp1)
    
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
                            Wedge = "Lost to High BP",
                            tip = sprintf("Extra BP Loss: -%0.2f mL/min/yr", slp_curr$bp)),
      df_time %>% transmute(year, ymax = wedge_bp_bot, ymin = wedge_a1c_bot,
                            Wedge = "Lost to High HbA1c",
                            tip = sprintf("Extra HbA1c Loss: -%0.2f mL/min/yr", slp_curr$a1c)),
      df_time %>% transmute(year, ymax = wedge_a1c_bot, ymin = target_line,
                            Wedge = "Lost to Urine Protein (uACR)",
                            tip = sprintf("Extra uACR Loss: -%0.2f mL/min/yr", slp_curr$uacr))
    )
    
    pts_df  <- df_time %>% filter(year >= 1)
    any_unk <- inp$unk_sbp || inp$unk_a1c || inp$unk_egfr || inp$unk_uacr
    
    p <- ggplot() +
      geom_ribbon_interactive(
        data = wedges_df,
        aes(x = year, ymin = ymin, ymax = ymax, fill = Wedge, tooltip = tip),
        alpha = 0.52
      )
    
    if (any_unk) {
      p <- p + geom_ribbon_interactive(
        data = df_time,
        aes(x = year, ymin = unc_lower, ymax = unc_upper),
        fill = "#f59e0b", alpha = 0.25,
        tooltip = "Uncertainty Range from Unknown Labs (10th–90th NHANES Peer Percentiles)"
      )
    }
    
    p <- p +
      geom_hline(yintercept = 15, color = "#b91c1c", linewidth = 0.8) +
      annotate("text", x = Inf, y = 15, label = "Kidney Failure (<15)",
               hjust = -0.05, vjust = 0.5, color = "#b91c1c", size = 3) +
      geom_vline(xintercept = yr_slice, linetype = "longdash",
                 color = "#1e293b", linewidth = 1.0) +
      annotate("label", x = yr_slice, y = 114, label = sprintf("Year %d", yr_slice),
               size = 3.1, fontface = "bold", fill = "#f1f5f9", color = "#0f172a") +
      geom_line(
        data = df_time, aes(x = year, y = healthy_line, linetype = "Healthy Conditions"),
        color = "#10b981", linewidth = 1.05
      ) +
      geom_line(
        data = df_time, aes(x = year, y = status_quo_line, linetype = "Comparison Baseline"),
        color = "#64748b", linewidth = 1.6
      ) +
      geom_line(
        data = df_time, aes(x = year, y = target_line, linetype = "Current Setting"),
        color = "#0f172a", linewidth = 1.3
      ) +
      geom_point_interactive(
        data = pts_df,
        aes(x = year, y = healthy_line, data_id = paste0("year:", year),
            tooltip = sprintf("Year %d • Healthy Conditions: %.1f mL/min (Click to select Year %d)", year, healthy_line, year)),
        size = 2.0, color = "#10b981"
      ) +
      geom_point_interactive(
        data = pts_df,
        aes(x = year, y = status_quo_line, data_id = paste0("year:", year),
            tooltip = sprintf("Year %d • Comparison Baseline: %.1f mL/min (Click to select Year %d)", year, status_quo_line, year)),
        size = 2.1, color = "#64748b"
      ) +
      geom_point_interactive(
        data = pts_df,
        aes(x = year, y = target_line, data_id = paste0("year:", year),
            tooltip = sprintf("Year %d • Current Setting: %.1f mL/min (Click to select Year %d)", year, target_line, year)),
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
        "Lost to High BP"              = "#fb7185",
        "Lost to High HbA1c"           = "#c084fc",
        "Lost to Urine Protein (uACR)" = "#fbbf24"
      ), guide = guide_legend(order = 2, nrow = 1)) +
      scale_y_continuous(limits = c(0, 120), breaks = seq(0, 120, 20)) +
      coord_cartesian(clip = "off") +
      labs(
        title = "A. 20-Year Kidney Filtration Trajectory",
        subtitle = "Hover any line for exact eGFR, or click a dot / use slider above to change the Year",
        x = "Years from Start (0 to 20)",
        y = "Kidney Filtration — eGFR (mL/min)",
        fill = NULL
      ) +
      theme_minimal(base_size = 11) +
      theme(
        plot.title       = element_text(face = "bold", size = 11.5),
        plot.subtitle    = element_text(size = 9, color = "#64748b"),
        legend.position  = "bottom",
        legend.box       = "vertical",
        plot.margin      = margin(5.5, 102, 5.5, 5.5),
        legend.text      = element_text(size = 8.5),
        panel.grid.minor = element_blank()
      )
    
    girafe(
      ggobj = p, width_svg = 7.2, height_svg = 4.0,
      options = list(opts_hover(css = "opacity:0.95;stroke:#0f172a;stroke-width:1.2px;"))
    )
  })
  
  output$ckd_cross_section_bar <- renderGirafe({
    req(profile_initialized(), comparison_baseline())
    s        <- ckd_setting_slopes()
    inp      <- s$inp
    base     <- s$base
    slp_curr <- s$current
    slp_base <- s$baseline
    yr_slice <- input$slice_yr
    e0       <- inp$egfr_med
    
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
        start_e  = e_start,
        Component = factor(
          c("Lost to High BP", "Lost to High HbA1c", "Lost to Urine Protein (uACR)",
            "Lost to Normal Aging", "Remaining Kidney Function"),
          levels = c("Lost to High BP", "Lost to High HbA1c", "Lost to Urine Protein (uACR)",
                     "Lost to Normal Aging", "Remaining Kidney Function")
        ),
        is_rem = c(FALSE, FALSE, FALSE, FALSE, TRUE),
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
      decompose_at_year(base$egfr, slp_base, "Comparison\nBaseline"),
      decompose_at_year(e0,        slp_curr, "Current\nSetting")
    ) %>%
      mutate(
        Scenario = factor(Scenario, levels = c("Comparison\nBaseline", "Current\nSetting")),
        alpha_v  = ifelse(is_rem, 1.0, 0.45),
        tip = sprintf("%s — %s at Year %d: %.1f mL/min (Started at %.1f mL/min)",
                      gsub("\n", " ", Scenario), Component, yr_slice, ml_min, start_e)
      )
    
    rem_sq   <- bar_df %>% filter(Scenario == "Comparison\nBaseline", Component == "Remaining Kidney Function") %>% pull(ml_min)
    rem_tgt  <- bar_df %>% filter(Scenario == "Current\nSetting",     Component == "Remaining Kidney Function") %>% pull(ml_min)
    net_gain <- round(rem_tgt - rem_sq, 1)
    gain_sub <- if (net_gain > 0) {
      sprintf("Solid teal = Remaining function (+%.1f mL/min saved vs. Baseline); faded blocks = amount lost", net_gain)
    } else if (net_gain < 0) {
      sprintf("Solid teal = Remaining function (%.1f mL/min vs. Baseline); faded blocks = amount lost", net_gain)
    } else {
      "Solid teal = Remaining function at Year X; faded upper blocks = amount lost since Year 0"
    }
    
    preserved_labels <- bar_df %>%
      filter(Component == "Remaining Kidney Function")
    
    p_bar <- ggplot(bar_df, aes(x = Scenario, y = ml_min, fill = Component, alpha = alpha_v)) +
      geom_col_interactive(aes(tooltip = tip, data_id = Component), width = 0.56, color = "#ffffff", linewidth = 0.4) +
      geom_hline(yintercept = base$egfr, linetype = "dotted", color = "#334155", linewidth = 0.75) +
      annotate("text", x = 1.5, y = min(118, base$egfr + 4),
               label = sprintf("Starting Baseline Function (%.0f mL/min)", base$egfr),
               size = 3.0, fontface = "bold", color = "#334155") +
      geom_text(
        data = preserved_labels,
        aes(x = Scenario, y = pmax(7, ml_min / 2), label = sprintf("%.1f\nmL/min", ml_min)),
        inherit.aes = FALSE, color = "#ffffff", fontface = "bold", size = 3.3, lineheight = 0.95
      ) +
      scale_alpha_identity() +
      scale_fill_manual(
        values = c(
          "Lost to High BP"              = "#fb7185",
          "Lost to High HbA1c"           = "#c084fc",
          "Lost to Urine Protein (uACR)" = "#fbbf24",
          "Lost to Normal Aging"         = "#cbd5e1",
          "Remaining Kidney Function"    = "#0f766e"
        ),
        guide = guide_legend(ncol = 2)
      ) +
      scale_y_continuous(limits = c(0, 120), breaks = seq(0, 120, 20)) +
      labs(
        title    = sprintf("B. Year %d Remaining vs. Lost Function", yr_slice),
        subtitle = gain_sub,
        x        = NULL,
        y        = "Kidney Filtration (mL/min)",
        fill     = NULL
      ) +
      theme_minimal(base_size = 11) +
      theme(
        plot.title         = element_text(face = "bold", size = 11.5),
        plot.subtitle      = element_text(size = 8.4, color = "#0f766e", face = "bold"),
        legend.position    = "bottom",
        legend.text        = element_text(size = 8),
        panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank()
      )
    
    girafe(
      ggobj = p_bar, width_svg = 5.0, height_svg = 4.0,
      options = list(opts_hover(css = "opacity:0.95;stroke:#0f172a;stroke-width:1.2px;"))
    )
  })
  
  # -----------------------------------------------------------------------
  # PAGE 3 OUTPUTS: NHANES DISTRIBUTIONS WITH PEER PERCENTILES & GHOST CURVE
  # -----------------------------------------------------------------------
  output$nhanes_stratum_badge <- renderUI({
    req(profile_initialized())
    inp     <- profile_data$p3$resolved_plot()
    ref     <- profile_data$p3$matched_nhanes()
    n_peers <- if (nrow(ref) > 0 && any(!is.na(ref$n_unweighted))) max(ref$n_unweighted, na.rm = TRUE) else 0L
    with_hover_tip(
      span(
        class = "badge bg-secondary hover-label-target",
        sprintf("Current Peer Group: %s | Age %s | %s (n = %d U.S. adults)",
                inp$sex, profile_data$p3$age_decade(), inp$dm, n_peers)
      ),
      "Peers are real U.S. adults from CDC NHANES (2017–2023) matched to your selected Sex, Age Decade, and Blood Sugar Status.",
      placement = "bottom"
    )
  })
  
  output$nhanes_auc_plot <- renderGirafe({
    req(profile_initialized(), comparison_baseline())
    inp      <- profile_data$p3$resolved_plot()
    dens_all <- profile_data$p3$cached_densities()
    sub_df   <- profile_data$p3$matched_cohort_microdata()
    ref      <- profile_data$p3$matched_nhanes()
    base     <- comparison_baseline()
    
    base_decade <- as.character(cut(base$age, breaks = c(29, 39, 49, 59, 69, 79),
                                    labels = c("30-39", "40-49", "50-59", "60-69", "70-79")))
    curr_decade <- profile_data$p3$age_decade()
    stratum_changed <- !identical(base_decade, curr_decade) ||
                       !identical(base$sex, inp$sex) ||
                       !identical(base$dm, inp$dm)
    
    base_dens <- if (stratum_changed) {
      base_sub <- nhanes_cohort %>%
        filter(age_grp == base_decade, sex == base$sex, dm_status == base$dm)
      map_dfr(seq_len(nrow(biomarker_meta)), function(i) {
        build_auc_density(base_sub, biomarker_meta[i, ])
      })
    } else {
      tibble()
    }
    
    fmt_ord <- function(n) {
      case_when(
        is.na(n)            ~ "N/A",
        n %% 100 %in% 11:13 ~ paste0(n, "th"),
        n %% 10 == 1        ~ paste0(n, "st"),
        n %% 10 == 2        ~ paste0(n, "nd"),
        n %% 10 == 3        ~ paste0(n, "rd"),
        TRUE                ~ paste0(n, "th")
      )
    }
    
    raw_vals  <- c(inp$bmi, inp$sbp_med, inp$nhdl_med, inp$a1c_med, inp$egfr_med, inp$uacr_med)
    pct_ranks <- map2_int(biomarker_meta$biomarker, raw_vals, ~ calc_peer_percentile(sub_df, .x, .y))
    
    user_markers <- biomarker_meta %>%
      mutate(
        val         = raw_vals,
        pct_rank    = pct_ranks,
        ord_txt     = fmt_ord(pct_ranks),
        val_clamped = pmin(xmax, pmax(xmin, val)),
        is_unk      = c(FALSE, inp$unk_sbp, inp$unk_nhdl, inp$unk_a1c, inp$unk_egfr, inp$unk_uacr)
      ) %>%
      left_join(ref, by = "biomarker") %>%
      mutate(
        pin_lbl = sprintf("%.1f (%s pct)", val, ord_txt),
        tip = sprintf(
          "%s\nProfile Value: %.1f %s\nPeer Ranking: %s percentile (%s peer median of %.1f)\nPeer Middle 50%% (IQR): %.1f–%.1f | 10th–90th: %.1f–%.1f",
          as.character(label), val, ifelse(is_unk, "[Imputed Peer Median]", ""),
          ord_txt, ifelse(!is.na(p50) & val >= p50, "at/above", "below"), p50, p25, p75, p10, p90
        )
      )
    
    p <- ggplot() +
      geom_ribbon_interactive(
        data = dens_all,
        aes(x = x, ymin = 0, ymax = y, fill = zone, group = interaction(label, zone),
            tooltip = paste0(label, " — ", zone, " Zone")),
        alpha = 0.68
      ) +
      geom_line(data = dens_all, aes(x = x, y = y, group = label),
                color = "#1e293b", linewidth = 0.55)
    
    if (nrow(base_dens) > 0) {
      p <- p + geom_line(
        data = base_dens,
        aes(x = x, y = y, group = label),
        color = "#475569", linetype = "longdash", linewidth = 0.75
      )
    }
    
    sub_note <- if (stratum_changed) {
      sprintf("Solid line + pin = Profile Value & Peer Percentile | Dotted vertical line = Current Peer Median | Dashed curve = Baseline Peer Curve (%s, %s, %s)",
              base$sex, base_decade, base$dm)
    } else {
      "Solid vertical line + top label = Profile Value & Peer Percentile | Dotted vertical line = U.S. Peer Median (50th percentile)"
    }
    
    p <- p +
      geom_vline(data = user_markers, aes(xintercept = p50),
                 color = "#334155", linetype = "dotted", linewidth = 0.85) +
      geom_vline_interactive(
        data = user_markers,
        aes(xintercept = val_clamped, tooltip = tip),
        color = "#0f172a", linewidth = 1.25
      ) +
      geom_point_interactive(
        data = user_markers,
        aes(x = val_clamped, y = 1.02, shape = is_unk, tooltip = tip),
        size = 3.5, color = "#0f172a", fill = "#ffffff", stroke = 1.2
      ) +
      geom_label_interactive(
        data = user_markers,
        aes(x = val_clamped, y = 1.16, label = pin_lbl, tooltip = tip),
        hjust = "inward", size = 2.75, fontface = "bold",
        fill = "#ffffff", color = "#0f172a",
        label.padding = unit(0.14, "lines"), alpha = 0.92
      ) +
      facet_wrap(~ label, scales = "free_x", ncol = 3) +
      scale_fill_manual(
        name = "Clinical Risk Zone:",
        values = c(
          "Normal"                = "#fde725ff",
          "Borderline / Elevated" = "#22a884ff",
          "High Risk"             = "#440154ff"
        )
      ) +
      scale_shape_manual(
        name = "Profile Marker:",
        values = c("FALSE" = 19, "TRUE" = 21),
        labels = c("FALSE" = "Entered Value (Solid Line)", "TRUE" = "Unknown Lab (Peer Median)")
      ) +
      scale_y_continuous(limits = c(0, 1.28), breaks = NULL) +
      labs(
        subtitle = sub_note,
        x = NULL,
        y = "Share of Matched U.S. Peers"
      ) +
      theme_minimal(base_size = 11.5) +
      theme(
        plot.subtitle      = element_text(size = 9.2, color = "#334155", face = "bold"),
        legend.position    = "top",
        legend.margin      = margin(0, 0, 2, 0),
        strip.text         = element_text(face = "bold", size = 11),
        panel.grid.minor   = element_blank(),
        panel.grid.major.y = element_blank()
      )
    
    girafe(ggobj = p, width_svg = 12.0, height_svg = 3.95,
           options = list(opts_hover(css = "opacity:0.92;stroke:#0f172a;stroke-width:1.4px;")))
  })
}

shinyApp(ui, server)
