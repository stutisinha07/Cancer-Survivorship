# ─────────────────────────────────────────────────────────────────────────────
# Table 1 with MI done on FULL cohort (no pre-filtering)
#  - Impute covariates on everyone
#  - Derive treatment (mcs) AFTER MI from observed UICCx only
#  - Show three columns: Metastatic / Non-metastatic / Unknown (uiccx missing)
#  - Use 4-bin timediagj so imputed values are visible
# Requires:
#   data_studypop with at least: uiccx, alterfb, schu, timediagj, geschlecht, tumor
#   plus your derived: age5, schu_cat, tumorsex (or we’ll make them)
# ─────────────────────────────────────────────────────────────────────────────

#Load dataset
getwd()
setwd("/Users/stutisinha/Desktop/MSc Epidemiology/Student Job/DKFZ/Metastatic Cancer Survivorship")
data <- read_sas("caesar_auswertedatensatz_200228.sas7bdat")


############################################
# Libraries
############################################
library(haven)
library(dplyr)
library(tidyr)
library(gt)
library(gtsummary)
library(mice)
library(MatchThem)
library(purrr)
library(stringr)
library(tidyselect)

############################################
# Load dataset
############################################
dat <- read_sas("caesar_auswertedatensatz_200228.sas7bdat")

############################################
# SAS-parity cohort: response == 1 & fbvers not in ('E','V')
############################################
studypop <- dat %>%
  filter(response == 1, !(fbvers %in% c("E","V")))

############################################
# mcs (SAS parity): numeric-only uiccx
#   if 1<=uiccx<4 -> 0; if uiccx==4 -> 1; else NA
############################################
uicc_num <- suppressWarnings(as.numeric(studypop$uiccx))
studypop <- studypop %>%
  mutate(
    mcs = case_when(
      !is.na(uicc_num) & uicc_num >= 1 & uicc_num < 4 ~ 0L,
      !is.na(uicc_num) & uicc_num == 4                ~ 1L,
      TRUE                                            ~ NA_integer_
    )
  )

############################################
# tumorsex (SAS parity)
############################################
studypop <- studypop %>%
  mutate(
    tumorsex = case_when(
      tumor == "B" & geschlecht == "W" ~ 1L,
      tumor == "D" & geschlecht == "W" ~ 2L,
      tumor == "D" & geschlecht == "M" ~ 3L,
      tumor == "P" & geschlecht == "M" ~ 4L,
      TRUE                             ~ NA_integer_
    )
  )

############################################
# SAS-style label helpers
############################################
fmt_educat <- function(x){
  x <- suppressWarnings(as.numeric(x))
  dplyr::case_when(
    x %in% c(1,2) ~ "1-2) kein Abschluss bzw. HA (<=9)",
    x == 3        ~ "3) MR (10)",
    x %in% 4:7    ~ "4-7) FHSR/ABI/FH/Uni (12+)",
    TRUE          ~ NA_character_
  )
}
fmt_alterfb <- function(x){
  x <- suppressWarnings(as.numeric(x))
  cut(x, breaks = c(-Inf,49,59,69,79,89,Inf), right = TRUE,
      labels = c("bis 49","50-59","60-69","70-79","80-89","90+"))
}
fmt_timediag2cat <- function(x){
  x <- suppressWarnings(as.numeric(x))
  dplyr::case_when(
    !is.na(x) & x <= 9  ~ "5-9 Jahre",
    !is.na(x) & x >=10  ~ "10 und mehr Jahre",
    TRUE ~ NA_character_
  )
}
fmt_tumorsex <- function(x){
  dplyr::recode(
    x,
    `1` = "Brustkrebs",
    `2` = "Darmkrebs, Frauen",
    `3` = "Darmkrebs, Männer",
    `4` = "Prostatakrebs",
    .default = NA_character_
  )
}

############################################
# Fixed display levels (stable row order)
############################################
LVL_age   <- c("bis 49","50-59","60-69","70-79","80-89","90+")
LVL_schu  <- c("1-2) kein Abschluss bzw. HA (<=9)","3) MR (10)","4-7) FHSR/ABI/FH/Uni (12+)")
LVL_tdiag <- c("5-9 Jahre","10 und mehr Jahre")
LVL_tsex  <- c("Brustkrebs","Darmkrebs, Frauen","Darmkrebs, Männer","Prostatakrebs")
LVL_mcs   <- c("Metastatic","Non-metastatic")

############################################
# Display mapper (robust to already-labeled factors)
############################################
to_display <- function(df){
  # normalize education to 3-category labels
  schu_lbl <- if (is.factor(df$schu) || is.character(df$schu)) {
    as.character(df$schu)
  } else {
    fmt_educat(df$schu)
  }
  # normalize tumorsex to 4-category labels
  tum_lbl <- if (is.factor(df$tumorsex) || is.character(df$tumorsex)) {
    as.character(df$tumorsex)
  } else {
    fmt_tumorsex(df$tumorsex)
  }
  tibble(
    mcs_fac = factor(dplyr::case_when(
      df$mcs == 1 ~ "Metastatic",
      df$mcs == 0 ~ "Non-metastatic",
      TRUE ~ NA_character_
    ), levels = LVL_mcs),
    age6          = factor(fmt_alterfb(df$alterfb),        levels = LVL_age),
    schu3         = factor(schu_lbl,                       levels = LVL_schu),
    timediag2     = factor(fmt_timediag2cat(df$timediagj), levels = LVL_tdiag),
    tumorsex4_lab = factor(tum_lbl,                        levels = LVL_tsex)
  )
}

############################################
# Analysis universe: mcs observed (SAS: where mcs ne .)
############################################
analysis_base <- studypop %>% filter(!is.na(mcs))

############################################
# BEFORE MI counts (observed, analysis universe)
############################################
vars_tab <- c("age6","schu3","timediag2","tumorsex4_lab")

count_by_var <- function(df, var){
  df %>%
    select(mcs_fac, !!sym(var)) %>%
    filter(!is.na(mcs_fac), !is.na(.data[[var]])) %>%
    count(.data[[var]], mcs_fac, name = "n") %>%
    group_by(mcs_fac) %>%
    mutate(prop = n / sum(n)) %>%
    ungroup() %>%
    rename(level = 1) %>%
    mutate(variable = var, .before = 1)
}

before_df     <- to_display(analysis_base)
before_counts <- bind_rows(lapply(vars_tab, \(v) count_by_var(before_df, v)))

############################################
# Missing counts BEFORE MI (requested)
############################################
miss_before_overall <- {
  tmp <- to_display(analysis_base)
  tibble(
    age6_missing       = sum(is.na(tmp$age6)),
    schu3_missing      = sum(is.na(tmp$schu3)),
    timediag2_missing  = sum(is.na(tmp$timediag2)),
    tumorsex4_missing  = sum(is.na(tmp$tumorsex4_lab)),
    N                  = nrow(tmp)
  )
}
print(miss_before_overall)

miss_before_by_mcs <- {
  tmp <- to_display(analysis_base) %>% mutate(mcs = as.character(mcs_fac))
  tmp %>%
    group_by(mcs) %>%
    summarise(
      age6_missing      = sum(is.na(age6)),
      schu3_missing     = sum(is.na(schu3)),
      timediag2_missing = sum(is.na(timediag2)),
      tumorsex4_missing = sum(is.na(tumorsex4_lab)),
      N                 = dplyr::n(),
      .groups = "drop"
    )
}
print(miss_before_by_mcs)

############################################
# MULTIPLE IMPUTATION on analysis universe
# - Include outcomes + covariates
# - Do NOT impute mcs (but use it as predictor)
############################################
choose_100 <- function(df, bases) {
  sapply(bases, function(n) {
    cands <- c(paste0(n, "100"), paste0(n, "_100"))
    pick <- cands[cands %in% names(df)]
    if (length(pick)) pick[1] else n
  }, USE.NAMES = FALSE)
}
# outcomes
stress_vars_bases <- c("fbk_total_sum")
hrqol_vars        <- c("PF","RF","EF","CF","SF","qL","sl","pa","dy","fi","di","co","ap","NV","FA")
fear_vars_bases   <- c("pafkf_aff","pafkf_fam","pafkf_occ","pafkf_ind")
gds_vars_bases    <- c("gdstotal")
stress_vars <- choose_100(analysis_base, stress_vars_bases)
fear_vars   <- choose_100(analysis_base, fear_vars_bases)
gds_vars    <- choose_100(analysis_base, gds_vars_bases)

imp_input <- analysis_base %>%
  mutate(
    alterfb   = suppressWarnings(as.numeric(alterfb)),
    timediagj = suppressWarnings(as.numeric(timediagj)),
    schu_cat  = factor(fmt_educat(schu), levels = LVL_schu),
    tumorsex  = factor(fmt_tumorsex(tumorsex), levels = LVL_tsex)
  ) %>%
  select(any_of(c(stress_vars, hrqol_vars, fear_vars, gds_vars,
                  "alterfb","timediagj","schu_cat","tumorsex","mcs")))

# dynamic method assigner
assign_methods <- function(df, base_meth = list()){
  ini <- mice(df, maxit = 0, print = FALSE)
  meth <- ini$method
  pred <- ini$predictorMatrix
  for (nm in names(base_meth)) meth[nm] <- base_meth[[nm]]
  for (nm in names(df)) {
    if (nm %in% names(base_meth)) next
    if (nm == "mcs") next
    v <- df[[nm]]
    if (is.factor(v) || is.character(v)) {
      k <- nlevels(as.factor(v))
      meth[nm] <- if (k <= 2) "logreg" else "polyreg"
    } else {
      meth[nm] <- "pmm"
    }
  }
  list(meth = meth, pred = pred)
}

mm <- assign_methods(imp_input, base_meth = c(mcs = ""))
meth <- mm$meth
pred <- mm$pred

# never impute mcs; use it as predictor
meth["mcs"]   <- ""
pred["mcs", ] <- 0
pred[, "mcs"] <- 1

# reinforce methods for known variables
cont_like <- intersect(names(imp_input), c(stress_vars, hrqol_vars, fear_vars, gds_vars, "alterfb", "timediagj"))
meth[cont_like] <- "pmm"
meth["schu_cat"] <- "polyreg"
meth["tumorsex"] <- "polyreg"

set.seed(2025)
imp <- mice(
  imp_input,
  m = 16, maxit = 5,
  method = meth,
  predictorMatrix = pred,
  printFlag = TRUE
)

############################################
# AFTER MI (pooled) — counts
############################################
completed_list <- complete(imp, "all")

completed_for_display <- lapply(completed_list, function(df){
  disp <- tibble(
    mcs      = df$mcs,
    alterfb  = df$alterfb,
    schu     = df$schu_cat,     # already labeled factor
    timediagj= df$timediagj,
    tumorsex = df$tumorsex      # already labeled factor
  )
  to_display(disp)
})

mi_counts <- imap_dfr(completed_for_display, function(df, i){
  bind_rows(lapply(vars_tab, \(v) count_by_var(df, v))) %>% mutate(.imp = i)
})

mi_pooled <- mi_counts %>%
  group_by(variable, level, mcs_fac) %>%
  summarise(mean_n = mean(n), mean_prop = mean(prop), .groups = "drop")

############################################
# PSM on imputed data (2:1 nearest, ATT) – covariates only
############################################
mim <- matchthem(
  formula  = mcs ~ alterfb + schu_cat + timediagj + tumorsex,
  datasets = imp,
  method   = "nearest",
  ratio    = 2,
  estimand = "ATT"
)

matched_list <- complete(mim, "all")

matched_for_display <- lapply(matched_list, function(df){
  disp <- tibble(
    mcs      = df$mcs,
    alterfb  = df$alterfb,
    schu     = df$schu_cat,
    timediagj= df$timediagj,
    tumorsex = df$tumorsex
  )
  to_display(disp)
})

match_counts <- imap_dfr(matched_for_display, function(df, i){
  bind_rows(lapply(vars_tab, \(v) count_by_var(df, v))) %>% mutate(.imp = i)
})

match_pooled <- match_counts %>%
  group_by(variable, level, mcs_fac) %>%
  summarise(mean_n = mean(n), mean_prop = mean(prop), .groups = "drop")

############################################
# FINAL TABLE (Before vs After MI vs After Matching)
############################################
fmt_side <- function(df, side_label){
  df %>%
    mutate(
      col = paste0(as.character(mcs_fac), " (", side_label, ")"),
      value = if ("n" %in% names(df)) {
        sprintf("%d (%.1f%%)", n, 100*prop)
      } else {
        sprintf("%.0f (%.1f%%)", mean_n, 100*mean_prop)
      }
    ) %>%
    select(variable, level, col, value) %>%
    pivot_wider(names_from = col, values_from = value)
}

before_fmt <- fmt_side(before_counts, "Before MI")
mi_fmt     <- fmt_side(mi_pooled,    "After MI, pooled")
match_fmt  <- fmt_side(match_pooled, "After Matching, pooled")

tab_all <- Reduce(function(a,b) full_join(a,b, by = c("variable","level")),
                  list(before_fmt, mi_fmt, match_fmt)) %>%
  mutate(variable = dplyr::recode(variable,
                                  age6="Age (years, SAS bins)",
                                  schu3="Education",
                                  timediag2="Years since diagnosis",
                                  tumorsex4_lab="Tumor x Sex")) %>%
  arrange(factor(variable, levels = c("Age (years, SAS bins)","Education",
                                      "Years since diagnosis","Tumor x Sex")),
          level)

gt_tbl <- tab_all %>%
  gt(rowname_col = "level", groupname_col = "variable") %>%
  tab_header(title = "Counts by metastasis status: Before MI vs After MI (pooled) vs After Matching (pooled)") %>%
  tab_spanner(label = "Before MI", columns = contains("(Before MI)")) %>%
  tab_spanner(label = "After MI (pooled over 16)", columns = contains("(After MI, pooled)")) %>%
  tab_spanner(label = "After Matching (pooled over 16)", columns = contains("(After Matching, pooled)")) %>%
  cols_label(level ~ "Category") %>%
  tab_options(table.font.size = px(12))

gt_tbl

############################################
# OUTCOME TABLE AFTER MATCHING
# - Correct outcome names (using choose_100 on matched data)
# - Pooled means + 95% CI
# - Adjusted p-values from:
#   outcome ~ mcs + alterfb + schu_cat + timediagj + tumorsex
############################################

library(mice)
library(dplyr)
library(tidyr)
library(purrr)
library(gt)

# Full matched datasets (from earlier: matched_list <- complete(mim, "all"))
matched_full_list <- matched_list

# Re-derive actual outcome variable names FROM matched data
stress_vars <- choose_100(matched_full_list[[1]], stress_vars_bases)
fear_vars   <- choose_100(matched_full_list[[1]], fear_vars_bases)
gds_vars    <- choose_100(matched_full_list[[1]], gds_vars_bases)

outcome_vars_raw <- c(stress_vars, hrqol_vars, fear_vars, gds_vars)
outcome_vars     <- unique(intersect(names(matched_full_list[[1]]), outcome_vars_raw))

############################################
# Rubin pooling helpers
############################################

# Means + 95% CI (for outcomes)
rubin_pool_mean_ci <- function(mean_vec, u_vec, conf.level = 0.95){
  mean_vec <- mean_vec[is.finite(mean_vec)]
  u_vec    <- u_vec[is.finite(u_vec)]
  m <- length(mean_vec)
  if (m == 0L) return(list(mean = NA_real_, lwr = NA_real_, upr = NA_real_))
  
  Q_bar <- mean(mean_vec)
  U_bar <- mean(u_vec)
  B     <- if (m > 1) stats::var(mean_vec) else 0
  
  T_var <- U_bar + (1 + 1/m) * B
  se    <- sqrt(T_var)
  alpha <- 1 - conf.level
  
  if (B > 0){
    df    <- (m - 1) * (1 + U_bar / ((1 + 1/m) * B))^2
    tcrit <- stats::qt(1 - alpha/2, df)
  } else {
    df    <- Inf
    tcrit <- stats::qnorm(1 - alpha/2)
  }
  
  list(
    mean = Q_bar,
    lwr  = Q_bar - tcrit * se,
    upr  = Q_bar + tcrit * se
  )
}

# Scalar parameter (regression coef) pooling for p-values
rubin_pool_scalar <- function(est_vec, var_vec, conf.level = 0.95){
  est_vec <- est_vec[is.finite(est_vec)]
  var_vec <- var_vec[is.finite(var_vec)]
  m <- length(est_vec)
  if (m == 0L) {
    return(list(est = NA_real_, se = NA_real_, t = NA_real_, df = NA_real_,
                p = NA_real_, lwr = NA_real_, upr = NA_real_))
  }
  
  Q_bar <- mean(est_vec)
  U_bar <- mean(var_vec)
  B     <- if (m > 1) stats::var(est_vec) else 0
  
  T_var <- U_bar + (1 + 1/m) * B
  se    <- sqrt(T_var)
  alpha <- 1 - conf.level
  
  if (B > 0){
    df    <- (m - 1) * (1 + U_bar / ((1 + 1/m) * B))^2
    tcrit <- stats::qt(1 - alpha/2, df)
  } else {
    df    <- Inf
    tcrit <- stats::qnorm(1 - alpha/2)
  }
  
  tval <- Q_bar / se
  pval <- 2 * stats::pt(abs(tval), df = df, lower.tail = FALSE)
  
  list(
    est = Q_bar,
    se  = se,
    t   = tval,
    df  = df,
    p   = pval,
    lwr = Q_bar - tcrit * se,
    upr = Q_bar + tcrit * se
  )
}

############################################
# Per-imputation outcome stats by mcs (for means/CI)
############################################
mi_outcome_stats <- purrr::imap_dfr(matched_full_list, function(df, i){
  df %>%
    dplyr::select(mcs, alterfb, schu_cat, timediagj, tumorsex, dplyr::all_of(outcome_vars)) %>%
    tidyr::pivot_longer(
      cols      = dplyr::all_of(outcome_vars),
      names_to  = "variable",
      values_to = "value"
    ) %>%
    dplyr::group_by(variable, mcs) %>%
    dplyr::summarise(
      n    = sum(!is.na(value)),
      mean = mean(value, na.rm = TRUE),
      sd   = sd(value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(.imp = i)
})

############################################
# Pool means + 95% CI across imputations
############################################
after_match_outcomes <- mi_outcome_stats %>%
  dplyr::group_by(variable, mcs) %>%
  dplyr::group_modify(~{
    n_vec    <- .x$n
    mean_vec <- .x$mean
    sd_vec   <- .x$sd
    u_vec    <- (sd_vec^2) / pmax(n_vec, 1)
    
    rp <- rubin_pool_mean_ci(mean_vec, u_vec)
    
    tibble::tibble(
      N    = round(mean(n_vec, na.rm = TRUE)),
      mean = rp$mean,
      lwr  = rp$lwr,
      upr  = rp$upr
    )
  }) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    mcs_lab = factor(
      dplyr::if_else(mcs == 1, "Metastatic", "Non-metastatic"),
      levels = LVL_mcs
    )
  )

############################################
# Pooled p-values from adjusted models:
# outcome ~ mcs + alterfb + schu_cat + timediagj + tumorsex
############################################
get_pvals_after_matching <- function(matched_list, outcome_vars) {
  purrr::map_dfr(outcome_vars, function(v) {
    
    est_vec <- numeric(length(matched_list))
    var_vec <- numeric(length(matched_list))
    
    for (i in seq_along(matched_list)) {
      df <- matched_list[[i]]
      f  <- as.formula(
        paste(v, "~ mcs + alterfb + schu_cat + timediagj + tumorsex")
      )
      fit <- lm(f, data = df)
      
      coefs <- summary(fit)$coef
      est_vec[i] <- coefs["mcs", "Estimate"]
      var_vec[i] <- coefs["mcs", "Std. Error"]^2
    }
    
    rp <- rubin_pool_scalar(est_vec, var_vec)
    
    tibble::tibble(
      variable = v,
      est      = rp$est,
      p_value  = rp$p
    )
  })
}

pvals_match <- get_pvals_after_matching(matched_full_list, outcome_vars)

############################################
# Outcome grouping + readable labels
############################################
var_labels <- c(
  "fbk_total_sum"    = "Distress (FBK total)",
  "PF" = "Physical functioning",
  "RF" = "Role functioning",
  "EF" = "Emotional functioning",
  "CF" = "Cognitive functioning",
  "SF" = "Social functioning",
  "qL" = "Global QoL",
  "sl" = "Sleep problems",
  "pa" = "Pain",
  "dy" = "Dyspnea",
  "fi" = "Fatigue",
  "di" = "Diarrhea",
  "co" = "Constipation",
  "ap" = "Appetite loss",
  "NV" = "Nausea/vomiting",
  "FA" = "Financial difficulties",
  "pafkf_aff"     = "Fear (affective)",
  "pafkf_fam"     = "Fear (family)",
  "pafkf_occ"     = "Fear (occupational)",
  "pafkf_ind"     = "Fear (individual)",
  "pafkf_aff100"  = "Fear (affective, 0–100)",
  "pafkf_fam100"  = "Fear (family, 0–100)",
  "pafkf_occ100"  = "Fear (occupational, 0–100)",
  "pafkf_ind100"  = "Fear (individual, 0–100)",
  "gdstotal"      = "Depression (GDS total)",
  "gdstotal100"   = "Depression (GDS total, 0–100)"
)

after_match_outcomes2 <- after_match_outcomes %>%
  dplyr::left_join(pvals_match, by = "variable") %>%
  dplyr::mutate(
    outcome_group = dplyr::case_when(
      variable %in% stress_vars ~ "Stress",
      variable %in% hrqol_vars  ~ "HRQoL",
      variable %in% fear_vars   ~ "Fear of recurrence",
      variable %in% gds_vars    ~ "Depression (GDS)",
      TRUE                      ~ "Other"
    ),
    variable_label = dplyr::recode(variable, !!!var_labels)
  )

############################################
# Final wide outcome table with means, CIs, and p-values
############################################
tab_outcomes_match <- after_match_outcomes2 %>%
  dplyr::mutate(
    col   = paste0(as.character(mcs_lab), " (mean, 95% CI)"),
    value = sprintf("%.2f (%.2f; %.2f)", mean, lwr, upr)
  ) %>%
  dplyr::select(outcome_group, variable, variable_label, col, value, p_value) %>%
  tidyr::pivot_wider(names_from = col, values_from = value) %>%
  dplyr::distinct(variable_label, .keep_all = TRUE) %>%  # one row per outcome
  dplyr::arrange(outcome_group, variable_label)

gt_outcomes_match <- tab_outcomes_match %>%
  gt::gt(rowname_col = "variable_label", groupname_col = "outcome_group") %>%
  gt::tab_header(
    title = "Pooled outcomes by metastasis status after MI + matching"
  ) %>%
  gt::cols_label(
    `Metastatic (mean, 95% CI)`     = "Metastatic",
    `Non-metastatic (mean, 95% CI)` = "Non-metastatic",
    p_value                         = "p-value"
  ) %>%
  gt::fmt_number(columns = "p_value", decimals = 3) %>%
  gt::tab_options(table.font.size = gt::px(12))

gt_outcomes_match


############################################
# STRATIFIED OUTCOME TABLES AFTER MATCHING
# - by sex (Weiblich / Männlich)
# - by age (<70 / 70+)
# - by tumorsex (4 categories)
############################################

# Generic helper to build a stratified outcome table
# NOTE: adjust_vars controls which covariates you adjust for.
# For tumorsex-strata, we will *not* include "tumorsex" in adjust_vars.
make_outcome_table_strat <- function(matched_list, strat_fun, strat_label_prefix,
                                     adjust_vars = c("alterfb", "schu_cat", "timediagj", "tumorsex")) {
  # 1) Per-imputation summary stats by mcs and stratum
  mi_stats_strat <- purrr::imap_dfr(matched_list, function(df, i){
    df2 <- df %>%
      dplyr::mutate(.stratum = strat_fun(.))
    
    df2 %>%
      dplyr::filter(!is.na(.stratum)) %>%
      dplyr::select(.stratum, mcs, alterfb, schu_cat, timediagj, tumorsex,
                    dplyr::all_of(outcome_vars)) %>%
      tidyr::pivot_longer(
        cols      = dplyr::all_of(outcome_vars),
        names_to  = "variable",
        values_to = "value"
      ) %>%
      dplyr::group_by(.stratum, variable, mcs) %>%
      dplyr::summarise(
        n    = sum(!is.na(value)),
        mean = mean(value, na.rm = TRUE),
        sd   = sd(value, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      dplyr::mutate(.imp = i)
  })
  
  # 2) Pool means + 95% CI across imputations (within each stratum)
  pooled_strat <- mi_stats_strat %>%
    dplyr::group_by(.stratum, variable, mcs) %>%
    dplyr::group_modify(~{
      n_vec    <- .x$n
      mean_vec <- .x$mean
      sd_vec   <- .x$sd
      u_vec    <- (sd_vec^2) / pmax(n_vec, 1)
      
      rp <- rubin_pool_mean_ci(mean_vec, u_vec)
      
      tibble::tibble(
        N    = round(mean(n_vec, na.rm = TRUE)),
        mean = rp$mean,
        lwr  = rp$lwr,
        upr  = rp$upr
      )
    }) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      mcs_lab = factor(
        dplyr::if_else(mcs == 1, "Metastatic", "Non-metastatic"),
        levels = LVL_mcs
      )
    )
  
  # 3) Pooled p-values from adjusted models within each stratum:
  strata_levels <- pooled_strat$.stratum %>% unique() %>% as.character()
  
  pvals_strat <- purrr::map_dfr(outcome_vars, function(v) {
    purrr::map_dfr(strata_levels, function(s) {
      
      est_vec <- c()
      var_vec <- c()
      
      for (i in seq_along(matched_list)) {
        df <- matched_list[[i]] %>%
          dplyr::mutate(.stratum = strat_fun(.)) %>%
          dplyr::filter(.stratum == s)
        
        # skip if too few or only one mcs group present
        mcs_non_na <- df$mcs[!is.na(df$mcs)]
        if (length(mcs_non_na) < 3 || length(unique(mcs_non_na)) < 2) {
          next
        }
        
        # build adjustment formula depending on adjust_vars
        rhs <- c("mcs", adjust_vars)
        rhs <- rhs[!is.na(rhs) & nzchar(rhs)]
        f <- as.formula(
          paste(v, "~", paste(rhs, collapse = " + "))
        )
        
        fit <- try(stats::lm(f, data = df), silent = TRUE)
        if (inherits(fit, "try-error")) next
        
        coefs <- summary(fit)$coef
        if (!("mcs" %in% rownames(coefs))) next
        
        est_vec <- c(est_vec, coefs["mcs", "Estimate"])
        var_vec <- c(var_vec, coefs["mcs", "Std. Error"]^2)
      }
      
      if (length(est_vec) == 0L) {
        return(tibble::tibble(
          variable = v,
          .stratum = s,
          est      = NA_real_,
          p_value  = NA_real_
        ))
      }
      
      rp <- rubin_pool_scalar(est_vec, var_vec)
      
      tibble::tibble(
        variable = v,
        .stratum = s,
        est      = rp$est,
        p_value  = rp$p
      )
    })
  })
  
  # 4) Add outcome group + labels and build wide table
  out2 <- pooled_strat %>%
    dplyr::left_join(pvals_strat, by = c("variable", ".stratum")) %>%
    dplyr::mutate(
      outcome_group = dplyr::case_when(
        variable %in% stress_vars ~ "Stress",
        variable %in% hrqol_vars  ~ "HRQoL",
        variable %in% fear_vars   ~ "Fear of recurrence",
        variable %in% gds_vars    ~ "Depression (GDS)",
        TRUE                      ~ "Other"
      ),
      variable_label = dplyr::recode(variable, !!!var_labels),
      group_label    = paste0(strat_label_prefix, ": ", .stratum, " - ", outcome_group)
    )
  
  tab <- out2 %>%
    dplyr::mutate(
      col   = paste0(as.character(mcs_lab), " (mean, 95% CI)"),
      value = sprintf("%.2f (%.2f; %.2f)", mean, lwr, upr)
    ) %>%
    dplyr::select(group_label, variable_label, col, value, p_value) %>%
    tidyr::pivot_wider(names_from = col, values_from = value) %>%
    dplyr::distinct(group_label, variable_label, .keep_all = TRUE) %>%
    dplyr::arrange(group_label, variable_label)
  
  gt::gt(tab, rowname_col = "variable_label", groupname_col = "group_label") %>%
    gt::tab_header(
      title = paste0("Pooled outcomes by metastasis status after MI + matching (", strat_label_prefix, " strata)")
    ) %>%
    gt::cols_label(
      `Metastatic (mean, 95% CI)`     = "Metastatic",
      `Non-metastatic (mean, 95% CI)` = "Non-metastatic",
      p_value                         = "p-value"
    ) %>%
    gt::fmt_number(columns = "p_value", decimals = 3) %>%
    gt::tab_options(table.font.size = gt::px(12))
}

############################################
# Stratification 1: Sex (Weiblich / Männlich)
# -> DO NOT adjust for tumorsex
############################################
sex_fun <- function(df){
  sex <- dplyr::case_when(
    df$tumorsex %in% c("Brustkrebs", "Darmkrebs, Frauen") ~ "Weiblich",
    df$tumorsex %in% c("Darmkrebs, Männer", "Prostatakrebs") ~ "Männlich",
    TRUE ~ NA_character_
  )
  factor(sex, levels = c("Weiblich", "Männlich"))
}

gt_outcomes_match_by_sex <- make_outcome_table_strat(
  matched_full_list,
  strat_fun          = sex_fun,
  strat_label_prefix = "Sex",
  adjust_vars        = c("alterfb", "schu_cat", "timediagj")  # dropped tumorsex
)

############################################
# Stratification 2: Age (<70 / 70+)
# -> DO NOT adjust for alterfb
############################################
age_fun <- function(df){
  age_num <- suppressWarnings(as.numeric(df$alterfb))
  grp <- dplyr::case_when(
    !is.na(age_num) & age_num < 70 ~ "<70",
    !is.na(age_num) & age_num >=70 ~ "70+",
    TRUE                           ~ NA_character_
  )
  factor(grp, levels = c("<70","70+"))
}

gt_outcomes_match_by_age <- make_outcome_table_strat(
  matched_full_list,
  strat_fun          = age_fun,
  strat_label_prefix = "Age",
  adjust_vars        = c("schu_cat", "timediagj", "tumorsex")  # dropped alterfb
)

############################################
# Stratification 3: Tumor x Sex (4 categories)
# -> already NOT adjusting for tumorsex (correct)
############################################
tumorsex_fun <- function(df){
  as.character(df$tumorsex)
}

gt_outcomes_match_by_tumorsex <- make_outcome_table_strat(
  matched_full_list,
  strat_fun          = tumorsex_fun,
  strat_label_prefix = "Tumorsex",
  adjust_vars        = c("alterfb", "schu_cat", "timediagj")  # still no tumorsex
)

# Print to check:
gt_outcomes_match_by_sex
gt_outcomes_match_by_age
gt_outcomes_match_by_tumorsex




###--------------------------------------------###
# NEW: Stratified difference tables
# - adjusted difference = coefficient of mcs
#   from outcome ~ mcs + adjust_vars
# - pooled across imputations with Rubin rules
###--------------------------------------------###

make_difference_table_strat <- function(matched_list, strat_fun, strat_label_prefix,
                                        adjust_vars = c("alterfb", "schu_cat", "timediagj", "tumorsex")) {
  
  # Get all distinct strata across imputations (FIXED PART)
  strata_levels <- matched_list %>%
    purrr::map(~ strat_fun(.x)) %>%
    purrr::map(~ as.character(.x[!is.na(.x)])) %>%
    unlist(use.names = FALSE) %>%
    unique()
  
  diff_strat <- purrr::map_dfr(outcome_vars, function(v) {
    purrr::map_dfr(strata_levels, function(s) {
      
      est_vec <- c()
      var_vec <- c()
      
      for (i in seq_along(matched_list)) {
        df <- matched_list[[i]] %>%
          dplyr::mutate(.stratum = strat_fun(.)) %>%
          dplyr::filter(.stratum == s)
        
        # skip if too few or only one mcs group present
        mcs_non_na <- df$mcs[!is.na(df$mcs)]
        if (length(mcs_non_na) < 3 || length(unique(mcs_non_na)) < 2) {
          next
        }
        
        # build adjustment formula depending on adjust_vars
        rhs <- c("mcs", adjust_vars)
        rhs <- rhs[!is.na(rhs) & nzchar(rhs)]
        f <- as.formula(
          paste(v, "~", paste(rhs, collapse = " + "))
        )
        
        fit <- try(stats::lm(f, data = df), silent = TRUE)
        if (inherits(fit, "try-error")) next
        
        coefs <- summary(fit)$coef
        if (!("mcs" %in% rownames(coefs))) next
        
        est_vec <- c(est_vec, coefs["mcs", "Estimate"])
        var_vec <- c(var_vec, coefs["mcs", "Std. Error"]^2)
      }
      
      if (length(est_vec) == 0L) {
        return(tibble::tibble(
          variable     = v,
          .stratum     = s,
          diff_est     = NA_real_,
          diff_lwr     = NA_real_,
          diff_upr     = NA_real_,
          p_value      = NA_real_
        ))
      }
      
      rp <- rubin_pool_scalar(est_vec, var_vec)
      
      tibble::tibble(
        variable     = v,
        .stratum     = s,
        diff_est     = rp$est,   # adjusted difference mcs=1 - mcs=0
        diff_lwr     = rp$lwr,
        diff_upr     = rp$upr,
        p_value      = rp$p
      )
    })
  })
  
  # Add labels and make a neat table
  diff_tab <- diff_strat %>%
    dplyr::mutate(
      outcome_group = dplyr::case_when(
        variable %in% stress_vars ~ "Stress",
        variable %in% hrqol_vars  ~ "HRQoL",
        variable %in% fear_vars   ~ "Fear of recurrence",
        variable %in% gds_vars    ~ "Depression (GDS)",
        TRUE                      ~ "Other"
      ),
      variable_label = dplyr::recode(variable, !!!var_labels),
      group_label    = paste0(strat_label_prefix, ": ", .stratum, " - ", outcome_group),
      diff_str       = dplyr::if_else(
        !is.na(diff_est),
        sprintf("%.2f (%.2f; %.2f)", diff_est, diff_lwr, diff_upr),
        NA_character_
      )
    ) %>%
    dplyr::select(
      group_label,
      variable_label,
      diff_str,
      p_value
    ) %>%
    dplyr::arrange(group_label, variable_label)
  
  gt::gt(diff_tab,
         rowname_col   = "variable_label",
         groupname_col = "group_label") %>%
    gt::tab_header(
      title = paste0(
        "Adjusted difference (Metastatic − Non-metastatic) by ",
        strat_label_prefix, " strata"
      )
    ) %>%
    gt::cols_label(
      diff_str = "Difference (mcs=1 − mcs=0, 95% CI)",
      p_value  = "p-value"
    ) %>%
    gt::fmt_number(columns = "p_value", decimals = 3) %>%
    gt::tab_options(table.font.size = gt::px(12))
}

### Sex-stratified differences (males vs females) ###

gt_diff_by_sex <- make_difference_table_strat(
  matched_full_list,
  strat_fun          = sex_fun,
  strat_label_prefix = "Sex",
  adjust_vars        = c("alterfb", "schu_cat", "timediagj", "tumorsex")
)

gt_diff_by_sex

### Age-stratified differences (<70 vs 70+) ###

gt_diff_by_age <- make_difference_table_strat(
  matched_full_list,
  strat_fun          = age_fun,
  strat_label_prefix = "Age",
  adjust_vars        = c("alterfb", "schu_cat", "timediagj", "tumorsex")  # keep tumorsex
)

gt_diff_by_age

### Tumorsex-stratified differences (4 groups) ###
gt_diff_by_tumorsex <- make_difference_table_strat(
  matched_full_list,
  strat_fun          = tumorsex_fun,
  strat_label_prefix = "Tumorsex",
  adjust_vars        = c("alterfb", "schu_cat", "timediagj")  # NO tumorsex here
)

gt_diff_by_tumorsex
