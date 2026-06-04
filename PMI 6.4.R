# ==========================================================
# BVAR MODEL A — EXTERNAL SHOCKS (STRESS SCENARIO)
# PMI + L_COAL + L_COPPER + L_FXUS + RGDPG + INF +
#   SA_UNEM + RATELOAN + L_LOAN → NPL/LOAN
# ==========================================================

# ---- Control panel ----
DATA_FILE       <- "C:/Users/baten/OneDrive/Desktop/VAR/VAR uneleh data.xlsx"
DATA_SHEET      <- "BVAR uneleh data"
CSV_PATH_STRESS <- "C:/Users/baten/OneDrive/Desktop/VAR/ModelA_NPL_table_Stress.csv"
CSV_PEAK        <- "C:/Users/baten/OneDrive/Desktop/VAR/ModelA_NPL_Peak_Stress.csv"

BVAR_ORDER <- c("PMI", "l_Coal", "l_Copper", "l_fxus",
                "rgdpg", "inf", "sa_unem", "rateloan",
                "l_loan", "NPL/LOAN")

SHOCKS_STRESS <- list(pmi = list(var = "PMI", size = -3))

NPL_VAR        <- "NPL/LOAN"
NPL_FOCUS_VARS <- c(NPL_VAR)

BVAR_LAGS   <- 2
BVAR_DRAWS  <- 50000
BVAR_BURN   <- 5000
IRF_HORIZON <- 20
FC_HORIZON  <- 20

PRIOR_LAMBDA <- 0.15
PRIOR_ALPHA  <- 1
PRIOR_PSI    <- 0.50

PLOT_NCOL       <- 4
PLOT_BASE_SIZE  <- 16
REPORT_HORIZONS <- c(1, 2, 4, 6, 8, 10, 12, 16, 20)

COL_STRESS <- "#A50F15"
COL_RIBBON <- "#F4CCCC"

# ---- Libraries ----
library(tidyverse)
library(lubridate)
library(tseries)
library(seasonal)
library(zoo)
library(BVAR)
library(vars)
library(ggplot2)
library(readxl)
library(scales)
library(showtext)

font_add("Times New Roman",
         regular = "times.ttf", bold = "timesbd.ttf",
         italic = "timesi.ttf", bolditalic = "timesbi.ttf")
showtext_auto()

select  <- dplyr::select
filter  <- dplyr::filter
mutate  <- dplyr::mutate
arrange <- dplyr::arrange

# ---- Data preparation ----
df <- read_excel(DATA_FILE, sheet = DATA_SHEET)
df$date <- as.yearqtr(df$date, format = "%Y-%q")

log_safe <- function(x) log(pmax(as.numeric(x), 1e-10))

df <- df %>%
  mutate(
    l_npl    = log_safe(npl),
    l_fxus   = log_safe(fxus),
    l_Coal   = log_safe(Coal),
    l_Copper = log_safe(Copper),
    l_loan   = log_safe(loan),
    l_M2     = log_safe(M2),
    l_rate   = log_safe(rateloan)
  )

sa_adjust <- function(x, start = c(2006, 3)) {
  tsx <- ts(na.omit(as.numeric(x)), start = start, frequency = 4)
  as.numeric(final(seas(tsx)))
}

df <- df %>% mutate(sa_unem = sa_adjust(unem))

# ---- Labels & theme ----
MN_LABELS <- c(
  "PMI"      = "Хятадын PMI",
  "l_Coal"   = "Нүүрсний үнэ (лог)",
  "l_Copper" = "Зэсийн үнэ (лог)",
  "rgdpg"    = "Бодит ДНБ өсөлт (%)",
  "inf"      = "Инфляц (%)",
  "sa_unem"  = "Ажилгүйдэл (%)",
  "rateloan" = "Зээлийн хүү (%)",
  "l_fxus"   = "Ам.доллар ханш (лог)",
  "l_loan"   = "Нийт зээл (лог)",
  "NPL/LOAN" = "ЧЗ/Нийт зээл (%)"
)

MN_SHOCK_NAMES <- c(pmi = "Хятадын PMI")

mn <- function(v) ifelse(v %in% names(MN_LABELS), MN_LABELS[v], v)

theme_bvar <- function(base = PLOT_BASE_SIZE) {
  theme_minimal(base_size = base, base_family = "Times New Roman") +
    theme(
      text             = element_text(family = "Times New Roman"),
      strip.text       = element_text(face = "bold", size = base - 3,
                                      margin = margin(b = 4)),
      strip.background = element_rect(fill = "#FDECEA", color = NA),
      panel.grid.major = element_line(color = "gray92", linewidth = 0.4),
      panel.grid.minor = element_blank(),
      panel.border     = element_rect(color = "gray85", fill = NA, linewidth = 0.4),
      panel.spacing    = unit(0.8, "lines"),
      plot.title       = element_text(face = "bold", size = base, hjust = 0,
                                      margin = margin(b = 4)),
      plot.subtitle    = element_text(size = base - 4, color = "gray10", hjust = 0,
                                      margin = margin(b = 8)),
      plot.caption     = element_text(size = base - 6, color = "gray20", hjust = 0,
                                      margin = margin(t = 8)),
      plot.background  = element_rect(fill = "white", color = NA),
      plot.margin      = margin(12, 12, 8, 12),
      axis.title       = element_text(size = base - 4, color = "gray20"),
      axis.text        = element_text(size = base - 5, color = "gray10"),
      legend.position  = "bottom"
    )
}

# ---- Build dataset ----
bvar_vars <- BVAR_ORDER[BVAR_ORDER %in% names(df)]
bvar_data <- df %>% dplyr::select(all_of(bvar_vars)) %>% drop_na()

# ---- BVAR estimation ----
priors <- bv_priors(
  mn = bv_mn(
    lambda = bv_lambda(PRIOR_LAMBDA),
    alpha  = bv_alpha(PRIOR_ALPHA),
    psi    = bv_psi(PRIOR_PSI)
  )
)

bvar_model <- bvar(
  data   = bvar_data,
  lags   = BVAR_LAGS,
  n_draw = BVAR_DRAWS,
  n_burn = BVAR_BURN,
  priors = priors
)

# ---- IRF extraction ----
irfs <- irf(bvar_model, horizon = IRF_HORIZON)
Q    <- irfs$quants

n_resp <- dim(Q)[2]; H_irf <- dim(Q)[3]; n_shk <- dim(Q)[4]

irf_raw <- do.call(rbind, lapply(seq_len(n_shk), function(s) {
  do.call(rbind, lapply(seq_len(n_resp), function(r) {
    do.call(rbind, lapply(seq_len(H_irf), function(h) {
      data.frame(
        shock    = bvar_vars[s],
        response = bvar_vars[r],
        horizon  = as.integer(h),
        lower    = Q[1, r, h, s],
        median   = Q[2, r, h, s],
        upper    = Q[3, r, h, s],
        stringsAsFactors = FALSE
      )
    }))
  }))
}))

sd_map <- sapply(bvar_vars, function(v) sd(na.omit(as.numeric(bvar_data[[v]]))))

# ---- Shock scaling ----
apply_shocks <- function(shock_list) {
  active <- Filter(function(s) s$size != 0, shock_list)
  result <- lapply(names(active), function(nm) {
    s_var  <- active[[nm]]$var
    s_size <- active[[nm]]$size
    if (!s_var %in% bvar_vars) return(NULL)
    
    scale <- s_size / sd_map[s_var]
    df_scaled <- irf_raw %>%
      dplyr::filter(shock == s_var) %>%
      dplyr::mutate(median = median * scale,
                    lower  = lower  * scale,
                    upper  = upper  * scale)
    
    h0_rows <- do.call(rbind, lapply(bvar_vars, function(resp) {
      if (resp == s_var) {
        data.frame(shock = s_var, response = resp, horizon = 0L,
                   lower = s_size, median = s_size, upper = s_size)
      } else {
        data.frame(shock = s_var, response = resp, horizon = 0L,
                   lower = 0, median = 0, upper = 0)
      }
    }))
    dplyr::bind_rows(h0_rows, df_scaled) %>% dplyr::arrange(response, horizon)
  })
  names(result) <- names(active)
  Filter(Negate(is.null), result)
}

shocked_stress <- apply_shocks(SHOCKS_STRESS)
active_stress  <- Filter(function(s) s$size != 0, SHOCKS_STRESS)

# ==========================================================
# INDIVIDUAL SHOCK IRF PLOTS
# ==========================================================
plot_irf_stress <- function(shocked_irfs, active_shocks, shock_name_map) {
  for (nm in names(shocked_irfs)) {
    s_var    <- active_shocks[[nm]]$var
    s_size   <- active_shocks[[nm]]$size
    mn_shock <- if (nm %in% names(shock_name_map)) shock_name_map[nm] else nm
    
    ordered   <- BVAR_ORDER[BVAR_ORDER %in% bvar_vars]
    plot_data <- shocked_irfs[[nm]] %>%
      dplyr::filter(shock == s_var) %>%
      mutate(response_mn = factor(mn(response), levels = mn(ordered)))
    
    p1 <- ggplot(plot_data, aes(x = horizon, y = median)) +
      geom_ribbon(aes(ymin = lower, ymax = upper),
                  fill = COL_RIBBON, alpha = 0.55, color = NA) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray60") +
      geom_line(color = COL_STRESS, linewidth = 1.1) +
      facet_wrap(~ response_mn, scales = "free_y", ncol = PLOT_NCOL) +
      scale_x_continuous(breaks = seq(0, IRF_HORIZON, 4), limits = c(0, IRF_HORIZON)) +
      labs(title = mn_shock,
           subtitle = sprintf("Шокын хэмжээ: %+.1f оноо", s_size),
           x = "Улирал", y = "Хариу үйлдэл") +
      theme_bvar()
    print(p1)
    
    npl_df <- shocked_irfs[[nm]] %>%
      dplyr::filter(shock == s_var, response == NPL_VAR) %>%
      mutate(response_mn = mn(response))
    
    peak_row <- npl_df %>%
      dplyr::filter(horizon >= 1) %>%
      slice_max(order_by = abs(median), n = 1)
    
    p2 <- ggplot(npl_df, aes(x = horizon, y = median)) +
      geom_ribbon(aes(ymin = lower, ymax = upper),
                  fill = COL_RIBBON, alpha = 0.55, color = NA) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray60") +
      geom_line(color = COL_STRESS, linewidth = 1.4) +
      geom_point(data = peak_row, color = COL_STRESS, size = 3) +
      geom_text(data = peak_row,
                aes(label = sprintf("Оргил: %+.3f п.п.\n(Q%d)", median, horizon)),
                hjust = -0.15, size = 3.8, color = COL_STRESS,
                family = "Times New Roman") +
      scale_x_continuous(breaks = seq(0, IRF_HORIZON, 4), limits = c(0, IRF_HORIZON)) +
      labs(title = paste0("ЧЗ-д үзүүлэх нөлөө — ", mn_shock),
           x = "Улирал", y = "п.п. өөрчлөлт") +
      theme_bvar()
    print(p2)
  }
}

plot_irf_stress(shocked_stress, active_stress, MN_SHOCK_NAMES)

# ==========================================================
# SENSITIVITY ANALYSIS — PMI SHOCK SIZE
# ==========================================================
PMI_SCENARIOS <- list(
  "Зөөлөн (-1.5)"   = -1.5,
  "Дунд (-3.0)"     = -3.0,
  "Хүнд (-4.5)"     = -4.5,
  "Маш хүнд (-6.0)" = -6.0
)

SCENARIO_COLORS <- c(
  "Зөөлөн (-1.5)"   = "#2166AC",
  "Дунд (-3.0)"     = "#1D7044",
  "Хүнд (-4.5)"     = "#E07B00",
  "Маш хүнд (-6.0)" = "#A50F15"
)

pmi_sd <- sd_map["PMI"]

sensitivity_results <- dplyr::bind_rows(lapply(
  names(PMI_SCENARIOS), function(scn) {
    s_size <- PMI_SCENARIOS[[scn]]
    scale  <- s_size / pmi_sd
    df_scaled <- irf_raw %>%
      dplyr::filter(shock == "PMI", response == NPL_VAR) %>%
      dplyr::mutate(median = median * scale,
                    lower  = lower  * scale,
                    upper  = upper  * scale,
                    scenario = scn)
    h0 <- data.frame(shock = "PMI", response = NPL_VAR, horizon = 0L,
                     lower = 0, median = 0, upper = 0, scenario = scn)
    dplyr::bind_rows(h0, df_scaled) %>% dplyr::arrange(horizon)
  }
))

sensitivity_results$scenario <- factor(sensitivity_results$scenario,
                                       levels = names(PMI_SCENARIOS))

ggplot(sensitivity_results %>% dplyr::filter(horizon <= IRF_HORIZON),
       aes(x = horizon, y = median, color = scenario, fill = scenario)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.12, color = NA) +
  geom_line(linewidth = 1.3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  scale_color_manual(values = SCENARIO_COLORS, name = "PMI цочрол") +
  scale_fill_manual(values  = SCENARIO_COLORS, name = "PMI цочрол") +
  scale_x_continuous(breaks = REPORT_HORIZONS) +
  labs(title = "Мэдрэмжийн шинжилгээ: PMI цочролын хэмжээний өөрчлөлт",
       x = "Улирал", y = "ЧЗ/Нийт зээлийн өөрчлөлт (п.п.)") +
  theme_bvar()

peak_sens <- sensitivity_results %>%
  dplyr::filter(horizon >= 1) %>%
  dplyr::group_by(scenario) %>%
  dplyr::slice_max(order_by = abs(median), n = 1) %>%
  dplyr::ungroup() %>%
  dplyr::transmute(
    Scenario     = scenario,
    Shock_size   = unlist(PMI_SCENARIOS)[as.character(scenario)],
    Peak_quarter = horizon,
    Peak_median  = round(median, 4),
    Peak_lower   = round(lower,  4),
    Peak_upper   = round(upper,  4)
  )

ggplot(peak_sens, aes(x = Scenario, y = Peak_median,
                      fill = Scenario, color = Scenario)) +
  geom_col(width = 0.55, alpha = 0.85) +
  geom_errorbar(aes(ymin = Peak_lower, ymax = Peak_upper),
                width = 0.2, linewidth = 0.7) +
  geom_text(aes(label = sprintf("Q%d\n%+.3f", Peak_quarter, Peak_median),
                y = ifelse(Peak_median >= 0,
                           Peak_upper + 0.02, Peak_lower - 0.02)),
            size = 3.5, family = "Times New Roman",
            vjust = ifelse(peak_sens$Peak_median >= 0, 0, 1)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  scale_fill_manual(values = SCENARIO_COLORS, guide = "none") +
  scale_color_manual(values = SCENARIO_COLORS, guide = "none") +
  labs(title = "PMI цочролын оргил нөлөө: мэдрэмжийн шинжилгээ",
       x = "", y = "ЧЗ/Нийт зээлийн оргил өөрчлөлт (п.п.)") +
  theme_bvar() +
  theme(legend.position = "none")

# ==========================================================
# FORECAST FAN CHART
# ==========================================================
fc  <- predict(bvar_model, horizon = FC_HORIZON)
Qfc <- fc$quants

fc_df <- expand.grid(horizon = 1:dim(Qfc)[2], variable = bvar_vars,
                     stringsAsFactors = FALSE)
fc_df$median <- NA_real_; fc_df$lower <- NA_real_; fc_df$upper <- NA_real_
idx <- 1
for (i in seq_along(bvar_vars)) for (h in seq_len(dim(Qfc)[2])) {
  fc_df$median[idx] <- Qfc[2, h, i]
  fc_df$lower[idx]  <- Qfc[1, h, i]
  fc_df$upper[idx]  <- Qfc[3, h, i]
  idx <- idx + 1
}

last_obs_fc <- bvar_data %>%
  dplyr::slice(n()) %>%
  tidyr::pivot_longer(everything(), names_to = "variable", values_to = "median") %>%
  dplyr::mutate(horizon = 0, lower = median, upper = median)

fc_df <- dplyr::bind_rows(last_obs_fc, fc_df)

ggplot(fc_df %>% mutate(variable_mn = mn(variable)),
       aes(x = horizon, y = median)) +
  geom_ribbon(aes(ymin = lower, ymax = upper),
              fill = COL_RIBBON, alpha = 0.50) +
  geom_line(color = COL_STRESS, linewidth = 1) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.5) +
  facet_wrap(~ variable_mn, scales = "free_y", ncol = PLOT_NCOL) +
  scale_x_continuous(breaks = seq(0, FC_HORIZON, 4), limits = c(0, FC_HORIZON)) +
  labs(title = "Загвар A — BVAR таамаглал (Гадаад)",
       x = "Улирал", y = NULL) +
  theme_bvar()

# ==========================================================
# OUTPUT TABLES
# ==========================================================
npl_table_stress <- dplyr::bind_rows(lapply(names(shocked_stress), function(nm) {
  s_var <- active_stress[[nm]]$var
  shocked_stress[[nm]] %>%
    dplyr::filter(shock == s_var, response == NPL_VAR, horizon %in% REPORT_HORIZONS) %>%
    dplyr::transmute(Shock = nm, Quarter = horizon,
                     Median_pp = round(median, 4),
                     Lower_pp  = round(lower, 4),
                     Upper_pp  = round(upper, 4))
}))
write.csv(npl_table_stress, CSV_PATH_STRESS, row.names = FALSE)

peak_stress <- dplyr::bind_rows(lapply(names(shocked_stress), function(nm) {
  s_var <- active_stress[[nm]]$var
  peak  <- shocked_stress[[nm]] %>%
    dplyr::filter(shock == s_var, response == NPL_VAR, horizon >= 1) %>%
    dplyr::slice_max(order_by = abs(median), n = 1)
  data.frame(Shock = nm, Variable = s_var,
             Shock_size   = active_stress[[nm]]$size,
             Peak_quarter = peak$horizon,
             Peak_median  = round(peak$median, 4),
             Peak_lower   = round(peak$lower,  4),
             Peak_upper   = round(peak$upper,  4))
}))
write.csv(peak_stress, CSV_PEAK, row.names = FALSE)

CSV_SENSITIVITY <- "C:/Users/baten/OneDrive/Desktop/VAR/ModelA_NPL_Sensitivity_Peak.csv"
write.csv(peak_sens, CSV_SENSITIVITY, row.names = FALSE)