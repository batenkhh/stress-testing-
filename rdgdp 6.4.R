# ==========================================================
# BVAR MODEL B — DOMESTIC SHOCKS (STRESS SCENARIO)
# RGDPG + INF + UNEM + RATELOAN + L_LOAN + L_FXUS → NPL_LOAN
# ==========================================================

# ---- Control panel ----
DATA_FILE       <- "C:/Users/baten/OneDrive/Desktop/VAR/VAR uneleh data.xlsx"
DATA_SHEET      <- "BVAR uneleh data"
CSV_PATH_STRESS <- "C:/Users/baten/OneDrive/Desktop/VAR/ModelB_NPL_table_Stress.csv"
CSV_PEAK        <- "C:/Users/baten/OneDrive/Desktop/VAR/ModelB_NPL_Peak_Stress.csv"

BVAR_ORDER <- c("rgdpg", "inf", "sa_unem", "rateloan",
                "l_loan", "l_fxus", "NPL_LOAN")

SHOCKS_STRESS <- list(
  rgdp = list(var = "rgdpg",   size = -7.0),
  inf  = list(var = "inf",     size = 11.9),
  unem = list(var = "sa_unem", size =  4.8),
  fxus = list(var = "l_fxus",  size =  0.133)
)

NPL_VAR        <- "NPL_LOAN"
NPL_FOCUS_VARS <- c(NPL_VAR)

BVAR_LAGS   <- 2
BVAR_DRAWS  <- 50000
BVAR_BURN   <- 5000
IRF_HORIZON <- 20
FC_HORIZON  <- 20

PRIOR_LAMBDA <- 0.116
PRIOR_ALPHA  <- 1
PRIOR_PSI    <- 0.50

PLOT_NCOL       <- 4
PLOT_BASE_SIZE  <- 16
REPORT_HORIZONS <- c(1, 2, 4, 6, 8, 10, 12, 16, 20)

COL_STRESS <- "#A50F15"
COL_RIBBON <- "#F4CCCC"
FX_SMOOTH_K <- 3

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

for (bad in c("NPL/LOAN", "NPL/loan", "NPL/Loan")) {
  if (bad %in% names(df)) names(df)[names(df) == bad] <- "NPL_LOAN"
}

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

df <- df %>%
  mutate(
    sa_unem = sa_adjust(unem),
    sa_fdi  = sa_adjust(`fdi-gdp`)
  )

# ---- Labels & theme ----
MN_LABELS <- c(
  "rgdpg"    = "Бодит ДНБ өсөлт (%)",
  "inf"      = "Инфляц (%)",
  "sa_unem"  = "Ажилгүйдэл (%)",
  "rateloan" = "Зээлийн хүү (%)",
  "l_fxus"   = "Ам.доллар ханш (лог)",
  "l_loan"   = "Нийт зээл (лог)",
  "NPL_LOAN" = "ЧЗ/Нийт зээл (%)"
)

MN_SHOCK_NAMES <- c(
  rgdp = "Бодит ДНБ өсөлт",
  inf  = "Инфляц",
  unem = "Ажилгүйдэл",
  fxus = "Валютын ханш (14% элэгдэл)"
)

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

# ---- Shock scaling with FX cliff fix ----
smooth_irf_col <- function(x, k) {
  if (k <= 1 || length(x) < k) return(x)
  as.numeric(zoo::rollmedian(x, k = k, fill = "extend", align = "center"))
}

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
    
    if (nm == "fxus" && FX_SMOOTH_K > 1) {
      df_scaled <- df_scaled %>%
        dplyr::group_by(response) %>%
        dplyr::arrange(horizon, .by_group = TRUE) %>%
        dplyr::mutate(
          median = smooth_irf_col(median, FX_SMOOTH_K),
          lower  = smooth_irf_col(lower,  FX_SMOOTH_K),
          upper  = smooth_irf_col(upper,  FX_SMOOTH_K)
        ) %>% dplyr::ungroup()
    }
    
    h0_rows <- do.call(rbind, lapply(bvar_vars, function(resp) {
      if (resp == s_var) {
        if (nm == "fxus") {
          h1 <- df_scaled %>% dplyr::filter(response == s_var, horizon == 1)
          data.frame(shock = s_var, response = resp, horizon = 0L,
                     lower = h1$lower[1], median = h1$median[1], upper = h1$upper[1])
        } else {
          data.frame(shock = s_var, response = resp, horizon = 0L,
                     lower = s_size, median = s_size, upper = s_size)
        }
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
# SENSITIVITY ANALYSIS — SIMULTANEOUS SHOCKS
# ==========================================================
SENSITIVITY_SCENARIOS <- list(
  "Зөөлөн (0.5x)"   = 0.50,
  "Суурь (1.0x)"    = 1.00,
  "Хүнд (1.5x)"     = 1.50,
  "Маш хүнд (2.0x)" = 2.00
)

SCENARIO_COLORS <- c(
  "Зөөлөн (0.5x)"   = "#2166AC",
  "Суурь (1.0x)"    = "#1D7044",
  "Хүнд (1.5x)"     = "#E07B00",
  "Маш хүнд (2.0x)" = "#A50F15"
)

build_joint_irf <- function(shock_list, label = "Joint") {
  active <- Filter(function(s) s$size != 0, shock_list)
  scaled_list <- lapply(names(active), function(nm) {
    s_var <- active[[nm]]$var
    if (!s_var %in% bvar_vars) return(NULL)
    scale <- active[[nm]]$size / sd_map[s_var]
    df_s <- irf_raw %>%
      dplyr::filter(shock == s_var) %>%
      dplyr::mutate(median = median * scale,
                    lower  = lower  * scale,
                    upper  = upper  * scale)
    if (nm == "fxus" && FX_SMOOTH_K > 1) {
      df_s <- df_s %>%
        dplyr::group_by(response) %>%
        dplyr::arrange(horizon, .by_group = TRUE) %>%
        dplyr::mutate(
          median = smooth_irf_col(median, FX_SMOOTH_K),
          lower  = smooth_irf_col(lower,  FX_SMOOTH_K),
          upper  = smooth_irf_col(upper,  FX_SMOOTH_K)
        ) %>% dplyr::ungroup()
    }
    df_s
  })
  
  joint <- dplyr::bind_rows(Filter(Negate(is.null), scaled_list)) %>%
    dplyr::group_by(response, horizon) %>%
    dplyr::summarise(median = sum(median), lower = sum(lower), upper = sum(upper),
                     .groups = "drop") %>%
    dplyr::mutate(scenario = label) %>%
    dplyr::arrange(response, horizon)
  
  h1_vals <- joint %>%
    dplyr::filter(horizon == 1) %>%
    dplyr::transmute(response, horizon = 0L, median, lower, upper, scenario = label)
  
  missing_resp <- setdiff(bvar_vars, h1_vals$response)
  if (length(missing_resp) > 0) {
    h1_vals <- dplyr::bind_rows(h1_vals,
                                data.frame(response = missing_resp, horizon = 0L,
                                           median = 0, lower = 0, upper = 0, scenario = label))
  }
  
  dplyr::bind_rows(h1_vals, joint) %>% dplyr::arrange(response, horizon)
}

sensitivity_results <- dplyr::bind_rows(lapply(
  names(SENSITIVITY_SCENARIOS), function(scn) {
    mult <- SENSITIVITY_SCENARIOS[[scn]]
    scaled_shocks <- lapply(SHOCKS_STRESS, function(s) list(var = s$var, size = s$size * mult))
    build_joint_irf(scaled_shocks, label = scn)
  }
))
sensitivity_results$scenario <- factor(sensitivity_results$scenario,
                                       levels = names(SENSITIVITY_SCENARIOS))

# ---- Plot: joint NPL response by scenario ----
npl_sensitivity <- sensitivity_results %>%
  dplyr::filter(response == NPL_VAR, horizon <= IRF_HORIZON)

ggplot(npl_sensitivity, aes(x = horizon, y = median,
                            color = scenario, fill = scenario)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.12, color = NA) +
  geom_line(linewidth = 1.3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  scale_color_manual(values = SCENARIO_COLORS, name = "Хувилбар") +
  scale_fill_manual(values  = SCENARIO_COLORS, name = "Хувилбар") +
  scale_x_continuous(breaks = REPORT_HORIZONS) +
  labs(title = "Мэдрэмжийн шинжилгээ: бүх цочрол нэгэн зэрэг",
       x = "Улирал", y = "ЧЗ/Нийт зээлийн өөрчлөлт") +
  theme_bvar()

# ---- Joint IRF all variables (baseline) ----
joint_baseline <- sensitivity_results %>%
  dplyr::filter(scenario == "Суурь (1.0x)", horizon <= IRF_HORIZON) %>%
  dplyr::mutate(response_mn = factor(mn(response),
                                     levels = mn(BVAR_ORDER[BVAR_ORDER %in% bvar_vars])))

ggplot(joint_baseline, aes(x = horizon, y = median)) +
  geom_ribbon(aes(ymin = lower, ymax = upper),
              fill = COL_RIBBON, alpha = 0.55, color = NA) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray60") +
  geom_line(color = COL_STRESS, linewidth = 1.1) +
  facet_wrap(~ response_mn, scales = "free_y", ncol = PLOT_NCOL) +
  scale_x_continuous(breaks = seq(0, IRF_HORIZON, 4), limits = c(0, IRF_HORIZON)) +
  labs(title = "Олон сөрөг сценарын хариу үйлдэл",
       x = "Улирал", y = "Хариу үйлдэл") +
  theme_bvar()

# ---- Peak NPL stock change (% of baseline NPL) ----
df_sorted <- df %>% dplyr::arrange(date)
last_obs  <- df_sorted %>% dplyr::filter(!is.na(npl), !is.na(loan)) %>% dplyr::slice_tail(n = 1)
loan_0  <- last_obs$loan
npl_0   <- last_obs$npl
ratio_0 <- (npl_0 / loan_0) * 100

npl_ratio_path <- sensitivity_results %>%
  dplyr::filter(response == NPL_VAR) %>%
  dplyr::select(scenario, horizon,
                d_ratio = median, d_ratio_lo = lower, d_ratio_hi = upper)

loan_path <- sensitivity_results %>%
  dplyr::filter(response == "l_loan") %>%
  dplyr::select(scenario, horizon,
                d_lloan = median, d_lloan_lo = lower, d_lloan_hi = upper)

npl_stock <- npl_ratio_path %>%
  dplyr::inner_join(loan_path, by = c("scenario", "horizon")) %>%
  dplyr::mutate(
    loan_h   = loan_0 * exp(d_lloan),
    ratio_h  = ratio_0 + d_ratio,
    npl_h    = loan_h * ratio_h / 100,
    d_npl    = npl_h - npl_0,
    loan_lo  = loan_0 * exp(d_lloan_lo),
    loan_hi  = loan_0 * exp(d_lloan_hi),
    ratio_lo = ratio_0 + d_ratio_lo,
    ratio_hi = ratio_0 + d_ratio_hi,
    d_npl_lo = loan_lo * ratio_lo / 100 - npl_0,
    d_npl_hi = loan_hi * ratio_hi / 100 - npl_0,
    pct_npl    = (d_npl    / npl_0) * 100,
    pct_npl_lo = (d_npl_lo / npl_0) * 100,
    pct_npl_hi = (d_npl_hi / npl_0) * 100
  )

peak_npl_pct <- npl_stock %>%
  dplyr::filter(horizon >= 1) %>%
  dplyr::group_by(scenario) %>%
  dplyr::slice_max(order_by = abs(pct_npl), n = 1) %>%
  dplyr::ungroup() %>%
  dplyr::transmute(
    Scenario     = scenario,
    Peak_quarter = horizon,
    NPL_peak     = round(npl_h, 2),
    Pct_change   = round(pct_npl, 2),
    Pct_lower    = round(pct_npl_lo, 2),
    Pct_upper    = round(pct_npl_hi, 2)
  )

ggplot(peak_npl_pct, aes(x = Scenario, y = Pct_change,
                         fill = Scenario, color = Scenario)) +
  geom_col(width = 0.55, alpha = 0.85) +
  geom_errorbar(aes(ymin = Pct_lower, ymax = Pct_upper), width = 0.2, linewidth = 0.7) +
  geom_text(aes(label = sprintf("Q%d\n%+.1f%%", Peak_quarter, Pct_change),
                y = ifelse(Pct_change >= 0,
                           Pct_upper + max(abs(Pct_upper)) * 0.04,
                           Pct_lower - max(abs(Pct_lower)) * 0.04)),
            size = 3.8, family = "Times New Roman") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  scale_fill_manual(values = SCENARIO_COLORS, guide = "none") +
  scale_color_manual(values = SCENARIO_COLORS, guide = "none") +
  scale_y_continuous(labels = label_number(accuracy = 1, suffix = "%")) +
  labs(title = "Мэдрэмжийн шинжилгээ",
       subtitle = sprintf("λ=%.2f", PRIOR_LAMBDA),
       x = "", y = "ЧЗ-ийн өөрчлөлт (%)") +
  theme_bvar() +
  theme(legend.position = "none")

# ==========================================================
# INDIVIDUAL SHOCK IRF PLOTS
# ==========================================================
plot_irf_stress <- function(shocked_irfs, active_shocks, shock_name_map) {
  for (nm in names(shocked_irfs)) {
    s_var    <- active_shocks[[nm]]$var
    mn_shock <- if (nm %in% names(shock_name_map)) shock_name_map[nm] else nm
    
    ordered   <- BVAR_ORDER[BVAR_ORDER %in% bvar_vars]
    plot_data <- shocked_irfs[[nm]] %>%
      dplyr::filter(shock == s_var) %>%
      mutate(response_mn = factor(mn(response), levels = mn(ordered)))
    
    p <- ggplot(plot_data, aes(x = horizon, y = median)) +
      geom_ribbon(aes(ymin = lower, ymax = upper),
                  fill = COL_RIBBON, alpha = 0.55, color = NA) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray60") +
      geom_line(color = COL_STRESS, linewidth = 1.1) +
      facet_wrap(~ response_mn, scales = "free_y", ncol = PLOT_NCOL) +
      scale_x_continuous(breaks = seq(0, IRF_HORIZON, 4), limits = c(0, IRF_HORIZON)) +
      labs(title = mn_shock, x = "Улирал", y = "Хариу үйлдэл") +
      theme_bvar()
    print(p)
  }
}

plot_irf_stress(shocked_stress, active_stress, MN_SHOCK_NAMES)

# ==========================================================
# COMBINED NPL OVERLAY & FORECAST FAN CHART
# ==========================================================
npl_stress_all <- dplyr::bind_rows(lapply(names(shocked_stress), function(nm) {
  s_var <- active_stress[[nm]]$var
  shocked_stress[[nm]] %>%
    dplyr::filter(shock == s_var, response == NPL_VAR) %>%
    dplyr::mutate(Shock = nm)
}))

shock_colors <- c(rgdp = "#A50F15", inf = "#E07B00",
                  unem = "#1D7044", fxus = "#2166AC")
shock_labels <- c(
  rgdp = sprintf("ДНБ өсөлт %+.1f", SHOCKS_STRESS$rgdp$size),
  inf  = sprintf("Инфляц %+.1f", SHOCKS_STRESS$inf$size),
  unem = sprintf("Ажилгүйдэл %+.1f", SHOCKS_STRESS$unem$size),
  fxus = sprintf("Валютын ханш +%.0f%%", (exp(SHOCKS_STRESS$fxus$size) - 1) * 100)
)

ggplot(npl_stress_all %>% dplyr::filter(horizon <= IRF_HORIZON),
       aes(x = horizon, y = median, color = Shock, fill = Shock)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.10, color = NA) +
  geom_line(linewidth = 1.2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  scale_color_manual(values = shock_colors, labels = shock_labels, name = "Цочрол") +
  scale_fill_manual(values  = shock_colors, labels = shock_labels, name = "Цочрол") +
  scale_x_continuous(breaks = REPORT_HORIZONS) +
  labs(title = "ЧЗ/Нийт зээлд үзүүлэх нөлөө",
       x = "Улирал", y = "ЧЗ/Нийт зээлийн өөрчлөлт") +
  theme_bvar()

# ---- Forecast fan ----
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
  labs(title = "BVAR таамаглал", x = "Улирал", y = NULL) +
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
                     Upper_pp  = round(upper, 4),
                     Significant = ifelse((Lower_pp > 0 & Upper_pp > 0) |
                                            (Lower_pp < 0 & Upper_pp < 0), "YES", "NO"))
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