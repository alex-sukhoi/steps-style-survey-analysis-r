# =============================================================================
# STEPS-style analysis of a complex household survey in R
# Design-based prevalence of NCD risk factors, age standardisation and
# comparison of two survey waves, using public NHANES data
# (2017-2018 vs August 2021-August 2023), adults aged 18-69.
#
# Author: Oleksii Sukhoi  |  https://github.com/alex-sukhoi
# The workflow mirrors a WHO STEPS report: Step 1 (interview) indicators use
# the interview weight, Step 2/3 (physical and biochemical measurements) use
# the examination weight; all estimates account for strata, PSUs and weights.
# =============================================================================

pkgs <- c("survey", "dplyr", "tidyr", "ggplot2", "haven", "nhanesA", "svglite")
new <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(new)) try(install.packages(new))
suppressPackageStartupMessages({
  library(survey); library(dplyr); library(tidyr); library(ggplot2)
})
options(survey.lonely.psu = "adjust")   # conservative handling of single-PSU strata

dir.create("data_raw", showWarnings = FALSE)
dir.create("output", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

# ---- 1. Data -----------------------------------------------------------------
# Each table is fetched with nhanesA; if that fails, it is downloaded directly
# from the CDC website. Downloaded .xpt files are cached in data_raw/ (not in git).
cycles <- tibble::tribble(
  ~suffix, ~year, ~wave,
  "J",     2017,  "2017-2018",
  "L",     2021,  "2021-2023"
)

get_tbl <- function(name, year) {
  cache <- file.path("data_raw", paste0(name, ".xpt"))
  if (!file.exists(cache)) {
    url <- sprintf("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/%d/DataFiles/%s.xpt", year, name)
    ok <- tryCatch({ download.file(url, cache, mode = "wb", quiet = TRUE); TRUE },
                   error = function(e) FALSE)
    if (!ok || file.size(cache) < 1000) {
      unlink(cache)
      d <- nhanesA::nhanes(name, translate = FALSE)
      haven::write_xpt(d, cache)
    }
  }
  as.data.frame(haven::read_xpt(cache))
}

pick <- function(d, vars) d[, intersect(c("SEQN", vars), names(d)), drop = FALSE]

load_cycle <- function(suffix, year, wave) {
  demo <- get_tbl(paste0("DEMO_", suffix), year)
  bmx  <- get_tbl(paste0("BMX_",  suffix), year)
  smq  <- get_tbl(paste0("SMQ_",  suffix), year)
  bpx  <- get_tbl(paste0("BPXO_", suffix), year)   # oscillometric BP in both cycles
  tch  <- get_tbl(paste0("TCHOL_", suffix), year)
  pick(demo, c("RIAGENDR", "RIDAGEYR", "SDMVPSU", "SDMVSTRA", "WTINT2YR", "WTMEC2YR")) |>
    left_join(pick(bmx, "BMXBMI"), by = "SEQN") |>
    left_join(pick(smq, c("SMQ020", "SMQ040")), by = "SEQN") |>
    left_join(pick(bpx, paste0(rep(c("BPXOSY", "BPXODI"), each = 3), 1:3)), by = "SEQN") |>
    left_join(pick(tch, "LBXTC"), by = "SEQN") |>
    mutate(wave = wave)
}

raw <- bind_rows(Map(load_cycle, cycles$suffix, cycles$year, cycles$wave))

# ---- 2. Indicators (STEPS-style definitions) --------------------------------
mean2 <- function(a, b, c) {                 # STEPS: mean of 2nd and 3rd reading
  m <- rowMeans(cbind(b, c), na.rm = TRUE)
  ifelse(is.nan(m), a, m)
}
d <- raw |>
  mutate(
    sex    = factor(RIAGENDR, 1:2, c("Men", "Women")),
    agegrp = cut(RIDAGEYR, c(17, 29, 44, 59, 69),
                 labels = c("18-29", "30-44", "45-59", "60-69")),
    in_age = RIDAGEYR >= 18 & RIDAGEYR <= 69,
    # Step 1: current smoking (smoked 100+ cigarettes in life and smokes now)
    smoker = case_when(SMQ020 == 2 ~ 0,
                       SMQ020 == 1 & SMQ040 %in% 1:2 ~ 1,
                       SMQ020 == 1 & SMQ040 == 3 ~ 0),
    # Step 2: BMI and blood pressure
    overweight = as.numeric(BMXBMI >= 25),
    obese      = as.numeric(BMXBMI >= 30),
    sbp = mean2(BPXOSY1, BPXOSY2, BPXOSY3),
    dbp = mean2(BPXODI1, BPXODI2, BPXODI3),
    raised_bp  = ifelse(is.na(sbp) | is.na(dbp), NA, as.numeric(sbp >= 140 | dbp >= 90)),
    # Step 3: raised total cholesterol (>= 5.0 mmol/L = 193 mg/dL)
    raised_chol = as.numeric(LBXTC * 0.02586 >= 5.0),
    # numeric stratum / PSU ids, unique across waves (survey needs numeric strata
    # for its single-PSU adjustment)
    stratum = as.integer(factor(paste(wave, SDMVSTRA))),
    psu     = as.integer(factor(paste(wave, SDMVSTRA, SDMVPSU)))
  )

indicators <- tibble::tribble(
  ~var,          ~label,                                    ~step,
  "smoker",      "Current tobacco smoking",                 "Step 1",
  "overweight",  "Overweight or obese (BMI >= 25)",         "Step 2",
  "obese",       "Obese (BMI >= 30)",                       "Step 2",
  "raised_bp",   "Raised BP (SBP >= 140 or DBP >= 90)",     "Step 2",
  "raised_chol", "Raised total cholesterol (>= 5.0 mmol/L)","Step 3"
)

# ---- 3. Survey designs --------------------------------------------------------
# Step 1 indicators: interview weight; Step 2/3: examination (MEC) weight.
des_int <- svydesign(ids = ~psu, strata = ~stratum, weights = ~WTINT2YR,
                     nest = TRUE, data = d)
des_mec <- svydesign(ids = ~psu, strata = ~stratum, weights = ~WTMEC2YR,
                     nest = TRUE, data = filter(d, WTMEC2YR > 0))
design_for <- function(step) {
  base <- if (step == "Step 1") des_int else des_mec
  subset(base, in_age)          # subset AFTER defining the design (correct SEs)
}

# ---- 4. Weighted prevalence with 95% CI ---------------------------------------
fmt_ci <- function(p, l, u) sprintf("%.1f (%.1f-%.1f)", 100 * p, 100 * l, 100 * u)

prev <- function(var, step, by) {
  des <- design_for(step)
  des <- subset(des, !is.na(get(var)))
  f <- as.formula(paste0("~", var))
  est <- svyby(f, by, des, svyciprop, vartype = "ci", method = "logit")
  n   <- svyby(f, by, des, unwtd.count)
  out <- as.data.frame(est)
  names(out)[names(out) == var] <- "p"
  out$n_unweighted <- as.data.frame(n)$counts
  out$indicator <- var
  out
}

by_sex <- bind_rows(lapply(seq_len(nrow(indicators)), function(i)
  bind_rows(
    prev(indicators$var[i], indicators$step[i], ~wave + sex),
    prev(indicators$var[i], indicators$step[i], ~wave) |> mutate(sex = "Both sexes")
  )))
by_sex <- by_sex |>
  left_join(indicators, by = c("indicator" = "var")) |>
  mutate(estimate = fmt_ci(p, ci_l, ci_u),
         sex = factor(sex, c("Men", "Women", "Both sexes")))

by_age <- bind_rows(lapply(seq_len(nrow(indicators)), function(i)
  prev(indicators$var[i], indicators$step[i], ~wave + agegrp))) |>
  left_join(indicators, by = c("indicator" = "var")) |>
  mutate(estimate = fmt_ci(p, ci_l, ci_u))

# ---- 5. Age standardisation (WHO World Standard Population, ages 18-69) --------
# WHO standard (per 100,000): 18-19 = 2/5 of 15-19 (8470) + 20-24 (8220) + 25-29 (7930) ...
who_std <- c(`18-29` = 0.4 * 8470 + 8220 + 7930,
             `30-44` = 7610 + 7150 + 6590,
             `45-59` = 6040 + 5370 + 4550,
             `60-69` = 3720 + 2960)

std_prev <- function(var, step) {
  des <- subset(design_for(step), !is.na(get(var)))
  sdes <- svystandardize(des, by = ~agegrp, over = ~wave + sex,
                         population = who_std, excluding.missing = ~agegrp)
  est <- as.data.frame(svyby(as.formula(paste0("~", var)), ~wave + sex, sdes, svymean))
  names(est)[3:4] <- c("p", "se")
  est |> mutate(indicator = var,
                ci_l = p - 1.96 * se, ci_u = p + 1.96 * se,
                age_std = fmt_ci(p, ci_l, ci_u))
}
std <- bind_rows(Map(std_prev, indicators$var, indicators$step)) |>
  left_join(indicators, by = c("indicator" = "var"))

# ---- 6. Comparison between waves ----------------------------------------------
# (a) crude difference in prevalence (percentage points) with design-based 95% CI
# (b) age-adjusted odds ratio from survey-weighted logistic regression
compare <- function(var, step, sx) {
  des <- subset(design_for(step), !is.na(get(var)))
  if (sx != "Both sexes") des <- subset(des, sex == sx)
  m <- svyby(as.formula(paste0("~", var)), ~wave, des, svymean, covmat = TRUE)
  dif <- svycontrast(m, c(-1, 1))
  fit <- svyglm(as.formula(paste0(var, " ~ wave + agegrp",
                                  if (sx == "Both sexes") " + sex" else "")),
                design = des, family = quasibinomial())
  co <- summary(fit)$coefficients["wave2021-2023", ]
  ci <- confint(fit)["wave2021-2023", ]
  tibble(indicator = var, sex = sx,
         diff_pp = 100 * coef(dif), diff_l = 100 * (coef(dif) - 1.96 * SE(dif)),
         diff_u = 100 * (coef(dif) + 1.96 * SE(dif)),
         or_age_adj = exp(co[["Estimate"]]), or_l = exp(ci[[1]]), or_u = exp(ci[[2]]),
         p_value = co[["Pr(>|t|)"]])
}
cmp <- bind_rows(lapply(seq_len(nrow(indicators)), function(i)
  bind_rows(lapply(c("Men", "Women", "Both sexes"), function(s)
    compare(indicators$var[i], indicators$step[i], s))))) |>
  left_join(indicators, by = c("indicator" = "var")) |>
  mutate(difference = sprintf("%+.1f (%+.1f to %+.1f)", diff_pp, diff_l, diff_u),
         odds_ratio = sprintf("%.2f (%.2f-%.2f)", or_age_adj, or_l, or_u),
         p = ifelse(p_value < 0.001, "<0.001", sprintf("%.3f", p_value)))

# ---- 7. Data completeness -----------------------------------------------------
# Missing % among the people eligible for each step: Step 1 among interviewed
# adults, Step 2/3 among examined adults (MEC weight > 0).
complete <- d |> filter(in_age) |>
  group_by(wave) |>
  summarise(adults_interviewed = n(),
            adults_examined = sum(WTMEC2YR > 0, na.rm = TRUE),
            pct_missing_smoker = round(100 * mean(is.na(smoker)), 1),
            across(c(overweight, raised_bp, raised_chol),
                   ~ round(100 * mean(is.na(.x[WTMEC2YR > 0])), 1),
                   .names = "pct_missing_{.col}_examined"))

# ---- 8. Save tables -------------------------------------------------------------
wide <- by_sex |>
  select(step, label, sex, wave, estimate) |>
  pivot_wider(names_from = wave, values_from = estimate) |>
  arrange(step, label, sex)
write.csv(wide, "output/table1_prevalence_by_sex.csv", row.names = FALSE)
write.csv(by_age |> select(step, label, wave, agegrp, n_unweighted, estimate) |>
            arrange(step, label, wave, agegrp),
          "output/table2_prevalence_by_age.csv", row.names = FALSE)
write.csv(std |> select(step, label, sex, wave, age_std) |>
            pivot_wider(names_from = wave, values_from = age_std),
          "output/table3_age_standardised.csv", row.names = FALSE)
write.csv(cmp |> select(step, label, sex, difference, odds_ratio, p),
          "output/table4_wave_comparison.csv", row.names = FALSE)
write.csv(complete, "output/table0_sample_and_missing.csv", row.names = FALSE)

# ---- 9. Figure -------------------------------------------------------------------
plt <- by_sex |> filter(sex != "Both sexes") |>
  mutate(label = factor(label, rev(indicators$label)))
g <- ggplot(plt, aes(x = 100 * p, y = label, colour = wave)) +
  geom_errorbar(aes(xmin = 100 * ci_l, xmax = 100 * ci_u), orientation = "y",
                width = 0.25, position = position_dodge(width = 0.55)) +
  geom_point(size = 2.2, position = position_dodge(width = 0.55)) +
  facet_wrap(~sex) +
  scale_colour_manual(values = c("2017-2018" = "#8C8C8C", "2021-2023" = "#1F4E79")) +
  labs(x = "Weighted prevalence, % (95% CI)", y = NULL, colour = "Survey wave",
       title = "NCD risk factors, adults aged 18-69",
       subtitle = "Design-based estimates (strata, PSUs, weights); NHANES public data",
       caption = "Step 1 indicators use interview weights; Step 2/3 use examination weights") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        plot.title.position = "plot")
ggsave("figures/prevalence_by_wave_sex.png", g, width = 9, height = 4.8, dpi = 150, bg = "white")
ggsave("figures/prevalence_by_wave_sex.svg", g, width = 9, height = 4.8, bg = "white")

writeLines(capture.output(sessionInfo()), "output/sessionInfo.txt")
message("Done. Tables in output/, figure in figures/.")
