library(dplyr)
library(readr)
library(sandwich)
library(lmtest)
library(tibble)

# 1. Load panel data and construct 2-year lags by country before filtering
panel <- read_csv("r_panel_general_art11.csv") %>%
  group_by(Country) %>%
  arrange(Year, .by_group = TRUE) %>%
  mutate(
    gen_CredShare_lag2   = lag(gen_CredShare, 2),
    art11_CredShare_lag2 = lag(art11_CredShare, 2)
  ) %>%
  ungroup()

# Filter to active country-years (1995 onward with at least one international TU complaint)
df_act <- panel %>%
  filter(Year >= 1995, tot_tu > 0)

# Robustness sample: multi-claim country-years (1995 onward, (ILO + ECtHR) > 1)
df_gt1 <- panel %>%
  filter(Year >= 1995, (ILO + ECtHR) > 1)

# Helper function to print each model cleanly with a header (hides year fixed effects)
show_model <- function(title, m) {
  cat("\n========================================\n", title, "\n========================================\n", sep = "")
  ct <- coeftest(m, vcov = vcovCL, cluster = ~Country)
  print(round(ct[!grepl("^factor\\(Year\\)", rownames(ct)), , drop = FALSE], 4))
  cat("N =", nobs(m))
  if (inherits(m, "lm") && !inherits(m, "glm")) {
    cat(" | Adj. R2 =", round(summary(m)$adj.r.squared, 4))
  }
  cat("\n")
}

# 2. Baseline OLS models (General and Article 11 execution credibility)
m1_gen_base <- lm(TU_ECtHR_Share ~ gen_CredShare_lag1 + factor(Year), data = df_act)
m2_gen_ctrl <- lm(TU_ECtHR_Share ~ gen_CredShare_lag1 + Polyarchy_lag1 + log_GDP_PC_lag1 + factor(Year), data = df_act)
m3_gen_lit  <- lm(TU_ECtHR_Share ~ gen_CredShare_lag1 + Polyarchy_lag1 + log_GDP_PC_lag1 + log1p_ecthr_lag1 + log1p_ilo_lag1 + factor(Year), data = df_act)

m1_art11_base <- lm(TU_ECtHR_Share ~ art11_CredShare_lag1 + factor(Year), data = df_act)
m2_art11_ctrl <- lm(TU_ECtHR_Share ~ art11_CredShare_lag1 + Polyarchy_lag1 + log_GDP_PC_lag1 + factor(Year), data = df_act)
m3_art11_lit  <- lm(TU_ECtHR_Share ~ art11_CredShare_lag1 + Polyarchy_lag1 + log_GDP_PC_lag1 + log1p_ecthr_lag1 + log1p_ilo_lag1 + factor(Year), data = df_act)

# 3. Robustness checks (2-year lag, excluding Turkey, fractional logit, union density, and ILO+ECtHR > 1)
r1_gen_lag2   <- lm(TU_ECtHR_Share ~ gen_CredShare_lag2 + Polyarchy_lag1 + log_GDP_PC_lag1 + factor(Year), data = df_act)
r2_gen_notr   <- lm(TU_ECtHR_Share ~ gen_CredShare_lag1 + Polyarchy_lag1 + log_GDP_PC_lag1 + factor(Year), data = filter(df_act, Country != "Turkey"))
r3_gen_flogit <- glm(TU_ECtHR_Share ~ gen_CredShare_lag1 + Polyarchy_lag1 + log_GDP_PC_lag1 + factor(Year), data = df_act, family = quasibinomial(link = "logit"))
r4_gen_ud     <- lm(TU_ECtHR_Share ~ gen_CredShare_lag1 + Polyarchy_lag1 + log_GDP_PC_lag1 + log1p_ecthr_lag1 + log1p_ilo_lag1 + UD_merged_lag1 + factor(Year), data = df_act)
r5_gen_gt1    <- lm(TU_ECtHR_Share ~ gen_CredShare_lag1 + Polyarchy_lag1 + log_GDP_PC_lag1 + log1p_ecthr_lag1 + log1p_ilo_lag1 + factor(Year), data = df_gt1)

r1_art11_lag2   <- lm(TU_ECtHR_Share ~ art11_CredShare_lag2 + Polyarchy_lag1 + log_GDP_PC_lag1 + factor(Year), data = df_act)
r2_art11_notr   <- lm(TU_ECtHR_Share ~ art11_CredShare_lag1 + Polyarchy_lag1 + log_GDP_PC_lag1 + factor(Year), data = filter(df_act, Country != "Turkey"))
r3_art11_flogit <- glm(TU_ECtHR_Share ~ art11_CredShare_lag1 + Polyarchy_lag1 + log_GDP_PC_lag1 + factor(Year), data = df_act, family = quasibinomial(link = "logit"))
r4_art11_ud     <- lm(TU_ECtHR_Share ~ art11_CredShare_lag1 + Polyarchy_lag1 + log_GDP_PC_lag1 + log1p_ecthr_lag1 + log1p_ilo_lag1 + UD_merged_lag1 + factor(Year), data = df_act)
r5_art11_gt1    <- lm(TU_ECtHR_Share ~ art11_CredShare_lag1 + Polyarchy_lag1 + log_GDP_PC_lag1 + log1p_ecthr_lag1 + log1p_ilo_lag1 + factor(Year), data = df_gt1)

# 4. Print baseline models
show_model("General (1): Baseline", m1_gen_base)
show_model("General (2): Controls", m2_gen_ctrl)
show_model("General (3): Caseload Controls", m3_gen_lit)

show_model("Art 11 (1): Baseline", m1_art11_base)
show_model("Art 11 (2): Controls", m2_art11_ctrl)
show_model("Art 11 (3): Caseload Controls", m3_art11_lit)

# 5. Print robustness models
show_model("Robustness General: Lag 2", r1_gen_lag2)
show_model("Robustness General: Exclude Turkey", r2_gen_notr)
show_model("Robustness General: Fractional Logit", r3_gen_flogit)
show_model("Robustness General: Union Density", r4_gen_ud)
show_model("Robustness General: ILO + ECtHR > 1", r5_gen_gt1)

show_model("Robustness Art 11: Lag 2", r1_art11_lag2)
show_model("Robustness Art 11: Exclude Turkey", r2_art11_notr)
show_model("Robustness Art 11: Fractional Logit", r3_art11_flogit)
show_model("Robustness Art 11: Union Density", r4_art11_ud)
show_model("Robustness Art 11: ILO + ECtHR > 1", r5_art11_gt1)

# 6. Country-level summary table (1995-2025)
df_95 <- subset(panel, Year >= 1995)

tablo <- aggregate(cbind(ECtHR, ILO, tot_tu) ~ Country, data = df_95, sum)
tablo <- tablo[order(-tablo$tot_tu, tablo$Country), ]

print(tablo, row.names = FALSE)
print(colSums(tablo[, c("ECtHR", "ILO", "tot_tu")]))



library(dplyr)
library(readr)
library(ggplot2)
library(tidyr)

df <- read_csv("r_panel_general_art11.csv") %>%
  filter(Year >= 1995)

# Figure A.3: General and Article-11-specific enforcement credibility over time
cred_yearly <- df %>%
  group_by(Year) %>%
  summarise(
    General      = mean(gen_CredShare, na.rm = TRUE),
    `Article 11` = mean(art11_CredShare, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  pivot_longer(cols = c(General, `Article 11`), names_to = "Series", values_to = "MeanCred")

p_a3 <- ggplot(cred_yearly, aes(x = Year, y = MeanCred, color = Series, linetype = Series, shape = Series)) +
  geom_line(linewidth = 1) +
  geom_point(size = 1.9) +
  scale_color_manual(values = c("General" = "#1f4e78", "Article 11" = "#d97706")) +
  scale_linetype_manual(values = c("General" = "solid", "Article 11" = "dashed")) +
  scale_shape_manual(values = c("General" = 16, "Article 11" = 15)) +
  scale_x_continuous(breaks = seq(1995, 2025, by = 5)) +
  ylim(0, 1.05) +
  labs(
    title = "Figure A.3: General and Article-11-Specific Enforcement Credibility Over Time",
    x = "Year",
    y = "Mean Credibility Share",
    color = NULL,
    linetype = NULL,
    shape = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top")

# Figure A.4: Mean ECtHR share of trade union claims over time (active country-years)
share_yearly <- df %>%
  filter(tot_tu > 0) %>%
  group_by(Year) %>%
  summarise(
    ecthr_share_mean = mean(TU_ECtHR_Share, na.rm = TRUE),
    .groups = "drop"
  )

p_a4 <- ggplot(share_yearly, aes(x = Year, y = ecthr_share_mean)) +
  geom_line(color = "#1f4e78", linewidth = 1) +
  geom_point(color = "#1f4e78", size = 1.9) +
  scale_x_continuous(breaks = seq(1995, 2025, by = 5)) +
  ylim(0, 1.05) +
  labs(
    title = "Figure A.4: Mean ECtHR Share of Trade Union Claims Over Time",
    x = "Year",
    y = "Mean ECtHR Share (TU_ECtHR_Share)"
  ) +
  theme_minimal(base_size = 12)

print(p_a3)
print(p_a4)

ggsave("Figure_A3_Credibility.png", p_a3, width = 8.5, height = 4.8, dpi = 300)
ggsave("Figure_A4_ECtHR_Share.png", p_a4, width = 8.5, height = 4.8, dpi = 300)




# 7 Sample construction and missing observations

library(dplyr)
library(tidyr)
library(tibble)

df_95 <- panel %>%
  filter(Year >= 1995)

df_act <- panel %>%
  filter(Year >= 1995, tot_tu > 0)

model_variables <- list(
  
  "H1: General enforcement (baseline)" = c(
    "TU_ECtHR_Share",
    "gen_CredShare_lag1"
  ),
  
  "H1: General enforcement (controls)" = c(
    "TU_ECtHR_Share",
    "gen_CredShare_lag1",
    "Polyarchy_lag1",
    "log_GDP_PC_lag1"
  ),
  
  "H1: General enforcement (caseload controls)" = c(
    "TU_ECtHR_Share",
    "gen_CredShare_lag1",
    "Polyarchy_lag1",
    "log_GDP_PC_lag1",
    "log1p_ecthr_lag1",
    "log1p_ilo_lag1"
  ),
  
  "H2: Article 11 enforcement (baseline)" = c(
    "TU_ECtHR_Share",
    "art11_CredShare_lag1"
  ),
  
  "H2: Article 11 enforcement (controls)" = c(
    "TU_ECtHR_Share",
    "art11_CredShare_lag1",
    "Polyarchy_lag1",
    "log_GDP_PC_lag1"
  ),
  
  "H2: Article 11 enforcement (caseload controls)" = c(
    "TU_ECtHR_Share",
    "art11_CredShare_lag1",
    "Polyarchy_lag1",
    "log_GDP_PC_lag1",
    "log1p_ecthr_lag1",
    "log1p_ilo_lag1"
  )
)

sample_table <- bind_rows(
  lapply(names(model_variables), function(model_name) {
    
    vars <- model_variables[[model_name]]
    
    complete_sample <- df_act %>%
      filter(if_all(all_of(vars), ~ !is.na(.x)))
    
    tibble(
      Model = model_name,
      Observations = nrow(complete_sample),
      Countries = n_distinct(complete_sample$Country),
      Excluded = nrow(df_act) - nrow(complete_sample)
    )
  })
)

initial_samples <- tibble(
  Model = c(
    "Full panel (1995???2025)",
    "Active country-years (at least one claim)"
  ),
  Observations = c(
    nrow(df_95),
    nrow(df_act)
  ),
  Countries = c(
    n_distinct(df_95$Country),
    n_distinct(df_act$Country)
  ),
  Excluded = c(
    NA_integer_,
    nrow(df_95) - nrow(df_act)
  )
)

sample_table <- bind_rows(initial_samples, sample_table)

print(sample_table, n = Inf)

write.csv(
  sample_table,
  "sample_construction_table.csv",
  row.names = FALSE
)


variables_to_check <- unique(unlist(model_variables))

missingness_table <- tibble(
  Variable = variables_to_check,
  Missing = sapply(
    variables_to_check,
    function(x) sum(is.na(df_act[[x]]))
  ),
  Total = nrow(df_act)
) %>%
  mutate(
    Non_missing = Total - Missing,
    Missing_percent = round(100 * Missing / Total, 2)
  ) %>%
  select(
    Variable,
    Total,
    Missing,
    Non_missing,
    Missing_percent
  )

print(missingness_table, n = Inf)

write.csv(
  missingness_table,
  "missingness_by_variable.csv",
  row.names = FALSE
)


