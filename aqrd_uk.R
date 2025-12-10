##### AQRD Final Project Fall 2025, Justin Greenman and Victor Wu #####

library(gt)
library(tidyverse)
library(dplyr)
library(lubridate)
library(fixest)      # for DiD regressions
library(tidysynth)   # for synthetic control
library(modelsummary)

#### 1. Load and Clean Data ####

dat_hansard_raw <- read_csv("data/hansardvotes.csv")

## Clean raw data, group different party labels under cleaner party families
dat_hansard <- dat_hansard_raw |>
  mutate(
    date = mdy(date),                 
    year = year(date),
    vote_id = paste0(year, "_", division_id),  # unique division-year identifier
    party_fam = case_when(
      # CONSERVATIVE FAMILY
      mp_party %in% c("Conservative", "Unionist", 
                      "Liberal Unionist", "Coalition Unionist") ~ "Conservative",
      # LLOYD GEORGE / COALITION LIBERAL FAMILY
      mp_party %in% c("Coalition Liberal", "National Liberal") ~ "National Liberal",
      # LABOUR FAMILY
      # Note: Combining Liberal-Labour to Labour since early on Labour ran
      # in cooperation with Liberal
      mp_party %in% c("Labour", "Liberal-Labour") ~ "Labour",
      # IRISH NATIONALIST PARTIES
      mp_party %in% c("Irish Parliamentary Party", "IPP",
                      "All-for-Ireland League", "Sinn Fein") ~ "Irish Nationalist",
      mp_party %in% c("Independent Conservative", 
                      "Independent Unionist") ~ "Independent Conservative",
      # OTHER; includes Liberal (non-Coalition), i.e. Asquith faction
      TRUE ~ mp_party
      )
    ) |>
  filter(side %in% c("Aye", "No"),    # drop tellers/other codes if present
         !is.na(mp_last_name))        # drop rows with no MP    

## party line defined as modal side within a given vote and party
party_line <- dat_hansard |>
  group_by(vote_id, party_fam) |>
  summarize(
    party_position = names(which.max(table(side))),  # modal vote
    .groups = "drop"
  )

dat_hansard_final <- dat_hansard |>
  left_join(party_line, by = c("vote_id", "party_fam")) |>
  mutate(
    loyal = ifelse(side == party_position, 1L, 0L),
    cons_mp = party_fam == "Conservative"
  )

#### 2. Create Panel ####

## Filter for Conservative MPs, then aggregate to constituency-year
panel_const_year <- dat_hansard_final |>
  filter(cons_mp) |>
  group_by(mp_constituency, year) |>
  summarize(
    loyalty_rate    = mean(loyal, na.rm = TRUE),    # outcome
    votes_n          = n(),                         # number of MP votes
    .groups = "drop"
  )

# NOTE: Oxford and Cambridge are only uni constituencies which exist for whole
# period (1910-1924) and have multiple members. London and QUB existed whole
# whole period but only had 1 member, Wales and Combined Unis created in 1918,
# Dublin drops out in 1922 due to Irish independence. So we focus only on Oxford 
# and Cambridge, which had Conservative MPs the entire period.

university_consts <- c(
  "Oxford University",
  "Cambridge University",
  "London University",
  "University of Wales",
  "Dublin University",
  "Combined English Universities",
  "Combined Scottish Universities",
  "Queen’s University of Belfast"
)

ox_camb <- c("Oxford University", "Cambridge University")

## Creating final panel (restricted to Conservative constituency-years)
# treated: Oxford, Cambridge (had Conservative MPs throughout the whole period)
# control: all non-uni constituencies that had Conservative MP in a given year
panel_final <- panel_const_year |>
  filter(
    year >= 1910, year <= 1924,
    !mp_constituency %in% university_consts | mp_constituency %in% ox_camb
  ) |>
  mutate(
    treated   = ifelse(mp_constituency %in% ox_camb, 1L, 0L),
    # STV first used Dec 1918 -> treat 1919+ as post-treatment period
    post_stv  = ifelse(year > 1918, 1L, 0L), # 1 = post-STV period
    oxford    = ifelse(mp_constituency == "Oxford University", 1L, 0L),
    cambridge = ifelse(mp_constituency == "Cambridge University", 1L, 0L)
  )

# Quick check of treated vs post
table(panel_final$treated, panel_final$post_stv)

#### 3. Summary Statistics ####

summary_table <- panel_final |>
  group_by(treated, post_stv) |>
  summarize(
    loyalty_mean = mean(loyalty_rate, na.rm = TRUE),
    loyalty_sd   = sd(loyalty_rate, na.rm = TRUE),
    votes_mean   = mean(votes_n, na.rm = TRUE),
    votes_sd     = sd(votes_n, na.rm = TRUE),
    n_obs        = n(),
    .groups      = "drop"
  ) |>
  mutate(
    treated  = ifelse(treated == 1,
                      "Oxford & Cambridge",
                      "Control"),
    post_stv = ifelse(post_stv == 1,
                      "Post-STV",
                      "Pre-STV")
  )

summary_table |>
  gt() |>
  tab_header(
    title = "Summary Statistics"
  ) |>
  cols_label(
    treated      = "Group",
    post_stv     = "Period",
    loyalty_mean = "Mean Loyalty",
    loyalty_sd   = "SD Loyalty",
    votes_mean   = "Mean Yearly Votes",
    votes_sd     = "SD Yearly Votes",
    n_obs        = "N Constituency-Years"
  ) |>
  fmt_number(
    columns = c(loyalty_mean, loyalty_sd, votes_mean, votes_sd),
    decimals = 2
  )

#### 4. Main DiD Analysis ####

## DiD pooled treatment effects
did_pooled <- feols(
  loyalty_rate ~ treated * post_stv | mp_constituency + year,
  data    = panel_final,
  weights = ~ votes_n,
  cluster = "mp_constituency"
)

summary(did_pooled)

# DiD separate effects for Oxford and Cambridge
did_sep <- feols(
  loyalty_rate ~ oxford * post_stv + cambridge * post_stv |
    mp_constituency + year,
  data    = panel_final,
  weights = ~ votes_n,
  cluster = "mp_constituency"
)

summary(did_sep)

## Regression table (only 1 control specification); use the combined one for paper
modelsummary(
  list("Pooled DiD" = did_pooled,
       "Oxford & Cambridge DiD" = did_sep),
  stars = TRUE,
  coef_map = c(
    "treated:post_stv"    = "Post-STV (Ox + Cam)",    # pooled DiD
    "oxford:post_stv"     = "Oxford × Post-STV",      # separate DiD
    "post_stv:cambridge"  = "Cambridge × Post-STV"    # separate DiD
  ),
  gof_omit = "IC|Log|Adj|Pseudo",
  title = "Difference-in-Differences Estimate of STV Adoption on Conservative Party Loyalty"
)

#### 5. Robustness Checks ####

### Limit control to only non-uni constituencies which were always Conservative

## Filter for always Conservative, non-uni constituencies, 1910-1924
always_cons_controls <- panel_const_year |>
  filter(year >= 1910, year <= 1924) |>
  filter(!mp_constituency %in% university_consts) |>
  group_by(mp_constituency) |>
  summarize(
    n_years_con  = n_distinct(year),
    .groups      = "drop"
  ) |>
  # must be observed Conservative all 15 years
  filter(n_years_con == 15) |>
  pull(mp_constituency)

# check how many constituencies are always Conservative for whole period
length(always_cons_controls)

## Build robustness panel: Ox/Cam + always-Conservative controls
panel_robust <- panel_const_year |>
  filter(
    year >= 1910, year <= 1924,
    mp_constituency %in% c(ox_camb, always_cons_controls)
  ) |>
  mutate(
    treated   = ifelse(mp_constituency %in% ox_camb, 1L, 0L),
    post_stv  = ifelse(year > 1918, 1L, 0L), # 1919 on as treated period
    oxford    = ifelse(mp_constituency == "Oxford University", 1L, 0L),
    cambridge = ifelse(mp_constituency == "Cambridge University", 1L, 0L)
  )

## DiD on robustness sample: pooled effect
did_pooled_robust <- feols(
  loyalty_rate ~ treated * post_stv | mp_constituency + year,
  data    = panel_robust,
  weights = ~ votes_n,
  cluster = "mp_constituency"
)

summary(did_pooled_robust)

## DiD on robustness sample: separate Oxford & Cambridge effects

did_sep_robust <- feols(
  loyalty_rate ~ oxford * post_stv + cambridge * post_stv |
    mp_constituency + year,
  data    = panel_robust,
  weights = ~ votes_n,
  cluster = "mp_constituency"
)

summary(did_sep_robust)

## Combined Regression Table Original vs Robustness Checks
custom_gof <- tribble(
  ~raw,                 ~clean,                        ~fmt,
  "nobs",                "Observations",                 0,
  "r.squared",           "R²",                           3,
  "FE: mp_constituency", "Constituency FE",              0,
  "FE: year",            "Year FE",                      0,
)

modelsummary(
  list(
    "Pooled DiD (all Con controls)"     = did_pooled,
    "Pooled DiD (always Con controls)" = did_pooled_robust,
    "Ox/Cam DiD (all Con controls)"    = did_sep,
    "Ox/Cam DiD (always Con controls)" = did_sep_robust
  ),
  stars    = TRUE,
  coef_map = c(
    "treated:post_stv"    = "STV (Oxford + Cambridge)",    # pooled DiD
    "oxford:post_stv"     = "STV (Oxford)",      # separate DiD
    "post_stv:cambridge"  = "STV (Cambridge)"    # separate DiD
  ),
  gof_map = custom_gof,
  title    = "Difference-in-difference estimates of the impact of STV adoption on 
              party loyalty in Oxford and Cambridge university constituencies, 
              using two specifications of the control groups and fixed effects 
              for constituency and year. Standard errors clustered by constituency."
)

### Event-Study specification to check Parallel Trends assumption

## Event-Study with all non-uni Conservatives as control
panel_es <- panel_final |>
  mutate(
    rel_year = year - 1919L
  )

panel_es <- panel_es |>
  filter(rel_year >= -9, rel_year <= 5)

did_es <- feols(
  loyalty_rate ~ i(rel_year, treated, ref = -1) | 
    mp_constituency + year,
  data    = panel_es,
  weights = ~ votes_n,
  cluster = "mp_constituency"
)

iplot(
  did_es,
  main = "Event Study (All Non-University Conservative Control)",
  xlab = "Years relative to first STV election (1919 = 0)",
  ylab = "Loyalty Rate Difference of Treated and Control"
)
abline(h = 0, lty = 2)

## Event-Study with non-uni always Conservative as control
panel_es_robust <- panel_robust |>
  mutate(rel_year = year - 1919L) |>
  filter(rel_year >= -9, rel_year <= 5)

did_es_robust <- feols(
  loyalty_rate ~ i(rel_year, treated, ref = -1) |
    mp_constituency + year,
  data    = panel_es_robust,
  weights = ~ votes_n,
  cluster = "mp_constituency"
)

iplot(
  did_es_robust,
  main = "Event Study (Always-Conservative Control)",
  xlab = "Years relative to first STV election (1919 = 0)",
  ylab = "Loyalty Rate Difference of Treated and Control"
)
abline(h = 0, lty = 2)

#### 6. Visualizations ####

# Oxford & Cambridge vs all Conservative non-university constituencies
plot_all_controls <- panel_final |>
  mutate(
    group = case_when(
      mp_constituency == "Oxford University"    ~ "Oxford",
      mp_constituency == "Cambridge University" ~ "Cambridge",
      TRUE                                      ~ "Control (all Con)"
    )
  ) |>
  group_by(year, group) |>
  summarize(
    loyalty_group = weighted.mean(loyalty_rate, w = votes_n, na.rm = TRUE),
    .groups = "drop"
  ) |>
  ggplot(aes(x = year, y = loyalty_group, color = group)) +
  geom_line() +
  geom_point() +
  geom_vline(xintercept = 1918, linetype = "dashed") +
  labs(
    title = "Party Loyalty of Oxford & Cambridge vs All Non-University Conservative Control",
    x = "Year",
    y = "Average Party Loyalty Rate",
    color = "Group"
  ) +
  theme_minimal()

# Oxford & Cambridge vs only always-Conservative non-university constituencies
plot_always_controls <- panel_robust |>
  mutate(
    group = case_when(
      mp_constituency == "Oxford University"    ~ "Oxford",
      mp_constituency == "Cambridge University" ~ "Cambridge",
      TRUE                                      ~ "Control (always Con)"
    )
  ) |>
  group_by(year, group) |>
  summarize(
    loyalty_rate = weighted.mean(loyalty_rate, w = votes_n, na.rm = TRUE),
    .groups = "drop"
  ) |>
  ggplot(aes(x = year, y = loyalty_rate, color = group)) +
  geom_line() +
  geom_point() +
  geom_vline(xintercept = 1918, linetype = "dashed") +
  labs(
    title = "Party Loyalty of Oxford & Cambridge vs Non-University Always Conservative Control",
    x = "Year",
    y = "Average Party Loyalty Rate",
    color = "Group"
  ) +
  theme_minimal()

#### 7. Synthetic Control ####

### Create synthetic controls for Oxford and Cambridge ###

## Base panel for SC
panel_sc <- panel_final |>
  select(mp_constituency, year, loyalty_rate)

## Define treatment years
pre_years <- 1910:1918
post_years <- 1919:1924
all_years  <- c(pre_years, post_years)

## Build Oxford donor pool
ox_donors <- panel_sc |>
  filter(
    year %in% all_years,
    !mp_constituency %in% c("Oxford University", "Cambridge University")
  ) |>
  group_by(mp_constituency) |>
  summarize(
    n_years    = n_distinct(year),
    n_nonmiss  = sum(!is.na(loyalty_rate)),
    .groups    = "drop"
  ) |>
  # must have all years present and non-missing
  filter(
    n_years   == length(all_years),
    n_nonmiss == length(all_years)
  ) |>
  pull(mp_constituency)

length(ox_donors)  # how many donors left?

## Data: Oxford + donors, drop any remaining NAs just in case
oxford_data <- panel_sc |>
  filter(
    year %in% all_years,
    mp_constituency %in% c("Oxford University", ox_donors)
  ) |>
  arrange(mp_constituency, year) |>
  filter(!is.na(loyalty_rate))   # just in case

## confirm each constituency in donor pool has same number of years
oxford_data |> count(mp_constituency)

## Synthetic control for Oxford
oxford_synth <- oxford_data |>
  synthetic_control(
    outcome = loyalty_rate,
    unit    = mp_constituency,
    time    = year,
    i_unit  = "Oxford University",
    i_time  = 1919,               # first post-STV year
    generate_placebos = TRUE
  ) |>
  # use pre-1919 average loyalty as predictor
  generate_predictor(
    time_window  = pre_years,
    mean_loyalty = mean(loyalty_rate)
  ) |>
  # fit weights using pre-period only
  generate_weights(optimization_window = pre_years) |>
  generate_control()

## Plots
plot_differences(oxford_synth) +
  ggtitle("Effect of STV on Party Loyalty: Oxford University")

ox_plot <- plot_trends(oxford_synth) +
  ggtitle("Synthetic Control: Oxford University") +
  labs(x = "Year", y = "Loyalty Rate")

ox_plot

## Synthetic Control for Cambridge (same process as for Oxford)
cam_donors <- panel_sc |>
  filter(
    year %in% all_years,
    !mp_constituency %in% c("Cambridge University", "Oxford University")
  ) |>
  group_by(mp_constituency) |>
  summarize(
    n_years   = n_distinct(year),
    n_nonmiss = sum(!is.na(loyalty_rate)),
    .groups   = "drop"
  ) |>
  filter(
    n_years   == length(all_years),
    n_nonmiss == length(all_years)
  ) |>
  pull(mp_constituency)

cambridge_data <- panel_sc |>
  filter(
    year %in% all_years,
    mp_constituency %in% c("Cambridge University", cam_donors)
  ) |>
  arrange(mp_constituency, year) |>
  filter(!is.na(loyalty_rate))

cambridge_synth <- cambridge_data |>
  synthetic_control(
    outcome = loyalty_rate,
    unit    = mp_constituency,
    time    = year,
    i_unit  = "Cambridge University",
    i_time  = 1919,
    generate_placebos = TRUE
  ) |>
  generate_predictor(
    time_window  = pre_years,
    mean_loyalty = mean(loyalty_rate)
  ) |>
  generate_weights(optimization_window = pre_years) |>
  generate_control()

plot_differences(cambridge_synth) +
  ggtitle("Effect of STV on Party Loyalty: Cambridge University")

cam_plot <- plot_trends(cambridge_synth) +
  ggtitle("Synthetic Control: Cambridge University") +
  labs(x = "Year", y = "Loyalty Rate")

cam_plot

### Estimate Causal Effect ### 

ox_results <- grab_synthetic_control(oxford_synth)
cam_results <- grab_synthetic_control(cambridge_synth)

## Calculate ATT for Oxford and Cambridge

ox_gaps <- ox_results |>
  mutate(effect = real_y - synth_y)

cam_gaps <- cam_results |>
  mutate(effect = real_y - synth_y)

ox_att <- ox_gaps |>
  filter(time_unit > 1918) |>
  summarize(ATT = mean(effect, na.rm = TRUE))

cam_att <- cam_gaps |>
  filter(time_unit > 1918) |>
  summarize(ATT = mean(effect, na.rm = TRUE))

## Calculate Pre and Post RMSPE for Oxford and Cambridge
ox_pre_rmspe <- ox_gaps |>
  filter(time_unit <= 1918) |>
  summarize(Pre_RMSPE = sqrt(mean(effect^2, na.rm = TRUE)))

ox_post_rmspe <- ox_gaps |>
  filter(time_unit > 1918) |>
  summarize(Post_RMSPE = sqrt(mean(effect^2, na.rm = TRUE)))

cam_pre_rmspe <- cam_gaps |>
  filter(time_unit <= 1918) |>
  summarize(Pre_RMSPE = sqrt(mean(effect^2, na.rm = TRUE)))

cam_post_rmspe <- cam_gaps |>
  filter(time_unit > 1918) |>
  summarize(Post_RMSPE = sqrt(mean(effect^2, na.rm = TRUE)))

## Combine into one table
sc_table <- bind_rows(
  tibble(
    Unit = "Oxford University",
    ATT = ox_att$ATT,
    Pre_RMSPE = ox_pre_rmspe$Pre_RMSPE,
    Post_RMSPE = ox_post_rmspe$Post_RMSPE,
    # Large ratio is evidence of treatment effect
    RMSPE_Ratio = ox_post_rmspe$Post_RMSPE / ox_pre_rmspe$Pre_RMSPE
  ),
  tibble(
    Unit = "Cambridge University",
    ATT = cam_att$ATT,
    Pre_RMSPE = cam_pre_rmspe$Pre_RMSPE,
    Post_RMSPE = cam_post_rmspe$Post_RMSPE,
    RMSPE_Ratio = cam_post_rmspe$Post_RMSPE / cam_pre_rmspe$Pre_RMSPE
  )
)

sc_table |>
  gt() |>
  tab_header(
    title = "Synthetic Control Summary Table of Effect of STV on Party Loyalty",
  ) |>
  cols_label(
    Unit        = "Treated Constituency",
    ATT         = "ATT (Mean Post-Treatment Gap)",
    Pre_RMSPE   = "Pre-treatment RMSPE",
    Post_RMSPE  = "Post-treatment RMSPE",
    RMSPE_Ratio = "RMSPE Ratio (Post / Pre)"
  ) |>
  fmt_number(
    columns = c(ATT, Pre_RMSPE, Post_RMSPE, RMSPE_Ratio),
    decimals = 3
  )
