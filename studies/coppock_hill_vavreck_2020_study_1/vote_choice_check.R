# Coppock, Hill, and Vavreck (2020), Study 1: the vote-choice experiments on the real data ----
# The second outcome cell of the meta design. Vote intention (`general_vote_HC`, `general_vote_DT`: 1 if the
# respondent would vote for that candidate, else 0) was asked only in the general-election weeks (June 20 to
# November 7, 22,000 respondents; 98 have no answer and drop out of their week's fit). An advertisement's
# experiment is its target candidate's vote item, signed so that a positive effect means the advertisement worked
# (an attack advertisement's estimate is negated): 34 experiments, all targeting Trump or Clinton. Each is the
# published weekly weighted lm_robust (HC2) fit with the paper's three covariates. This script refits them,
# compares each with the maintained reproduction's estimate and SE, and pools them with the published
# DerSimonian-Laird model. Writes output/vote_choice_real_data_check.csv and output/vote_choice_real_data_pooled.csv.
# Run from the repository root.

library(tidyverse)
library(estimatr)

maintained_dir <- "~/git_projects/active_maintenance/coppock_hill_vavreck_2020"
output_dir <- "studies/coppock_hill_vavreck_2020_study_1/output"

exps_raw <- read_rds(path.expand(file.path(maintained_dir, "original", "exps.rds")))
ad_df <- read_csv(path.expand(file.path(maintained_dir, "original", "ad_df.csv")), show_col_types = FALSE)
published <- read_rds(path.expand(file.path(maintained_dir, "maintained", "output", "vote_choice_sates.rds")))

general <- exps_raw |> filter(election_phase == "General Election")

# The weekly fits, one per outcome ----
fit_week <- function(data, outcome) {
  data |>
    filter(!is.na(.data[[outcome]])) |>
    group_by(date) |>
    reframe(tidy(lm_robust(as.formula(str_c(outcome, " ~ ad_id_fac + pid_7_pre + ideo5_pre + female_pre")), weights = weights, data = pick(everything())))) |>
    mutate(outcome = outcome)
}
declared <-
  bind_rows(fit_week(general, "general_vote_HC"), fit_week(general, "general_vote_DT")) |>
  filter(str_starts(term, "ad_id_fac")) |>
  mutate(ad_id = as.numeric(str_remove(term, "ad_id_fac"))) |>
  left_join(ad_df |> select(ad_id, ad_valence), by = "ad_id") |>
  mutate(candidate = str_extract(ad_valence, "[A-Za-z]+$")) |>
  filter((outcome == "general_vote_DT" & candidate == "Trump") | (outcome == "general_vote_HC" & candidate == "Clinton")) |>
  mutate(estimate = if_else(str_starts(ad_valence, "Anti"), -estimate, estimate), inquiry = str_c(date, "_ad", ad_id))
stopifnot(nrow(declared) == 34)

vote_choice_real_data_check <-
  declared |>
  select(inquiry, outcome, declared_estimate = estimate, declared_se = std.error) |>
  inner_join(
    published |> transmute(inquiry = str_c(date, "_ad", ad_id), published_estimate = estimate, published_se = std.error),
    by = "inquiry"
  ) |>
  mutate(reproduces = abs(declared_estimate - published_estimate) < 1e-10 & abs(declared_se - published_se) < 1e-10)
stopifnot(nrow(vote_choice_real_data_check) == 34)
write_csv(vote_choice_real_data_check, file.path(output_dir, "vote_choice_real_data_check.csv"))
print(count(vote_choice_real_data_check, reproduces))

# The published pooling: DerSimonian-Laird on the 34 signed estimates ----
fit_dl <- metafor::rma(yi = vote_choice_real_data_check$declared_estimate, sei = vote_choice_real_data_check$declared_se, method = "DL")
vote_choice_real_data_pooled <- tibble(
  k = fit_dl$k, mu = as.numeric(fit_dl$beta), mu_se = fit_dl$se, mu_low = fit_dl$ci.lb, mu_high = fit_dl$ci.ub,
  tau = sqrt(fit_dl$tau2), q_p = fit_dl$QEp,
  weeks_with_two = sum(table(str_sub(vote_choice_real_data_check$inquiry, 1, 10)) == 2)
)
write_csv(vote_choice_real_data_pooled, file.path(output_dir, "vote_choice_real_data_pooled.csv"))
print(vote_choice_real_data_pooled, width = Inf)
