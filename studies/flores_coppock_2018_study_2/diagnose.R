# Flores and Coppock (2018), Experiment 2: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/arm_check.csv, output/screen_check.csv, output/assignment_check.csv,
# output/support_check.csv, and output/fidelity_check.csv.

source("studies/flores_coppock_2018_study_2/data.R")

library(future)
plan(multisession, workers = 2)
library(rlang)

source("studies/flores_coppock_2018_study_2/schedules.R")

# Diagnosis ----
source("studies/flores_coppock_2018_study_2/design.R")
sims <- as.numeric(Sys.getenv("FLORES_SIMS", "500"))

# Real data: the declared estimators on the observed outcomes ----
# The published estimators are lm() fits with HC2 standard errors (estimatr): Tables 5 to 8,
# the Spanish-ad coefficient in Y ~ Z_candidate + Z_survey; Table 9, the Spanish-survey coefficient in
# linked_fate ~ Z_survey; Tables A.1 to A.4, the interaction coefficient in Y ~ Z_candidate * Z_survey.
# The declared Additive and Saturated estimators are the same regressions on the same rows
# (the interaction is invariant to centering the indicators), so they should agree exactly.
maintained <- "~/git_projects/active_maintenance/flores_coppock_2018/maintained/output"
read_published <- function(file) read_csv(file.path(maintained, file), show_col_types = FALSE)
outcome_names <- c(general = "general", like = "like", cares = "cares", confidence = "confidence")
published_ad <-
  list(
    general = "table_5_general_election.csv", like = "table_6_like_candidate.csv",
    cares = "table_7_candidate_cares.csv", confidence = "table_8_confidence.csv"
  ) |>
  imap(\(file, outcome) {
    read_published(file) |>
      filter(candidate %in% c("vela", "coffman"), sample == "bilingual", term %in% c("Z_vela", "Z_coffman")) |>
      transmute(inquiry = str_c("ad_", candidate, "_", .env$outcome), published_estimate = estimate, published_se = std.error, published_n = n)
  }) |>
  list_rbind()
published_survey <-
  read_published("table_9_linked_fate.csv") |>
  filter(experiment == "vela_coffman_bilingual", term == "Z_survey") |>
  transmute(inquiry = "survey_linked_fate", published_estimate = estimate, published_se = std.error, published_n = n)
published_interaction <-
  read_published("tables_a1_a4_interaction.csv") |>
  filter(candidate %in% c("vela", "coffman"), str_detect(term, ":")) |>
  transmute(
    inquiry = str_c("interaction_", candidate, "_", c(a1 = "general", a2 = "cares", a3 = "confidence", a4 = "like")[table]),
    published_estimate = estimate, published_se = std.error, published_n = n
  )
published <- bind_rows(published_ad, published_survey, published_interaction)

# The real-data design: the centering step and the estimators, with the observed outcomes in place of revealed ones
steps <- unclass(design)
step_types <- map_chr(steps, \(step) attr(step, "step_type"))
real <- reduce(steps[step_types %in% c("measurement", "estimator")][-1], `+`, .init = declare_model(data = dat))
declared <-
  draw_estimates(real) |>
  as_tibble() |>
  mutate(method = str_extract(estimator, "[A-Za-z]+$")) |>
  select(inquiry, method, estimate, std.error, df)

real_data_check <-
  published |>
  left_join(filter(declared, method == "Additive" | str_starts(inquiry, "interaction") & method == "Saturated") |> select(inquiry, declared_estimate = estimate, declared_se = std.error), by = "inquiry") |>
  mutate(reproduces = abs(declared_estimate - published_estimate) < 1e-8 & abs(declared_se - published_se) < 1e-8) |>
  left_join(declared |> filter(method == "Saturated") |> select(inquiry, interacted_estimate = estimate, interacted_se = std.error), by = "inquiry") |>
  left_join(declared |> filter(method == "Lin") |> select(inquiry, lin_estimate = estimate, lin_se = std.error), by = "inquiry")
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)
stopifnot(nrow(real_data_check) == 17, all(real_data_check$reproduces))

designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = sims, po_pattern = "_Z_")
print(diagnosands, n = Inf, width = Inf)

# The sample: recruited, screened, and assigned ----
arm_check <-
  tibble(
    stage = c("Supplied by Lucid", "Passed the language quiz (analysed)", str_c("Cell: ", cells)),
    n = c(nrow(recruited), nrow(dat), as.numeric(table(dat$Z)[cells]))
  )
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check)

# The assignment procedure: the eight cell sizes against equal shares ----
# The paper does not document the procedure. `assignment_procedure()` (R/assignment.R) tests the sizes of the
# analysed sample against independent draws at equal shares.
source("R/assignment.R")
assignment_check <- assignment_procedure(tibble(n = as.numeric(table(dat$Z)), prob = 1 / 8))
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)

# The language quiz screen against the assigned survey language ----
# The quiz follows the outcome questions in the deposit, and every supplied respondent has a cell, so passing
# the quiz can be compared across the randomized conditions on the full supplied sample.
screen_check <-
  recruited |>
  mutate(survey = if_else(Z_survey == "spanish_survey", "Spanish survey", "English survey")) |>
  summarize(supplied = n(), passed = sum(bilingual == 1), share_passed = mean(bilingual == 1), .by = survey) |>
  arrange(survey)
screen_test <- glm(bilingual ~ I(Z_survey == "spanish_survey") + Z_vela + Z_coffman, binomial, data = recruited) |> summary() |> coef()
screen_check <-
  screen_check |>
  mutate(
    log_odds_spanish_survey = screen_test[2, "Estimate"],
    p_value_spanish_survey = screen_test[2, "Pr(>|z|)"],
    p_value_vela_ad = screen_test[3, "Pr(>|z|)"],
    p_value_coffman_ad = screen_test[4, "Pr(>|z|)"]
  )
write_csv(screen_check, file.path(output_dir, "screen_check.csv"))
print(screen_check, width = Inf)

# Support: potential outcomes outside each outcome's range ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, outcomes, "Z", support)
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)
