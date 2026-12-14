# Flores and Coppock (2018), Experiment 1: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/arm_check.csv, and output/support_check.csv.

source("studies/flores_coppock_2018_study_1/data.R")

library(future)
plan(multisession, workers = 3)
library(rlang)

source("studies/flores_coppock_2018_study_1/schedules.R")

# Diagnosis ----
source("studies/flores_coppock_2018_study_1/design.R")
sims <- as.numeric(Sys.getenv("FLORES_SIMS", "500"))
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = sims, po_pattern = "_Z_")
print(diagnosands, n = Inf, width = Inf)

# Real data: the declared estimators on the observed outcomes ----
# The published estimators are lm() fits with HC2 standard errors (estimatr): Tables 5 to 8,
# the Spanish-ad coefficient in Y ~ Z_ad + Z_survey; Table 9, the Spanish-survey coefficient in
# linked_fate ~ Z_survey; Tables A.1 to A.4, the interaction coefficient in Y ~ Z_ad * Z_survey.
# The declared Additive and Saturated estimators are the same regressions on the same rows
# (the interaction is invariant to centering the indicators), so they should agree exactly.
maintained <- "~/git_projects/active_maintenance/flores_coppock_2018/maintained/output"
published_ad <-
  c(general = "table_5_general_election", like = "table_6_like_candidate", cares = "table_7_candidate_cares", confidence = "table_8_confidence") |>
  imap(\(file, outcome) {
    read_csv(file.path(maintained, str_c(file, ".csv")), show_col_types = FALSE) |>
      filter(candidate == "bush", sample == "bilingual", term == "Z_ad") |>
      transmute(inquiry = str_c("ad_", .env$outcome), published_estimate = estimate, published_se = std.error, published_n = n)
  }) |>
  list_rbind()
published_survey <-
  read_csv(file.path(maintained, "table_9_linked_fate.csv"), show_col_types = FALSE) |>
  filter(experiment == "bush_bilingual", term == "Z_survey") |>
  transmute(inquiry = "survey_linked_fate", published_estimate = estimate, published_se = std.error, published_n = n)
published_interaction <-
  read_csv(file.path(maintained, "tables_a1_a4_interaction.csv"), show_col_types = FALSE) |>
  filter(candidate == "bush", term == "Z_ad:Z_survey") |>
  transmute(inquiry = str_c("interaction_", c(bush_general = "general", bush_cares = "cares", conf_in_bush = "confidence", like_bush = "like")[outcome]), published_estimate = estimate, published_se = std.error, published_n = n)
published <- bind_rows(published_ad, published_survey, published_interaction)

real <- reduce(unclass(design)[5:length(design)], `+`, .init = declare_model(data = dat))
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
print(real_data_check, width = Inf)

# The sample: recruited, screened, and assigned ----
arm_check <-
  tibble(
    stage = c("Recruited", "Passed the language quiz (assigned)", str_c("Cell: ", cells)),
    n = c(nrow(recruited), nrow(dat), as.numeric(table(dat$Z)[cells]))
  )
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check)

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
