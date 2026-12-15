# Flores and Coppock (2018), Experiment 3: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/arm_check.csv, output/screen_check.csv, output/assignment_check.csv,
# output/support_check.csv, and output/fidelity_check.csv.

source("studies/flores_coppock_2018_study_3/data.R")

library(future)
plan(multisession, workers = 2)
library(rlang)

source("studies/flores_coppock_2018_study_3/schedules.R")

# Diagnosis ----
source("studies/flores_coppock_2018_study_3/design.R")
sims <- as.numeric(Sys.getenv("FLORES_SIMS", "500"))

# Real data: the declared estimators on the observed outcomes ----
# The published estimators are lm() fits with HC2 standard errors (estimatr), Tables 5 to 8: the Spanish-ad
# coefficient in Y ~ Z_candidate, one regression per candidate and outcome among the monolinguals. The declared
# Additive estimators are the same regressions on the same rows, so they should agree exactly.
maintained <- "~/git_projects/active_maintenance/flores_coppock_2018/maintained/output"
published <-
  list(
    general = "table_5_general_election.csv", like = "table_6_like_candidate.csv",
    cares = "table_7_candidate_cares.csv", confidence = "table_8_confidence.csv"
  ) |>
  imap(\(file, outcome) {
    read_csv(file.path(maintained, file), show_col_types = FALSE) |>
      filter(candidate %in% c("vela", "coffman"), sample == "monolingual", term %in% c("Z_vela", "Z_coffman")) |>
      transmute(inquiry = str_c("ad_", candidate, "_", .env$outcome), published_estimate = estimate, published_se = std.error, published_n = n)
  }) |>
  list_rbind()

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
  left_join(filter(declared, method == "Additive") |> select(inquiry, declared_estimate = estimate, declared_se = std.error), by = "inquiry") |>
  mutate(reproduces = abs(declared_estimate - published_estimate) < 1e-8 & abs(declared_se - published_se) < 1e-8) |>
  left_join(declared |> filter(method == "Saturated") |> select(inquiry, interacted_estimate = estimate, interacted_se = std.error), by = "inquiry") |>
  left_join(declared |> filter(method == "Lin") |> select(inquiry, lin_estimate = estimate, lin_se = std.error), by = "inquiry")
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)
stopifnot(nrow(real_data_check) == 8, all(real_data_check$reproduces))

designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = sims, po_pattern = "_Z_")
print(diagnosands, n = Inf, width = Inf)

# The sample: supplied, screened, and assigned ----
arm_check <-
  tibble(
    stage = c("Supplied by Lucid", "Failed the language quiz (analysed)", str_c("Cell: ", cells)),
    n = c(nrow(recruited), nrow(dat), as.numeric(table(dat$Z)[cells]))
  )
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check)

# The assignment procedure: the four cell sizes against equal shares ----
# The paper does not document the procedure. `assignment_procedure()` (R/assignment.R) tests the sizes of the
# analysed sample against independent draws at equal shares.
source("R/assignment.R")
assignment_check <- assignment_procedure(tibble(n = as.numeric(table(dat$Z)), prob = 1 / 4))
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)

# The language quiz screen against the assigned ads ----
# The quiz follows the outcome questions in the deposit, and every supplied respondent has a cell, so failing
# the quiz can be compared across the randomized conditions on the full supplied sample.
screen_test <- glm(I(bilingual == 0) ~ Z_vela + Z_coffman, binomial, data = recruited) |> summary() |> coef()
screen_check <-
  recruited |>
  mutate(ads = str_c("Vela ad ", if_else(Z_vela == 1, "Spanish", "English"), ", Coffman ad ", if_else(Z_coffman == 1, "Spanish", "English"))) |>
  summarize(supplied = n(), failed = sum(bilingual == 0), share_failed = mean(bilingual == 0), .by = ads) |>
  arrange(ads) |>
  mutate(p_value_vela_ad = screen_test[2, "Pr(>|z|)"], p_value_coffman_ad = screen_test[3, "Pr(>|z|)"])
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
