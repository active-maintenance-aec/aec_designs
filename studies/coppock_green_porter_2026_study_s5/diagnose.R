# Coppock, Green, and Porter (2026), Survey Study 5: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/support_check.csv, output/fidelity_check.csv, and
# output/assignment_check.csv.

source("studies/coppock_green_porter_2026_study_s5/data.R")
source("R/assignment.R")

library(future)
plan(multisession, workers = 2)

# Real data: the declared estimators on the observed outcomes ----
# The paper publishes no estimate of the dose effects on the second-wave party identification this
# declaration studies. It publishes two sets of dose-by-dose estimates from these respondents: the
# effects of each number of videos on response at the second and third waves (Figure A.3, one lm_robust
# with HC2 standard errors per study and wave on the dose indicators) and the naive estimates of the effects on third-wave party
# identification among responders (Figure A.4, a difference within each level of pre-treatment party
# identification averaged with weights equal to the number of treated responders, with bootstrap standard
# errors from 1,000 resamples). The checks run the declared answer strategy on the observed data with the
# outcome column swapped for each: `Dose OLS` on a response indicator reproduces Figure A.3
# (estimate and standard error), and `Stratified` on the third-wave answer reproduces Figure A.4's naive
# estimate (the published value is on the reversed scale, so its sign is flipped). Figure A.4's standard
# error is a bootstrap standard deviation, so it is reported beside the declared one and not gated on.
source("studies/coppock_green_porter_2026_study_s5/schedules.R")
source("studies/coppock_green_porter_2026_study_s5/design.R")
real_steps <- unclass(design)[-seq_len(which(map_chr(unclass(design), \(s) attr(s, "step_type")) == "measurement")[1])]
real_run <- \(data) reduce(real_steps, `+`, .init = declare_model(data = data)) |> draw_estimates() |> as_tibble()
published_rates <- read_csv(path.expand(file.path(archive, "maintained/output/estimates_response_rate_effects.csv")), show_col_types = FALSE) |> filter(study == "study_5_dosage")
published_trim <- read_csv(path.expand(file.path(archive, "maintained/output/estimates_trimming_bounds.csv")), show_col_types = FALSE) |> filter(str_detect(label, "^Study 5"))
real_data_check <-
  bind_rows(
    real_run(mutate(dat, Y = responded_2)) |> filter(estimator == "Dose OLS") |> mutate(check = "Figure A.3, second wave response", outcome = "responded_2"),
    real_run(mutate(dat, Y = responded_3)) |> filter(estimator == "Dose OLS") |> mutate(check = "Figure A.3, third wave response", outcome = "responded_3"),
    real_run(mutate(dat, Y = Y3)) |> filter(str_detect(estimator, "^Stratified")) |> mutate(check = "Figure A.4, naive estimate on third wave party identification", outcome = "Y3"),
    real_run(dat) |> mutate(check = "No published estimate", outcome = "Y")
  ) |>
  mutate(
    dose = as.numeric(str_extract(inquiry, "(?<=ATE_dose_)[0-9]")),
    published_estimate = case_when(
      check == "Figure A.3, second wave response" ~ published_rates$estimate[published_rates$wave == "Wave 2"][match(dose, published_rates$dosage_continuous[published_rates$wave == "Wave 2"])],
      check == "Figure A.3, third wave response" ~ published_rates$estimate[published_rates$wave == "Wave 3"][match(dose, published_rates$dosage_continuous[published_rates$wave == "Wave 3"])],
      check == "Figure A.4, naive estimate on third wave party identification" ~ -published_trim$naive_est[match(dose, as.numeric(str_extract(published_trim$label, "[0-9](?= Ad)")))]
    ),
    published_se = case_when(
      check == "Figure A.3, second wave response" ~ published_rates$std.error[published_rates$wave == "Wave 2"][match(dose, published_rates$dosage_continuous[published_rates$wave == "Wave 2"])],
      check == "Figure A.3, third wave response" ~ published_rates$std.error[published_rates$wave == "Wave 3"][match(dose, published_rates$dosage_continuous[published_rates$wave == "Wave 3"])],
      check == "Figure A.4, naive estimate on third wave party identification" ~ published_trim$naive_est_se[match(dose, as.numeric(str_extract(published_trim$label, "[0-9](?= Ad)")))]
    ),
    se_kind = if_else(str_detect(check, "^Figure A.4"), "bootstrap SD in the paper, Neyman here", "HC2"),
    declared_n = case_when(
      outcome == "Y3" ~ sum(!is.na(dat$Y3)),
      .default = nrow(dat) - (outcome == "Y") * sum(is.na(dat$Y))
    ),
    reproduces = case_when(
      is.na(published_estimate) ~ NA,
      se_kind == "HC2" ~ abs(estimate - published_estimate) < 1e-8 & abs(std.error - published_se) < 1e-8,
      .default = abs(estimate - published_estimate) < 1e-8
    )
  ) |>
  select(check, outcome, estimator, inquiry, declared_estimate = estimate, published_estimate, declared_se = std.error, published_se, se_kind, declared_n, reproduces)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)
stopifnot(all(real_data_check$reproduces, na.rm = TRUE), sum(!is.na(real_data_check$reproduces)) == 2 + 2 + 2)

# Assignment procedure: the realized arm sizes against independent draws at the shares 1/6, 1/6, 1/3, and 1/3 ----
counts <- count(dat, Z, name = "n") |> mutate(prob = c(placebo_3 = 1 / 6, placebo_6 = 1 / 6, treat_3 = 1 / 3, treat_6 = 1 / 3)[as.character(Z)])
assignment_check <- assignment_procedure(counts)
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)

# Diagnosis ----
sims <- as.numeric(Sys.getenv("CGP_S5_SIMS", "500"))
if (Sys.getenv("CGP_S5_SMOKE") == "1") schedules <- schedules[c("Sharp null", "Copula OLS, rho = 0", "Ex ante, effect = -0.5, slope = 0")]
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = sims, po_pattern = "^Y_Z_")
print(diagnosands, n = Inf, width = Inf)
print(count(diagnosands, design, name = "rows"))
print(count(diagnosands, estimator))

# Support: potential outcomes off 1 to 7 ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, "Y", "Z", support)
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)
