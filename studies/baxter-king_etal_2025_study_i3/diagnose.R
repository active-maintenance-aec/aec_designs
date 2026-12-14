# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment I-3: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/assignment_check.csv, output/weights_check.csv,
# output/arm_check.csv, output/support_check.csv, and output/fidelity_check.csv. Each model's
# diagnosis is saved to output/cells/ as it finishes, and a rerun reads the cells it finds there
# (see diagnose_each()).

source("studies/baxter-king_etal_2025_study_i3/data.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/baxter-king_etal_2025_study_i3/schedules.R")

# The design ----
source("studies/baxter-king_etal_2025_study_i3/design.R")

# Assignment and real data, above the diagnosis so a smoke run checks them too ----
# Assignment: what the realized arm sizes say about the procedure
# The wave 8 randomization covers every respondent the deposit's `data_w8_bivalent_all.rds` assigned an arm
# (10,700), of whom 10,677 are in this experiment's file: both tests are written, and the page says which decides.
assignment_all <- read_rds(path.expand("~/git_projects/active_maintenance/baxter-king_etal_2025/original/replication_archive/data/clean/rds/data_w8_bivalent_all.rds")) |>
  filter(!is.na(bivalent_assignment))
assignment_check <-
  bind_rows(
    assignment_procedure(tibble(n = as.numeric(table(dat$Z)), prob = 0.5)) |> mutate(sample = "I-3 respondents"),
    assignment_procedure(tibble(n = as.numeric(table(assignment_all$bivalent_assignment)), prob = 0.5)) |> mutate(sample = "all assigned in wave 8")
  ) |>
  mutate(n = c(nrow(dat), nrow(assignment_all)), .before = 1)
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)

# Real data: the declared estimators on the observed outcomes ----
# The maintained reproduction prints Table 3 (the weighted Lin fit with its treatment and
# treatment-by-party terms) and the appendix figure's full-sample panel (Figure S20: the weighted
# difference in means and the Lin estimate, in percentage points).
maintained <- "~/git_projects/active_maintenance/baxter-king_etal_2025/maintained/output"
table_3 <- read_csv(file.path(maintained, "table_3_information_experiments.csv"), show_col_types = FALSE) |> filter(str_detect(experiment, "I-3"))
panel <- read_csv(file.path(maintained, "figure_a1_a22_experiment_panels.csv"), show_col_types = FALSE) |> filter(str_detect(contrast, "I-3"), subgroup == "Full sample")
published <-
  tribble(
    ~quantity, ~inquiry, ~method, ~term, ~published_estimate, ~published_se, ~published_p,
    "Table 3, treatment", "ate", "Lin", "treat", table_3$estimate[table_3$term == "treat"], table_3$std.error[table_3$term == "treat"], table_3$p.value[table_3$term == "treat"],
    "Table 3, treatment by party ID", "ate", "Lin", "treat:pid_7_c", table_3$estimate[table_3$term == "treat:pid_7_c"], table_3$std.error[table_3$term == "treat:pid_7_c"], table_3$p.value[table_3$term == "treat:pid_7_c"],
    "Figure S20, difference in means", "ate", "DIM", "treat", panel$estimate[panel$estimator == "DIM"] / 100, panel$std.error[panel$estimator == "DIM"] / 100, panel$p.value[panel$estimator == "DIM"]
  )

real_dat <- mutate(dat, treat = as.numeric(Z == "treatment"))
# The estimator steps are picked by their step type, not by position.
estimator_steps <- unclass(design)[map_lgl(unclass(design), \(step) identical(attr(step, "step_type"), "estimator"))]
stopifnot(length(estimator_steps) == 4)
real <- reduce(estimator_steps, `+`, .init = declare_model(data = real_dat))
declared <-
  draw_estimates(real) |>
  as_tibble() |>
  mutate(method = str_remove(estimator, ",.*")) |>
  select(inquiry, method, term, declared_estimate = estimate, declared_se = std.error, declared_p = p.value)
# Table 3 also prints the treatment-by-party term of the same fit.
interaction <-
  estimatr::lm_lin(Y ~ treat, covariates = lin_covariates, data = real_dat, weights = weights, se_type = "HC1") |>
  estimatr::tidy() |>
  filter(term == "treat:pid_7_c") |>
  transmute(inquiry = "ate", method = "Lin", term, declared_estimate = estimate, declared_se = std.error, declared_p = p.value)

# The published estimates and the declared sample are the same 10,677 rows: no respondent drops from the regression.
real_data_check <-
  published |>
  left_join(bind_rows(declared, interaction), by = c("inquiry", "method", "term")) |>
  mutate(
    sample = sprintf("deposit rows and estimation sample (%s)", format(nrow(dat), big.mark = ",")),
    reproduces = abs(declared_estimate - published_estimate) < 1e-8 & abs(declared_se - published_se) < 1e-8 &
      abs(declared_p - published_p) < 1e-8
  ) |>
  select(quantity, inquiry, method, sample, published_estimate, published_se, published_p, declared_estimate, declared_se, declared_p, reproduces)
stopifnot(nrow(real_data_check) == nrow(published))
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)

# Diagnosis ----
# Thirteen schedules of 10,677 rows, each diagnosed with only its own schedule in scope
# (diagnose_each() in R/model_set.R).
sims <- as.numeric(Sys.getenv("BK_I3_SIMS", "500"))
smoke <- Sys.getenv("BK_I3_SMOKE", "") != ""
run_schedules <- if (smoke) schedules[c("Sharp null", "Copula OLS, rho = 1", "Ex ante, effect = 0.04, slope = 0.02")] else schedules
if (smoke) output_dir <- file.path(Sys.getenv("BK_I3_SMOKE"), "output")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
diagnosands <- diagnose_model_set(NULL, run_schedules, models, output_dir, sims = sims, po_pattern = "^Y_Z_",
  design_file = "studies/baxter-king_etal_2025_study_i3/design.R")

# The site reads one estimator per inquiry and method, labeled "<inquiry> <method>" ----
diagnosands <-
  read_csv(file.path(output_dir, "diagnosands.csv"), show_col_types = FALSE) |>
  mutate(estimator = str_c(inquiry, " ", str_remove(estimator, ",.*")), sims = sims)
write_csv(diagnosands, file.path(output_dir, "diagnosands.csv"))
print(diagnosands, n = Inf, width = Inf)
estimate_quantiles <-
  read_rds(file.path(output_dir, "diagnosis.rds"))$simulations_df |>
  as_tibble() |>
  mutate(design = model, estimator = str_c(inquiry, " ", str_remove(estimator, ",.*"))) |>
  summarize(
    estimand = mean(estimand), mean_estimate = mean(estimate),
    q025 = quantile(estimate, 0.025, na.rm = TRUE), q975 = quantile(estimate, 0.975, na.rm = TRUE),
    sims = n(), .by = c(design, inquiry, estimator, term)
  )
write_csv(estimate_quantiles, file.path(output_dir, "estimate_quantiles.csv"))
if (smoke) quit(save = "no")

# The unweighted estimators, on the real data ----
real_data_alternatives <- declared |> filter(method %in% c("Lin unweighted", "DIM unweighted")) |> select(-term)
write_csv(real_data_alternatives, file.path(output_dir, "real_data_alternatives.csv"))
print(real_data_alternatives, n = Inf)

# The weights: what they cost ----
# Kish's design effect, 1 + CV^2 of the weights, is the factor by which weighting inflates the
# variance of a mean; the effective sample size is n over it.
weights_check <-
  tibble(
    n = nrow(dat), sum_weights = sum(dat$weights), min_weight = min(dat$weights), median_weight = median(dat$weights),
    max_weight = max(dat$weights), share_below_0.1 = mean(dat$weights < 0.1), share_above_2 = mean(dat$weights > 2),
    kish_deff = n * sum(dat$weights^2) / sum(dat$weights)^2, n_effective = sum(dat$weights)^2 / sum(dat$weights^2)
  )
write_csv(weights_check, file.path(output_dir, "weights_check.csv"))
print(weights_check, width = Inf)

# Within each arm, the declared sample's size and means ----
arm_check <-
  dat |>
  summarize(n = n(), sum_weights = sum(weights), mean_unweighted = mean(Y), mean_weighted = weighted.mean(Y, weights), .by = Z)
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check, n = Inf)

# Support: how many potential outcomes fall outside {0, 1} ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, "Y", "Z", support, weights = "weights")
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)
