# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment E-1: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/weights_check.csv, output/arm_check.csv,
# output/support_check.csv, and output/fidelity_check.csv.

source("studies/baxter-king_etal_2025_study_e1/data.R")

library(future)
plan(multisession, workers = 3)

source("studies/baxter-king_etal_2025_study_e1/schedules.R")

# Diagnosis ----
# Thirteen schedules of 14,906 rows are too large to copy into every design (redesign() would
# export 730 MiB to the workers), so each model is diagnosed with only its own schedule in scope.
source("studies/baxter-king_etal_2025_study_e1/design.R")
sims <- as.numeric(Sys.getenv("BK1_SIMS", "500"))
diagnosands <- diagnose_model_set(NULL, schedules, models, output_dir, sims = sims, po_pattern = "^Y_cell_",
  design_file = "studies/baxter-king_etal_2025_study_e1/design.R")
# The site reads one estimator per inquiry and method, labeled "<inquiry> <method>" ----
# A step's label is "<method>, <detail>" (the method is the text before the first comma), and a
# step with several terms serves several inquiries, so the outputs are relabeled from the row's
# inquiry and the step's method; no row is merged.
for (file in c("diagnosands.csv", "estimate_quantiles.csv")) {
  path <- file.path(output_dir, file)
  read_csv(path, show_col_types = FALSE) |> mutate(estimator = str_c(inquiry, " ", str_remove(estimator, ",.*"))) |> write_csv(path)
}
diagnosands <- read_csv(file.path(output_dir, "diagnosands.csv"), show_col_types = FALSE)
print(diagnosands, n = Inf, width = Inf)

# Real data: the declared estimators on the observed outcomes ----
# Table S1 (the maintained table_a1_endorsement_1.csv) reports each endorser's weighted Lin
# effect against control, pooled over the framings, and Figure 2 (figure_2_all_endorsements.csv)
# the same within each framing. The unweighted estimators are not in the paper's tables; their
# estimates sit beside the published ones.
maintained <- "~/git_projects/active_maintenance/baxter-king_etal_2025/maintained/output"
endorser_key <- c("Trump" = "trump", "Trump and Fauci" = "trumpfauci", "Fauci" = "fauci", "Spiritual leader" = "spiritual",
  "Health Insurance" = "insurance", "Pharmacy" = "pharmacy", "Personal physician" = "physician")
published_pooled <-
  read_csv(file.path(maintained, "table_a1_endorsement_1.csv"), show_col_types = FALSE) |>
  filter(term == "treat") |>
  transmute(inquiry = str_c("ate_", endorser_key[endorser]), published_estimate = estimate, published_se = std.error)
framing_key <- c("Trump (w3)" = "trump", "Trump + Fauci (w3)" = "trumpfauci", "Fauci (w3)" = "fauci", "Spiritual leader (w3)" = "spiritual",
  "Health Insurance (w3)" = "insurance", "Pharmacy (w3)" = "pharmacy", "Personal physician (w3)" = "physician")
published_framing <-
  read_csv(file.path(maintained, "figure_2_all_endorsements.csv"), show_col_types = FALSE) |>
  filter(term == "treat", arm %in% c("Personal", "Social"), endorser %in% names(framing_key)) |>
  transmute(inquiry = str_c("ate_", framing_key[endorser], "_", str_to_lower(arm)), published_estimate = estimate, published_se = std.error)

real_dat <-
  dat |>
  mutate(
    T_trump = as.numeric(Z == "trump"), T_trumpfauci = as.numeric(Z == "trumpfauci"), T_fauci = as.numeric(Z == "fauci"),
    T_spiritual = as.numeric(Z == "spiritual"), T_insurance = as.numeric(Z == "insurance"), T_pharmacy = as.numeric(Z == "pharmacy"),
    T_physician = as.numeric(Z == "physician")
  )
real <- reduce(unclass(design)[5:length(design)], `+`, .init = declare_model(data = real_dat))
declared <-
  draw_estimates(real) |>
  as_tibble() |>
  mutate(method = str_remove(estimator, ",.*")) |>
  select(inquiry, method, estimate, std.error)

real_data_check <-
  bind_rows(published_pooled, published_framing) |>
  left_join(filter(declared, method == "Lin") |> select(inquiry, declared_estimate = estimate, declared_se = std.error), by = "inquiry") |>
  mutate(
    reproduces = abs(declared_estimate - published_estimate) < 1e-8 & abs(declared_se - published_se) < 1e-8,
    scope = if_else(str_detect(inquiry, "_(personal|social)$"), "within framing", "pooled over framings")
  )
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)

# The unweighted estimators and the difference in means, on the real data ----
real_data_alternatives <-
  declared |>
  filter(method != "Lin", !str_detect(inquiry, "_(personal|social)$")) |>
  mutate(endorser = str_remove(inquiry, "^s?ate_")) |>
  select(endorser, inquiry, method, estimate, std.error)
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

# Within each cell, the declared sample's size and weighted control-style means ----
arm_check <-
  dat |>
  summarize(n = n(), sum_weights = sum(weights), mean_unweighted = mean(Y), mean_weighted = weighted.mean(Y, weights), .by = c(Z, framing))
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check, n = Inf)

# Support: how many potential outcomes fall outside {0, 1} ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each cell's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, "Y", "cell", support, weights = "weights")
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)
