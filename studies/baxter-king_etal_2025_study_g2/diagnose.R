# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment G-2: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/assignment_check.csv, output/weights_check.csv,
# output/arm_check.csv, output/support_check.csv, and output/fidelity_check.csv. Each model's
# diagnosis is saved to output/cells/ as it finishes, and a rerun reads the cells it finds there
# (see diagnose_each()). BK_G2_SMOKE=<dir> runs three models into <dir> and stops after the
# relabeling; BK_G2_SIMS sets the number of simulations.

source("studies/baxter-king_etal_2025_study_g2/data.R")

library(future)
plan(multisession, workers = 3)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/baxter-king_etal_2025_study_g2/schedules.R")
source("studies/baxter-king_etal_2025_study_g2/design.R")
sims <- as.numeric(Sys.getenv("BK_G2_SIMS", "500"))
smoke <- Sys.getenv("BK_G2_SMOKE", "") != ""

# Real data: the declared estimators on the observed outcomes ----
# Table S3 (the maintained table_a3_mandate_vignettes.csv) reports the weighted Lin effect in each
# of the eight vignettes, Table S4 (table_a4_mandate_pooled.csv) the effect in each activity with
# the versions pooled, and Figure 4 (figure_4_mandate_vignettes.csv) plots the same twelve. The
# joint test's p-value is the maintained text_guidance_information_claims.csv's G-2 entry (its
# label there, "solo versus friend version", is wrong: the test compares the four activities).
# The unweighted estimators and the weighted difference in means are not in the paper's tables;
# their estimates sit beside the published ones.
maintained <- "~/git_projects/active_maintenance/baxter-king_etal_2025/maintained/output"
table_a3 <-
  read_csv(file.path(maintained, "table_a3_mandate_vignettes.csv"), show_col_types = FALSE) |>
  filter(term == "ZTreatment") |>
  transmute(inquiry = str_c("ate_", activity, "_", version), source = "Table S3", published_estimate = estimate, published_se = std.error, published_p = p.value)
table_a4 <-
  read_csv(file.path(maintained, "table_a4_mandate_pooled.csv"), show_col_types = FALSE) |>
  filter(term == "ZTreatment") |>
  transmute(inquiry = str_c("ate_", activity), source = "Table S4", published_estimate = estimate, published_se = std.error, published_p = p.value)
figure_4 <-
  read_csv(file.path(maintained, "figure_4_mandate_vignettes.csv"), show_col_types = FALSE) |>
  filter(term == "ZTreatment") |>
  transmute(inquiry = if_else(version == "Pooled", str_c("ate_", str_to_lower(activity)), str_c("ate_", str_to_lower(activity), "_", if_else(version == "Friend", "friend", "solo"))),
    figure_estimate = estimate, figure_se = std.error)
joint_p <-
  read_csv(file.path(maintained, "text_guidance_information_claims.csv"), show_col_types = FALSE) |>
  filter(str_detect(claim, "^G-2 joint test")) |>
  pull(value)

real_dat <- mutate(dat, Z = factor(as.character(Z), levels = c("control", "mandate")), T_mandate = as.numeric(Z == "mandate"))
estimator_steps <- unclass(design)[map_lgl(unclass(design), \(step) attr(step, "step_type") == "estimator")]
real <- reduce(estimator_steps, `+`, .init = declare_model(data = real_dat))
declared <-
  draw_estimates(real) |>
  as_tibble() |>
  mutate(method = str_remove(estimator, ",.*")) |>
  select(inquiry, method, estimate, std.error, p.value)

real_data_check <-
  bind_rows(table_a3, table_a4) |>
  left_join(figure_4, by = "inquiry") |>
  left_join(filter(declared, method == "Lin") |> select(inquiry, declared_estimate = estimate, declared_se = std.error), by = "inquiry") |>
  mutate(
    reproduces = abs(declared_estimate - published_estimate) < 1e-8 & abs(declared_se - published_se) < 1e-8,
    figure_matches_table = abs(figure_estimate - published_estimate) < 1e-12 & abs(figure_se - published_se) < 1e-12
  ) |>
  bind_rows(
    tibble(
      inquiry = "sd_activity", source = "Joint test (text claim)", published_p = joint_p,
      declared_p = declared$p.value[declared$method == "Wald test"],
      reproduces = abs(declared_p - published_p) < 1e-8
    )
  )
stopifnot(nrow(real_data_check) == 13, all(real_data_check$reproduces), all(real_data_check$figure_matches_table[1:12]))
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)

# The unweighted estimators and the difference in means, on the real data ----
real_data_alternatives <- declared |> filter(method %in% c("DIM", "Lin unweighted"))
write_csv(real_data_alternatives, file.path(output_dir, "real_data_alternatives.csv"))
print(real_data_alternatives, n = Inf)

# Diagnosis ----
# Thirteen schedules of 10,275 rows are too large to copy into every design, so each model is
# diagnosed with only its own schedule in scope (diagnose_each() in R/model_set.R).
run_schedules <- if (smoke) schedules[c("Sharp null", "Copula OLS, rho = 1", "Ex ante, activities differ, effect = 0.047")] else schedules
if (smoke) output_dir <- file.path(Sys.getenv("BK_G2_SMOKE"), "output")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
diagnosands <- diagnose_model_set(NULL, run_schedules, models, output_dir, sims = sims, po_pattern = "^Y_cell_",
  design_file = "studies/baxter-king_etal_2025_study_g2/design.R")

# The site reads one estimator per inquiry and method, labeled "<inquiry> <method>" ----
# A step's label is "<method>, <detail>" (the method is the text before the first comma), and
# the relabeling uses the row's inquiry, so no row is merged.
for (file in c("diagnosands.csv", "estimate_quantiles.csv")) {
  path <- file.path(output_dir, file)
  read_csv(path, show_col_types = FALSE) |>
    mutate(estimator = str_c(inquiry, " ", str_remove(estimator, ",.*"))) |>
    mutate(sims = sims) |>
    write_csv(path)
}
diagnosands <- read_csv(file.path(output_dir, "diagnosands.csv"), show_col_types = FALSE)
print(diagnosands, n = Inf, width = Inf)
if (smoke) quit(save = "no")

# Assignment: what the realized sizes say about the procedure ----
# The 16 cells at equal shares decide it (a tie goes to simple); the margins and the mandate
# within each of the eight vignettes are quoted beside it. The independence of the mandate from
# the vignette is the chi-squared test of the 2 x 8 table.
cell_counts <- count(dat, Z, activity, version)
assignment_check <-
  bind_rows(
    assignment_procedure(tibble(n = cell_counts$n, prob = 1 / 16)) |> mutate(table = "16 cells, equal shares"),
    assignment_procedure(count(dat, Z) |> transmute(n, prob = 1 / 2)) |> mutate(table = "mandate, one half"),
    assignment_procedure(count(dat, activity) |> transmute(n, prob = 1 / 4)) |> mutate(table = "activity, one quarter each"),
    assignment_procedure(count(dat, version) |> transmute(n, prob = 1 / 2)) |> mutate(table = "version, one half"),
    assignment_procedure(cell_counts |> transmute(n, prob = 1 / 2, block = str_c(activity, "_", version))) |> mutate(table = "mandate within each of 8 vignettes, one half")
  ) |>
  select(table, everything())
independence <- chisq.test(table(dat$Z, str_c(dat$activity, "_", dat$version)))
assignment_check <- bind_rows(assignment_check, tibble(table = "mandate by vignette, independence", chi2 = unname(independence$statistic), df = unname(independence$parameter), p_lower = 1 - independence$p.value))
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)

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

# Within each cell, the declared sample's size and weighted means ----
arm_check <-
  dat |>
  summarize(n = n(), sum_weights = sum(weights), mean_unweighted = mean(Y), mean_weighted = weighted.mean(Y, weights), .by = c(Z, activity, version))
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
