# Coppock, Ekins, and Kirby (2018), MTurk op-ed panel: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/real_data_waves.csv, output/arm_check.csv,
# output/attrition_check.csv, output/support_check.csv, and output/fidelity_check.csv.

source("studies/coppock_ekins_kirby_2018_study_mturk/data.R")

library(future)
plan(multisession, workers = 4)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/coppock_ekins_kirby_2018_study_mturk/schedules.R")

# Diagnosis ----
source("studies/coppock_ekins_kirby_2018_study_mturk/design.R")
sims <- as.numeric(Sys.getenv("CEK_SIMS", "500"))
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = sims, po_pattern = "^scale_.*_Z_")
# The site reads one estimator per inquiry and method, labeled "<inquiry> <method>" ----
for (file in c("diagnosands.csv", "estimate_quantiles.csv")) {
  path <- file.path(output_dir, file)
  read_csv(path, show_col_types = FALSE) |> mutate(estimator = str_c(inquiry, " ", str_remove(estimator, ",.*"))) |> write_csv(path)
}
diagnosands <- read_csv(file.path(output_dir, "diagnosands.csv"), show_col_types = FALSE)
print(diagnosands, n = 40, width = Inf)

# Real data: the declared estimators on the observed outcomes ----
# The declared estimators are fit to the observed data with the model step replaced by the data and
# the revealing step dropped (steps 4 and 6 onward of the design).
maintained <- "~/git_projects/active_maintenance/coppock_ekins_kirby_2018/maintained/output"
dv_stem <- c(Amtrak = "amtrak", Climate = "climate", `Flat Tax` = "flat", Veterans = "vets", `Wall Street` = "wall")
read_published <- \(file) read_csv(file.path(maintained, file), show_col_types = FALSE)

declared_on <- function(data) {
  real <- reduce(unclass(design)[6:length(design)], `+`, .init = declare_model(data = data) + unclass(design)[[4]])
  draw_estimates(real) |>
    as_tibble() |>
    mutate(method = str_remove(estimator, ",.*")) |>
    select(inquiry, method, term, estimate, std.error)
}
real_all <- declared_on(dat)
real_panel <- declared_on(filter(dat, panel))

# Published: Table 4 (MTurk), Table 7 (elite), Table 8 (the sample difference, with the MTurk effect), Figure 2 (group means) ----
on_target <- c(amtrak = "Op-ed: Amtrak", flat = "Op-ed: Flat Tax", vets = "Op-ed: Veterans", wall = "Op-ed: Wall Street", climate = "Op-ed: Climate")
table_effects <- function(file, sample) {
  read_published(file) |>
    mutate(issue = unname(dv_stem[dv])) |>
    filter(op_ed == on_target[issue]) |>
    transmute(source = file, inquiry = str_c(sample, "_", issue, "_w1"), published_estimate = estimate, published_se = std.error)
}
table_8 <-
  read_published("table_8_compare_samples.csv") |>
  mutate(issue = unname(dv_stem[dv])) |>
  filter(str_detect(term, "^Z_match")) |>
  mutate(on = str_remove(str_remove(term, ":.*"), "Z_match"), is_diff = str_detect(term, ":")) |>
  filter(on == c(amtrak = "amtrak", flat = "flat", vets = "vets", wall = "wall")[issue]) |>
  transmute(source = "table_8_compare_samples.csv", inquiry = str_c(if_else(is_diff, "diff_", "mturk_"), issue, "_w1"), published_estimate = estimate, published_se = std.error)

figure_2 <-
  read_published("figure_2_persistence.csv") |>
  mutate(arm = Z, sample = if_else(study == "MTurk Study", "mturk", "elite")) |>
  filter(arm %in% c("control", "amtrak", "paul", "veterans", "wallstreet", "climate")) |>
  filter(arm == "control" | dv == c(amtrak = "amtrak", paul = "flat", veterans = "vets", wallstreet = "wall", climate = "climate")[arm]) |>
  select(sample, dv, wave, arm, estimate, std.error) |>
  mutate(arm = if_else(arm == "control", "control", "treated")) |>
  pivot_wider(names_from = arm, values_from = c(estimate, std.error)) |>
  transmute(source = "figure_2_persistence.csv", inquiry = str_c(sample, "_", dv, "_", wave),
    published_estimate = estimate_treated - estimate_control, published_se = sqrt(std.error_treated^2 + std.error_control^2))

check <- function(real, published) {
  published |>
    left_join(real |> filter(method == "Published") |> select(inquiry, declared_estimate = estimate, declared_se = std.error), by = "inquiry") |>
    mutate(reproduces = abs(declared_estimate - published_estimate) < 1e-8 & abs(declared_se - published_se) < 1e-8)
}
real_data_check <-
  bind_rows(
    check(real_all, bind_rows(table_effects("table_4_mturk_scale_dv.csv", "mturk"), table_effects("table_7_elite_scale_dv.csv", "elite"), table_8)),
    check(real_panel, figure_2)
  ) |>
  mutate(sample_used = if_else(source == "figure_2_persistence.csv", "panel", "all wave 1")) |>
  select(source, sample_used, inquiry, published_estimate, declared_estimate, published_se, declared_se, reproduces)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)
print(count(real_data_check, reproduces))

# Every wave's declared estimate on the subjects who answered that wave (the inquiries' sample), both estimators ----
real_data_waves <- bind_rows(mutate(real_all, sample_used = "all who answered"), mutate(real_panel, sample_used = "panel")) |> arrange(inquiry, method, sample_used)
write_csv(real_data_waves, file.path(output_dir, "real_data_waves.csv"))

# Arms and attrition: the declared sample against the paper's counts (Tables 1 and 5) ----
arm_check <- dat |> count(sample, Z) |> pivot_wider(names_from = Z, values_from = n, values_fill = 0) |> mutate(total = rowSums(across(-sample)))
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check)
# Response is the deposit's flags (responded_w2, responded_w3), the basis of the paper's Table 1 and 5 counts
# and of the page; answered_any is the share with any wave scale observed, which is higher in the elite sample
attrition_check <-
  bind_rows(dat_mturk, dat_elite) |>
  mutate(responded_w3 = coalesce(responded_w3, FALSE),
    answered_any_w2 = !is.na(scale_amtrak_w2) | !is.na(scale_flat_w2) | !is.na(scale_vets_w2) | !is.na(scale_wall_w2),
    answered_any_w3 = !is.na(scale_amtrak_w3) | !is.na(scale_flat_w3) | !is.na(scale_vets_w3) | !is.na(scale_wall_w3)) |>
  summarize(n = n(), wave2_rate = mean(responded_w2), wave3_rate = mean(responded_w3), answered_any_w2_rate = mean(answered_any_w2), answered_any_w3_rate = mean(answered_any_w3), .by = c(sample, Z)) |>
  arrange(sample, Z)
write_csv(attrition_check, file.path(output_dir, "attrition_check.csv"))
print(attrition_check)

# Support: potential outcomes off their support ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes, within sample ----
fidelity_check <- check_fidelity(schedules, dat, outcome_names, "Z", support, strata = "sample")
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = 60, width = Inf)
