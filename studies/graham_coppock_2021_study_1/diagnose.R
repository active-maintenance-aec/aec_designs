# Graham and Coppock (2021), Study 1: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/arm_check.csv, output/assignment_check.csv,
# output/support_check.csv, and output/fidelity_check.csv.

source("studies/graham_coppock_2021_study_1/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/graham_coppock_2021_study_1/schedules.R")

# Diagnosis ----
source("studies/graham_coppock_2021_study_1/design.R")
sims <- as.numeric(Sys.getenv("GC1_SIMS", "500"))
# One diagnosis per model with only that model's schedule in scope (R/model_set.R, diagnose_each()):
# redesign() would copy all eleven schedules into every design (683 MiB of globals).
diagnosands <-
  diagnose_model_set(NULL, schedules, models, output_dir, sims = sims, po_pattern = "^(Y|tau|YC)_[a-z]+_(info|fmt)_",
    design_file = "studies/graham_coppock_2021_study_1/design.R") |>
  mutate(sims = sims)
write_csv(diagnosands, file.path(output_dir, "diagnosands.csv"))
print(diagnosands, n = 20, width = Inf)

# Real data: the declared estimators on the observed outcomes ----
# The published values are the maintained reproduction's: Figure 4's difference in means and
# counterfactual-format estimates (ate_), its more-minus-less statistic for each format (ml_),
# and Figure 3's two effects of the level question (any_ and mean_), by topic and party.
maintained <- "~/git_projects/active_maintenance/graham_coppock_2021/maintained/output"
topic_key <- set_names(topics$key, topics$topic)
published_grand <-
  read_csv(file.path(maintained, "estimates_grand_comparison.csv"), show_col_types = FALSE) |>
  filter(study == "1", Party %in% parties) |>
  mutate(key = topic_key[str_replace_all(topic, "\n", " ")], p = str_to_lower(Party))
published_ate <-
  published_grand |>
  filter(Estimator == "CATE", Format %in% c("Diff. in means", "Counterfactual")) |>
  transmute(inquiry = str_c("ate_", key, "_", p), method = if_else(Format == "Diff. in means", "DIM", "CATE"), published_estimate = estimate, published_se = std.error)
published_ml <-
  published_grand |>
  filter(Estimator == "More-less", str_trim(category) == "Diff", Format %in% c("Change", "Change + level", "Counterfactual")) |>
  transmute(
    inquiry = str_c("ml_", recode_values(Format, "Change" ~ "change", "Change + level" ~ "change_level", "Counterfactual" ~ "cf"), "_", key, "_", p),
    method = "ML", published_estimate = estimate, published_se = std.error
  )
published_sub <-
  bind_rows(
    read_csv(file.path(maintained, "figure_3a_reporting_any_change.csv"), show_col_types = FALSE) |> mutate(kind = "any"),
    read_csv(file.path(maintained, "figure_3b_level_question_effects.csv"), show_col_types = FALSE) |> mutate(kind = "mean")
  ) |>
  filter(Party %in% parties, str_replace_all(topic, "\n", " ") %in% topics$topic) |>
  transmute(inquiry = str_c(kind, "_", topic_key[str_replace_all(topic, "\n", " ")], "_", str_to_lower(Party)), method = "Sub",
    published_estimate = estimate, published_se = std.error)
published <- bind_rows(published_ate, published_ml, published_sub)

real <- reduce(unclass(design)[5:length(design)], `+`, .init = declare_model(data = dat))
real_data_check <-
  draw_estimates(real) |>
  as_tibble() |>
  mutate(method = str_extract(estimator, "[A-Za-z]+$")) |>
  select(inquiry, method, declared_estimate = estimate, declared_se = std.error) |>
  left_join(published, by = c("inquiry", "method")) |>
  mutate(reproduces = abs(declared_estimate - published_estimate) < 1e-8 & abs(declared_se - published_se) < 1e-8) |>
  select(inquiry, method, published_estimate, declared_estimate, published_se, declared_se, reproduces)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
real_data_check |> summarize(estimators = n(), published = sum(!is.na(published_estimate)), reproduced = sum(reproduces, na.rm = TRUE), .by = method) |> print()
stopifnot(nrow(published) == sum(!is.na(real_data_check$published_estimate)))

# Arms: the declared sample against the paper's counts ----
arm_check <- dat |> summarize(respondents = n(), .by = arm)
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check)

# Assignment: realized arm sizes against the designed shares ----
source("R/assignment.R")
assignment_check <- assignment_procedure(count(dat, arm, name = "n") |> mutate(prob = 1 / 4))
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)

# Support: potential outcomes off their support ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes, by block ----
fidelity_check <-
  bind_rows(
    check_fidelity(level_sets, level_data, level_outcomes, "info", support = support) |> mutate(block = "level"),
    check_fidelity(format_sets, format_data, format_outcomes, "fmt", support = support) |> mutate(block = "format")
  )
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
fidelity_check |> summarize(across(c(sd_ratio), list(min = min, max = max)), .by = c(block, model)) |> print(n = Inf)

# Item nonresponse and donors: how much of each block's columns the data answer ----
# `asked` counts respondent-topic cells in the block's formats; `missing` those with no answer (held
# fixed across arms); `donors` the respondents outside the block, whose columns are a donor's copy.
cf_arms <- c("cf_treatment", "cf_control")
nonresponse_check <- tribble(
  ~block, ~outcome, ~formats, ~respondents, ~asked, ~missing, ~donors,
  "level", "Y", "cf_treatment, cf_control", sum(dat$arm %in% cf_arms), sum(dat$arm %in% cf_arms) * nrow(topics),
    sum(is.na(select(filter(dat, arm %in% cf_arms), starts_with("Y_")))), sum(!dat$arm %in% cf_arms),
  "level", "tau", "cf_treatment, cf_control", sum(dat$arm %in% cf_arms), sum(dat$arm %in% cf_arms) * nrow(topics),
    sum(is.na(select(filter(dat, arm %in% cf_arms), starts_with("tau_")))), sum(!dat$arm %in% cf_arms),
  "format", "YC", "change, change_level", sum(dat$arm %in% c("change", "change_level")), sum(dat$arm %in% c("change", "change_level")) * nrow(topics),
    sum(is.na(select(filter(dat, arm %in% c("change", "change_level")), starts_with("YC_")))), sum(!dat$arm %in% c("change", "change_level"))
)
write_csv(nonresponse_check, file.path(output_dir, "nonresponse_check.csv"))
print(nonresponse_check)
