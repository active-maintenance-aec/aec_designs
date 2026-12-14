# Guess and Coppock (2020), Study 3: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/arm_check.csv, output/support_check.csv, and output/fidelity_check.csv.
# GC3_SMOKE=<folder> runs three models for a few simulations into <folder>/output and stops.

source("studies/guess_coppock_2020_study_3/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/guess_coppock_2020_study_3/schedules.R")

# Diagnosis ----
source("studies/guess_coppock_2020_study_3/design.R")
sims <- as.numeric(Sys.getenv("GC3_SIMS", "500"))
smoke <- Sys.getenv("GC3_SMOKE", "") != ""
if (smoke) {
  schedules <- schedules[c("Sharp null", "Copula OLS, rho = 0", "Ex ante, persuasion, effect = 0.2, slope = 0")]
  output_dir <- file.path(Sys.getenv("GC3_SMOKE"), "output")
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
}
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = sims, po_pattern = "^(support|deter)_recode_T2_Z_")
# The site reads one estimator per inquiry and method, labeled "<inquiry> <method>" ----
# Each step serves two inquiries (one per count), so the outputs are relabeled from the step's
# label ("Unadjusted, support, opponents") and the row's inquiry; no row is merged.
for (file in c("diagnosands.csv", "estimate_quantiles.csv")) {
  path <- file.path(output_dir, file)
  read_csv(path, show_col_types = FALSE) |> mutate(estimator = str_c(inquiry, " ", str_remove(estimator, ",.*"))) |> write_csv(path)
}
diagnosands <- read_csv(file.path(output_dir, "diagnosands.csv"), show_col_types = FALSE)
print(count(diagnosands, design), n = Inf)
print(count(diagnosands, estimator), n = Inf)
if (smoke) quit(save = "no")

# Real data: the declared estimators on the observed outcomes ----
# Tables 8 and 9: lm_robust (HC2) of each outcome on the pro count, the con count, and the Null
# Null indicator within proponents and opponents, without covariates and with them. The "T1
# outcomes" estimators are not in the paper. The pro and con coefficients come through the
# declared estimators; the Null Null coefficient is not an inquiry, so it is refit from the same
# formula and compared to the tables too.
maintained <- "~/git_projects/active_maintenance/guess_coppock_2020/maintained/output"
published <-
  bind_rows(
    read_csv(file.path(maintained, "table_8_study3_support.csv"), show_col_types = FALSE),
    read_csv(file.path(maintained, "table_9_study3_deterrence.csv"), show_col_types = FALSE)
  ) |>
  filter(term_label %in% c("Positive Information (0 to 2)", "Negative Information (0 to 2)", "Condition: Null Null")) |>
  transmute(
    outcome = if_else(str_starts(outcome, "support"), "support", "deter"),
    term = case_when(term_label == "Positive Information (0 to 2)" ~ "pos", term_label == "Negative Information (0 to 2)" ~ "neg", .default = "nn"),
    method = if_else(str_detect(group, "No Covariates"), "Unadjusted", "Covariates"),
    group = if_else(str_detect(group, "Opponents"), "opponent", "proponent"),
    published_estimate = estimate, published_se = std.error
  )

real <- reduce(unclass(design)[5:length(design)], `+`, .init = declare_model(data = dat))
real_estimates <-
  draw_estimates(real) |>
  as_tibble() |>
  mutate(method = str_remove(estimator, ",.*")) |>
  select(-outcome, -term) |>
  separate_wider_delim(inquiry, "_", names = c("outcome", "term", "group")) |>
  select(outcome, term, group, method, estimate, std.error)
real_nn <-
  expand_grid(kind = c("support", "deter"), group = c("opponent", "proponent"), method = c("Unadjusted", "Covariates")) |>
  pmap(\(kind, group, method) {
    y <- if (kind == "support") "support_recode_T2" else "deter_recode_T2"
    rhs <- str_c('I((Z == "PN") + 2 * (Z == "PP")) + I((Z == "CN") + 2 * (Z == "CC")) + I(Z == "NN")', if_else(method == "Unadjusted", "", str_c(" + ", str_c(covariates_published, collapse = " + "))))
    fit <- lm_robust(as.formula(str_c(y, " ~ ", rhs)), data = filter(dat, pro == (group == "proponent")), se_type = "HC2")
    tidy(fit) |> filter(term == 'I(Z == "NN")TRUE') |> transmute(outcome = kind, term = "nn", group = group, method = method, estimate, std.error)
  }) |>
  list_rbind()
real_data_check <-
  bind_rows(real_estimates, real_nn) |>
  filter(method %in% c("Unadjusted", "Covariates")) |>
  left_join(published, by = c("outcome", "term", "group", "method")) |>
  mutate(reproduces = abs(estimate - published_estimate) < 1e-8 & abs(std.error - published_se) < 1e-8) |>
  select(outcome, term, group, method, published_estimate, declared_estimate = estimate, published_se, declared_se = std.error, reproduces) |>
  arrange(outcome, group, method, term)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)

# The three declared estimators side by side on the real data: what the pre-treatment outcomes buy ----
real_data_t1 <- arrange(real_estimates, outcome, group, term, method)
write_csv(real_data_t1, file.path(output_dir, "real_data_t1.csv"))
print(real_data_t1, n = Inf)

# Arms: the declared sample against the paper's counts ----
arm_check <-
  bind_rows(
    dat |> summarize(sample = "declared sample (a group)", rows = n(), opponents = sum(pro == 0), proponents = sum(pro == 1), .by = Z) |> mutate(Z = as.character(Z)),
    study_3 |> summarize(sample = "deposit (Table 7)", rows = n(), opponents = sum(pro == 0, na.rm = TRUE), proponents = sum(pro == 1, na.rm = TRUE), .by = condition_factor) |>
      transmute(Z = as.character(condition_factor), sample, rows, opponents, proponents)
  ) |>
  arrange(sample, Z) |>
  as_tibble()
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check, n = Inf)

# Pre-treatment correlations and the arm contrasts the coefficients are not ----
# The pre-treatment outcomes predict the post-treatment ones, which is what an adjustment buys.
# The pro coefficient is a slope in readings estimated from PC, PN, and PP (with the intercept it
# shares with the con slope), not a contrast of two arms: it is set beside (PP - NN) / 2 and
# (PP - PC) / 2 on the observed arm means, and the con coefficient beside (CC - NN) / 2 and
# (CC - PC) / 2.
pre_post <-
  bind_rows(
    dat |> mutate(group = "all") ,
    dat |> mutate(group = if_else(pro == 1, "proponents", "opponents"))
  ) |>
  summarize(support = cor(support_recode_T1, support_recode_T2), deter = cor(deter_recode_T1, deter_recode_T2), n = n(), .by = group)
write_csv(pre_post, file.path(output_dir, "pre_post_check.csv"))
print(pre_post)
arm_means <-
  dat |>
  pivot_longer(c(support_recode_T2, deter_recode_T2), names_to = "outcome", values_to = "y") |>
  mutate(outcome = if_else(str_starts(outcome, "support"), "support", "deter"), group = if_else(pro == 1, "proponent", "opponent")) |>
  summarize(mean = mean(y), .by = c(outcome, group, Z)) |>
  pivot_wider(names_from = Z, values_from = mean) |>
  mutate(
    pos_half_PP_minus_NN = (PP - NN) / 2, pos_half_PP_minus_PC = (PP - PC) / 2,
    neg_half_CC_minus_NN = (CC - NN) / 2, neg_half_CC_minus_PC = (CC - PC) / 2
  ) |>
  left_join(
    real_estimates |> filter(method == "Unadjusted") |> select(outcome, group, term, estimate) |> pivot_wider(names_from = term, values_from = estimate, names_prefix = "coef_"),
    by = c("outcome", "group")
  )
write_csv(arm_means, file.path(output_dir, "arm_means.csv"))
print(arm_means, width = Inf)

# Assignment procedure: the arm sizes against equal sixths ----
# The paper, the instrument, and the code are silent, so assignment_procedure() decides, on the
# declared sample's arm sizes and on Table 7's (which include the four respondents with no group).
source("R/assignment.R")
assignment_check <-
  bind_rows(
    dat |> count(arm = Z, name = "n") |> mutate(prob = 1 / 6) |> assignment_procedure() |> mutate(sizes = "declared sample (682)"),
    study_3 |> count(arm = condition_factor, name = "n") |> mutate(prob = 1 / 6) |> assignment_procedure() |> mutate(sizes = "deposit, Table 7 (686)")
  )
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)

# Support: potential outcomes off their support ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, outcomes, "Z", support)
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)
