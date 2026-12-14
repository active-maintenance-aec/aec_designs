# Guess and Coppock (2020), Study 2: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/arm_check.csv, output/assignment_check.csv, output/pre_post_check.csv,
# output/support_check.csv, and output/fidelity_check.csv.
# GC2_SMOKE=<folder> runs three models for a few simulations into <folder>/output and stops.

source("studies/guess_coppock_2020_study_2/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/guess_coppock_2020_study_2/schedules.R")

# Diagnosis ----
source("studies/guess_coppock_2020_study_2/design.R")
sims <- as.numeric(Sys.getenv("GC2_SIMS", "500"))
smoke <- Sys.getenv("GC2_SMOKE", "") != ""
if (smoke) {
  schedules <- schedules[c("Sharp null", "Copula OLS, rho = 0", "Ex ante, ProYoung_ProOld arm, effect = 0.2, slope = 0")]
  output_dir <- file.path(Sys.getenv("GC2_SMOKE"), "output")
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
}
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = sims, po_pattern = "^(amount_T2|favor_T2_recode)_Z_")
# The site reads one estimator per inquiry and method, labeled "<inquiry> <method>" ----
# Each step serves two inquiries (one per information arm), so the outputs are relabeled from the
# step's label ("Unadjusted, amount, opponents") and the row's inquiry; no row is merged.
for (file in c("diagnosands.csv", "estimate_quantiles.csv")) {
  path <- file.path(output_dir, file)
  read_csv(path, show_col_types = FALSE) |> mutate(estimator = str_c(inquiry, " ", str_remove(estimator, ",.*"))) |> write_csv(path)
}
diagnosands <- read_csv(file.path(output_dir, "diagnosands.csv"), show_col_types = FALSE)
print(count(diagnosands, design), n = Inf)
print(count(diagnosands, estimator), n = Inf)
if (smoke) quit(save = "no")

# Real data: the declared estimators on the observed outcomes ----
# Table 5 (the amount) and Table 6 (the favor item): lm_robust (HC2) of each outcome on the
# positive-information indicator, the negative-information indicator, and the placebo indicator,
# within each group, without covariates and with them. The maintained replication's outputs are the
# published numbers: its Table 5 matches the printed table, and its Table 6 is the deposit's own
# favor models, because the printed Table 6 repeats Table 5. The "T1 outcomes" estimators are not in
# the paper. The two information coefficients come through the declared estimators; the placebo
# coefficient is not an inquiry, so it is refit from the same formula and compared to the tables too.
maintained <- "~/git_projects/active_maintenance/guess_coppock_2020/maintained/output"
published <-
  bind_rows(
    read_csv(file.path(maintained, "table_5_study2_amount.csv"), show_col_types = FALSE),
    read_csv(file.path(maintained, "table_6_study2_favor.csv"), show_col_types = FALSE)
  ) |>
  filter(term_label %in% c("Pos. Info (0 to 1)", "Neg. Info (0 to 1)", "Condition: Placebo")) |>
  transmute(
    outcome = if_else(str_starts(outcome, "amount"), "amount", "favor"),
    term = case_when(term_label == "Pos. Info (0 to 1)" ~ "pos", term_label == "Neg. Info (0 to 1)" ~ "neg", .default = "placebo"),
    method = if_else(str_detect(group, "No Covariates"), "Unadjusted", "Covariates"),
    group = case_when(str_starts(group, "Opponents") ~ "opponent", str_starts(group, "Moderates") ~ "moderate", .default = "proponent"),
    published_estimate = estimate, published_se = std.error, published_n = N
  )

real <- reduce(unclass(design)[5:length(design)], `+`, .init = declare_model(data = dat))
real_estimates <-
  draw_estimates(real) |>
  as_tibble() |>
  mutate(method = str_remove(estimator, ",.*")) |>
  select(-outcome, -term) |>
  separate_wider_delim(inquiry, "_", names = c("outcome", "term", "group")) |>
  select(outcome, term, group, method, estimate, std.error)
group_codes <- c(opponent = "con_raise", moderate = "inconsistent_raise", proponent = "pro_raise")
real_placebo <-
  expand_grid(kind = c("amount", "favor"), grp = names(group_codes), method = c("Unadjusted", "Covariates")) |>
  pmap(\(kind, grp, method) {
    y <- if (kind == "amount") "amount_T2" else "favor_T2_recode"
    rhs <- str_c("positive_information + negative_information + placebo", if_else(method == "Unadjusted", "", str_c(" + ", str_c(covariates_published, collapse = " + "))))
    d <- dat |> filter(group == group_codes[[grp]]) |> mutate(positive_information = 1 * (Z == "ProYoung_ProOld"), negative_information = 1 * (Z == "ConYoung_ConOld"), placebo = 1 * (Z == "Placebo"))
    fit <- lm_robust(as.formula(str_c(y, " ~ ", rhs)), data = d, se_type = "HC2")
    tidy(fit) |> filter(term == "placebo") |> transmute(outcome = kind, term = "placebo", group = grp, method = method, estimate, std.error)
  }) |>
  list_rbind()
real_data_check <-
  bind_rows(real_estimates, real_placebo) |>
  filter(method %in% c("Unadjusted", "Covariates")) |>
  left_join(published, by = c("outcome", "term", "group", "method")) |>
  mutate(reproduces = abs(estimate - published_estimate) < 1e-8 & abs(std.error - published_se) < 1e-8) |>
  select(outcome, term, group, method, published_estimate, declared_estimate = estimate, published_se, declared_se = std.error, reproduces) |>
  arrange(outcome, group, method, term)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)

# The printed Table 5 against the declared amount estimates, at the table's two decimals ----
# Table 6 as printed repeats Table 5, so it is compared with nothing here; the claims file of the
# maintained replication holds the printed values of Table 5 for opponents and proponents (and,
# under the Table 6 labels that repeat it, for moderates).
claims <- read_csv("~/git_projects/active_maintenance/guess_coppock_2020/ground_truth/published_claims.csv", show_col_types = FALSE)
printed <-
  claims |>
  filter(str_detect(claim_id, "^study2_(opp|pro|favor_opp|favor_mod|favor_pro)_(pos|neg)_(unadj|adj)$")) |>
  transmute(
    group = case_when(str_detect(claim_id, "opp") ~ "opponent", str_detect(claim_id, "mod") ~ "moderate", .default = "proponent"),
    term = if_else(str_detect(claim_id, "_pos_"), "pos", "neg"),
    method = if_else(str_detect(claim_id, "_unadj$"), "Unadjusted", "Covariates"),
    printed_estimate = as.numeric(value_paper),
    from_table = if_else(str_detect(claim_id, "favor"), "Table 6 (repeats Table 5)", "Table 5")
  )
printed_check <-
  real_data_check |>
  filter(outcome == "amount", term %in% c("pos", "neg")) |>
  inner_join(printed, by = c("group", "term", "method")) |>
  mutate(matches_printed = round(declared_estimate, 2) == printed_estimate) |>
  select(group, term, method, printed_estimate, declared_estimate, from_table, matches_printed) |>
  arrange(group, method, term)
write_csv(printed_check, file.path(output_dir, "printed_check.csv"))
print(printed_check, n = Inf)

# The three declared estimators side by side on the real data: what the pre-treatment items buy ----
real_data_t1 <- arrange(real_estimates, outcome, group, term, method)
write_csv(real_data_t1, file.path(output_dir, "real_data_t1.csv"))
print(real_data_t1, n = Inf)

# Arms: the declared sample against Table 4, by group ----
arm_check <-
  bind_rows(
    dat |> count(Z, group) |> mutate(sample = "declared sample (all rows)"),
    dat |> count(Z, group = factor("all")) |> mutate(sample = "declared sample (all rows)")
  ) |>
  mutate(Z = as.character(Z), group = as.character(group)) |>
  arrange(Z, group) |>
  as_tibble()
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check, n = Inf)

# Pre-treatment correlations: what an adjustment can buy ----
pre_post <-
  bind_rows(
    dat |> mutate(grp = "all"),
    dat |> mutate(grp = as.character(group))
  ) |>
  summarize(amount = cor(amount_T1, amount_T2), favor = cor(favor_T1_recode, favor_T2_recode), n = n(), .by = grp)
write_csv(pre_post, file.path(output_dir, "pre_post_check.csv"))
print(pre_post)

# Assignment procedure: the arm sizes against the designed shares ----
# The paper, the instrument, and the code are silent, so assignment_procedure() decides: on the 13
# conditions against equal thirteenths (the design's 12 ordered pairs and the placebo), and on the
# seven types against their shares of the 13 (one for the placebo, two for each other type). The
# 13-way test is the one that decides; the seven-way test is a pooling of it.
source("R/assignment.R")
assignment_check <-
  bind_rows(
    dat |> count(arm = condition, name = "n") |> mutate(prob = 1 / 13) |> assignment_procedure() |> mutate(sizes = "13 conditions, equal thirteenths"),
    dat |> count(arm = Z, name = "n") |> mutate(prob = c(1, 2, 2, 2, 2, 2, 2)[as.integer(arm)] / 13) |> assignment_procedure() |> mutate(sizes = "7 types, shares of thirteen")
  )
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)
condition_check <-
  dat |>
  count(condition, Z, name = "n") |>
  mutate(condition = as.integer(condition), expected = nrow(dat) / 13) |>
  arrange(condition)
write_csv(condition_check, file.path(output_dir, "condition_check.csv"))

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
