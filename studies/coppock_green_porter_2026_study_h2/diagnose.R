# Coppock, Green, and Porter (2026), Hypotheticals Study 2: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/support_check.csv, output/fidelity_check.csv, and
# output/assignment_check.csv, output/pooled_check.csv.

source("studies/coppock_green_porter_2026_study_h2/data.R")
source("R/assignment.R")

library(future)
plan(multisession, workers = 2)

# Real data: the declared estimators on the observed outcomes ----
# The declared outcome, post-treatment party identification, has a published estimate for each scenario
# contrast (`estimates_post_treatment_outcomes.csv`, overall rows: OLS with fixed effects for
# pre-treatment party identification and batch, HC2). The paper's main results are on the party
# identification respondents report within each scenario (`*_hyp`, `estimates_hypotheticals_study_2.csv`,
# overall rows, same estimator), and it reports two post-treatment indexes. The checks run the declared
# `Published` answer strategy on the observed data with the outcome column swapped for each.
source("studies/coppock_green_porter_2026_study_h2/schedules.R")
source("studies/coppock_green_porter_2026_study_h2/design.R")
real_steps <- unclass(design)[-seq_len(which(map_chr(unclass(design), \(s) attr(s, "step_type")) == "measurement")[1])]
real_run <- \(data) reduce(real_steps, `+`, .init = declare_model(data = data)) |> draw_estimates() |> as_tibble()
scenarios <- c("violence_hyp", "ukraine_hyp", "economy_hyp", "medical_hyp", "guns_hyp", "camps_hyp")
indexes <- c("partisan_evaluation_index_post", "partisan_identification_index_post")
published_post <- read_csv(path.expand(file.path(archive, "maintained/output/estimates_post_treatment_outcomes.csv")), show_col_types = FALSE) |> filter(study == "study_2", pid_7_factor_pre == "Overall")
published_hyp <- read_csv(path.expand(file.path(archive, "maintained/output/estimates_hypotheticals_study_2.csv")), show_col_types = FALSE) |> filter(pid_7_factor_pre == "Overall")
terms <- c(d_dem = "Pro-Democratic hypotheticals", d_rep = "Pro-Republican hypotheticals")
scenario_check <-
  bind_rows(
    real_run(dat) |> mutate(check = "Post-treatment party identification", outcome = "pid_7_post"),
    map(indexes, \(y) real_run(mutate(dat, Y = dat[[y]])) |> mutate(check = "Post-treatment index", outcome = y)) |> list_rbind(),
    map(scenarios, \(y) real_run(mutate(dat, Y = dat[[y]])) |> mutate(check = "Hypothetical party identification", outcome = y)) |> list_rbind()
  ) |>
  filter(estimator == "Published") |>
  mutate(term_label = terms[term])
real_data_check <-
  bind_rows(
    scenario_check |>
      filter(outcome %in% c("pid_7_post", indexes)) |>
      left_join(select(published_post, outcome, term_label = term, published_estimate = estimate, published_se = std.error), by = c("outcome", "term_label")),
    scenario_check |>
      filter(outcome %in% scenarios) |>
      left_join(select(published_hyp, outcome, term_label = term, published_estimate = estimate, published_se = std.error), by = c("outcome", "term_label")),
    real_run(dat) |> filter(estimator == "Lin") |> mutate(check = "No published estimate", outcome = "pid_7_post")
  ) |>
  mutate(
    declared_n = sum(!is.na(dat$Y)),
    reproduces = abs(estimate - published_estimate) < 1e-8 & abs(std.error - published_se) < 1e-8
  ) |>
  select(check, outcome, estimator, inquiry, declared_estimate = estimate, published_estimate, declared_se = std.error, published_se, declared_n, reproduces)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)
stopifnot(all(real_data_check$reproduces, na.rm = TRUE), sum(!is.na(real_data_check$reproduces)) == 18)

# The pooled estimates of Figure C.8: a random-effects (REML) pool of the two studies ----
# The paper pools each scenario's effect on hypothetical party identification across Studies 1 and 2 with
# the random-effects model `metafor::rma.uni` (REML). The check runs Study 1's declared answer strategy
# on Study 1's observed scenario outcomes, pools the two studies' declared estimates and standard errors,
# and compares the pool with `estimates_meta_analysis_hypotheticals.csv` (overall rows). Camps was asked
# only in Study 2, so its pool is Study 2 alone.
h1 <- new.env()
sys.source("studies/coppock_green_porter_2026_study_h1/data.R", envir = h1)
study_estimates <-
  bind_rows(
    map(intersect(scenarios, names(h1$dat)), \(y) real_run(mutate(h1$dat, Y = h1$dat[[y]])) |> filter(estimator == "Published") |> mutate(outcome = y)) |> list_rbind() |> mutate(study = "study_1"),
    map(scenarios, \(y) real_run(mutate(dat, Y = dat[[y]])) |> filter(estimator == "Published") |> mutate(outcome = y)) |> list_rbind() |> mutate(study = "study_2")
  )
published_pool <- read_csv(path.expand(file.path(archive, "maintained/output/estimates_meta_analysis_hypotheticals.csv")), show_col_types = FALSE) |> filter(pid_7_factor_pre == "Overall")
pooled_check <-
  study_estimates |>
  mutate(
    scenario = c(violence_hyp = "Violence", ukraine_hyp = "Ukraine", economy_hyp = "Economy", medical_hyp = "Healthcare", guns_hyp = "Guns", camps_hyp = "Camps")[outcome],
    term = c(d_dem = "Pro-Democratic hypotheticals", d_rep = "Pro-Republican hypotheticals")[term]
  ) |>
  summarize(
    pooled = list(metafor::rma.uni(yi = estimate, sei = std.error, method = "REML", data = pick(everything()))),
    declared_estimate = as.numeric(pooled[[1]]$beta), declared_se = pooled[[1]]$se, studies = n(),
    .by = c(scenario, term)
  ) |>
  select(-pooled) |>
  left_join(select(published_pool, scenario, term, published_estimate = estimate, published_se = std.error), by = c("scenario", "term")) |>
  mutate(reproduces = abs(declared_estimate - published_estimate) < 1e-6 & abs(declared_se - published_se) < 1e-6)
write_csv(pooled_check, file.path(output_dir, "pooled_check.csv"))
print(pooled_check, n = Inf, width = Inf)
stopifnot(nrow(pooled_check) == 12, all(pooled_check$reproduces))

# Assignment procedure: the realized arm sizes against independent draws at 1/3 each, overall and within batch ----
counts <- count(dat, Z, name = "n") |> mutate(prob = 1 / n())
counts_by_batch <- count(dat, block = batch, Z, name = "n") |> mutate(prob = 1 / 3)
assignment_check <-
  bind_rows(
    assignment_procedure(counts) |> mutate(level = "overall", .before = 1),
    assignment_procedure(counts_by_batch) |> mutate(level = "within batch", .before = 1)
  )
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)

# Diagnosis ----
sims <- as.numeric(Sys.getenv("CGP_H2_SIMS", "500"))
if (Sys.getenv("CGP_H2_SMOKE") == "1") schedules <- schedules[c("Sharp null", "Copula OLS, rho = 0", "Ex ante, effect = -0.4, slope = 0")]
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
