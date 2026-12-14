# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment G-1: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/assignment_check.csv, output/weights_check.csv,
# output/arm_check.csv, output/support_check.csv, and output/fidelity_check.csv. Each model's
# diagnosis is saved to output/cells/ as it finishes, and a rerun reads the cells it finds there
# (see diagnose_each()).

source("studies/baxter-king_etal_2025_study_g1/data.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/baxter-king_etal_2025_study_g1/schedules.R")

# Diagnosis ----
# Thirteen schedules of 30,751 rows are too large to copy into every design, so each model is
# diagnosed with only its own schedule in scope (diagnose_each() in R/model_set.R).
source("studies/baxter-king_etal_2025_study_g1/design.R")
sims <- as.numeric(Sys.getenv("BK_G1_SIMS", "500"))
smoke <- Sys.getenv("BK_G1_SMOKE", "") != ""
run_schedules <- if (smoke) schedules[c("Sharp null", "Copula OLS, rho = 1", "Ex ante, effect = 0.04, slope = 0.04")] else schedules
if (smoke) output_dir <- file.path(Sys.getenv("BK_G1_SMOKE"), "output")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
diagnosands <- diagnose_model_set(NULL, run_schedules, models, output_dir, sims = sims, po_pattern = "^Y_Z_",
  design_file = "studies/baxter-king_etal_2025_study_g1/design.R")

# The site reads one estimator per inquiry and method, labeled "<inquiry> <method>" ----
# A step's label is "<method>, <detail>" (the method is the text before the first comma). The
# conditional-effects step returns five terms: the two equivalence tests are rows of the same
# fit (the p-value is the larger of two one-sided tests), so their method is the test's band.
method_of <- function(estimator, term) {
  case_when(term == "dic_eq5" ~ "equivalence 5", term == "dic_eq10" ~ "equivalence 10", .default = str_remove(estimator, ",.*"))
}
diagnosands <-
  read_csv(file.path(output_dir, "diagnosands.csv"), show_col_types = FALSE) |>
  mutate(estimator = str_c(inquiry, " ", method_of(estimator, term)), sims = sims)
write_csv(diagnosands, file.path(output_dir, "diagnosands.csv"))
print(diagnosands, n = Inf, width = Inf)
estimate_quantiles <-
  read_rds(file.path(output_dir, "diagnosis.rds"))$simulations_df |>
  as_tibble() |>
  mutate(design = model, estimator = str_c(inquiry, " ", method_of(estimator, term))) |>
  summarize(
    estimand = mean(estimand), mean_estimate = mean(estimate),
    q025 = quantile(estimate, 0.025, na.rm = TRUE), q975 = quantile(estimate, 0.975, na.rm = TRUE),
    sims = n(), .by = c(design, inquiry, estimator, term)
  )
write_csv(estimate_quantiles, file.path(output_dir, "estimate_quantiles.csv"))
if (smoke) quit(save = "no")

# Assignment: what the realized arm sizes say about the procedure ----
assignment_check <- assignment_procedure(tibble(n = as.numeric(table(dat$Z)), prob = 0.5))
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)

# Real data: the declared estimators on the observed outcomes ----
# The maintained reproduction prints Table 2 (the weighted Lin effect and its HC1 standard
# error), Figure 3's full-sample weighted difference in means (in points), and the equivalence
# table's conditional effects, their difference, and the two one-sided tests' p-values.
# G-1 is the June 2021 file (w6): the deposit's own equivalence table labels w6 and w7 the
# other way round, and the maintained reproduction corrects it.
maintained <- "~/git_projects/active_maintenance/baxter-king_etal_2025/maintained/output"
table_2 <- read_csv(file.path(maintained, "table_2_guidance_experiments.csv"), show_col_types = FALSE) |> filter(str_detect(experiment, "G-1"), term == "treat")
figure_3 <- read_csv(file.path(maintained, "figure_3_cdc_mask_guidance_aces.csv"), show_col_types = FALSE) |> filter(subgroup == "Full sample")
equivalence <- read_csv(file.path(maintained, "text_equivalence_claims.csv"), show_col_types = FALSE) |> filter(experiment == "G-1")
published <-
  tribble(
    ~quantity, ~inquiry, ~method, ~published_estimate, ~published_se, ~published_p,
    "Table 2, treatment", "ate", "Lin", table_2$estimate, table_2$std.error, table_2$p.value,
    "Figure 3, full sample DIM", "ate", "DIM", filter(figure_3, estimator == "DIM")$estimate / 100, filter(figure_3, estimator == "DIM")$std.error / 100, filter(figure_3, estimator == "DIM")$p.value,
    "Equivalence table, Democrats", "cate_dem", "Lin", equivalence$cate_dem, equivalence$se_dem, NA,
    "Equivalence table, Republicans", "cate_rep", "Lin", equivalence$cate_rep, equivalence$se_rep, NA,
    "Equivalence table, difference", "dic", "Lin", equivalence$dic, equivalence$se_dic, equivalence$p_dic,
    "Equivalence table, 5 points", "dic", "equivalence 5", equivalence$dic, equivalence$se_dic, equivalence$eq_p_5pp,
    "Equivalence table, 10 points", "dic", "equivalence 10", equivalence$dic, equivalence$se_dic, equivalence$eq_p_10pp
  )

real_dat <- mutate(dat, T = as.numeric(Z == "treatment"))
real <- reduce(unclass(design)[5:length(design)], `+`, .init = declare_model(data = real_dat))
declared <-
  draw_estimates(real) |>
  as_tibble() |>
  mutate(method = method_of(estimator, term)) |>
  select(inquiry, method, declared_estimate = estimate, declared_se = std.error, declared_p = p.value)

real_data_check <-
  published |>
  left_join(declared, by = c("inquiry", "method")) |>
  mutate(
    reproduces = abs(declared_estimate - published_estimate) < 1e-8 & abs(declared_se - published_se) < 1e-8 &
      (is.na(published_p) | abs(declared_p - published_p) < 1e-8)
  )
stopifnot(nrow(real_data_check) == nrow(published))
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)

# The unweighted estimators and the difference in means, on the real data ----
real_data_alternatives <- declared |> filter(method %in% c("DIM", "Lin unweighted", "DIM unweighted"))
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
  summarize(n = n(), sum_weights = sum(weights), mean_unweighted = mean(Y), mean_weighted = weighted.mean(Y, weights), .by = c(Z, party))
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
