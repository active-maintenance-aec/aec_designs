# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment G-2: variations for a future design ----
# Run from the repository root. Holds five models fixed: no effect, which gives the size of the
# heterogeneity test and of every interval; ex ante effect of 0.04 common to all eight
# mandate cells (about the mean of the published cell effects, 0.045), which traces out power for
# an effect that is the same in every activity; the ex ante model in which the effect differs
# across activities (published activity effects, mean 0.047), under which the differences between
# activities, and so the heterogeneity test, have power above size; and two ex post models with
# heterogeneous effects, Copula OLS and Forest at rho = 0, whose standard errors check the
# estimators. Every estimator relies on random assignment and on the weights being fixed
# attributes of the respondents, so no model is built to make one fail, except for the unweighted
# estimators, which target the unweighted effect and fail under the ex post models, where effects
# vary with party ID and the weights correct for it. A follow-up would pool the two versions of
# each vignette and report four activity effects and the test of whether they differ, so the
# inquiries are the weighted activity effects (`ate_<activity>`), the weighted effect of one
# version (`ate_<activity>_solo`, which a one-version design can answer), and the standard
# deviation of the four activity effects (`sd_activity`), judged by the paper's Wald test. The
# estimators for an activity effect are the paper's weighted Lin, the weighted difference in
# means, and the unweighted Lin (whose target is the unweighted effect). Each estimator is fit on
# the units its inquiry covers. Varies the number of respondents (5,000 to 80,000; the realized
# sample is 10,275), the share assigned to the mandate (0.25 against the as-run 0.5), and the
# number of versions fielded (the as-run two against one, the solo version only, which keeps all
# the respondents in four cells). The realized respondents are a finite population, so every
# variation (the original N included) resamples rows from the completed schedule with
# replacement, weights and all. The as-run assignment, independent draws of mandate, activity, and
# version, is defined for any N, so the baseline variation is the design as run. Blocking is not
# varied (see the page: the paper's covariates narrow the standard error of an activity effect
# by only a few percent on the real data). The number of activities is not varied (the test needs
# more than one, and the as-run four are the paper's). Each design's diagnosands are written to
# output/cells/ as it finishes, and a rerun reads the cells it finds there (delete the folder
# after any change to the design). Writes output/variations.csv. With VARIATIONS_RECHECK=1 it
# reruns the zero-effect model over the first three sample sizes (the larger ones cost hours) at 2,000 simulations and writes
# output/variations_size_recheck.csv instead. BK_G2_SMOKE=<dir> diagnoses the first and last
# designs only, into <dir>.

source("studies/baxter-king_etal_2025_study_g2/data.R")

library(future)
plan(multisession, workers = 3)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/baxter-king_etal_2025_study_g2/schedules.R")
check <- check_schedules(schedules, output_dir, "^Y_cell_")
print(check)
stopifnot(max(check$max_difference) == 0, sum(check$na_mismatch) == 0)

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = 0.04, slope = 0",
  "Ex ante, activities differ, effect = 0.047", "Copula OLS, rho = 0", "Forest, rho = 0")
stopifnot(all(variation_models %in% models$design))
schedules <- map(schedules[variation_models], \(s) select(s, weights, pid_7, race, age, gender, income, education, worried, risk_month, risk_comparative, risk_lifetime, flu_shot,
  matches("^Y_cell_")))

# The paper's heterogeneity test, as in design.R ----
heterogeneity_test <- function(data) {
  restricted <- estimatr::lm_robust(Y ~ Z + activity + pid_7 + Z * pid_7 + activity * pid_7, data = data, weights = weights)
  unrestricted <- estimatr::lm_robust(Y ~ Z + activity + pid_7 + Z * activity + Z * pid_7 + activity * pid_7 + Z * activity * pid_7,
    data = data, weights = weights)
  wald <- lmtest::waldtest(restricted, unrestricted)
  data.frame(estimate = NA_real_, std.error = NA_real_, statistic = wald$Chisq[2], p.value = wald$`Pr(>Chisq)`[2], df = wald$Df[2])
}

# The design, with the number of respondents, the mandate share, and the versions fielded as parameters ----
model <- variation_models[1]
n <- 10275
share <- 0.5
k_versions <- 2

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    ate_concert = weighted.mean((Y_cell_mandate_concert_friend + Y_cell_mandate_concert_solo) / 2 - (Y_cell_control_concert_friend + Y_cell_control_concert_solo) / 2, weights),
    ate_restaurant = weighted.mean((Y_cell_mandate_restaurant_friend + Y_cell_mandate_restaurant_solo) / 2 - (Y_cell_control_restaurant_friend + Y_cell_control_restaurant_solo) / 2, weights),
    ate_team = weighted.mean((Y_cell_mandate_team_friend + Y_cell_mandate_team_solo) / 2 - (Y_cell_control_team_friend + Y_cell_control_team_solo) / 2, weights),
    ate_trip = weighted.mean((Y_cell_mandate_trip_friend + Y_cell_mandate_trip_solo) / 2 - (Y_cell_control_trip_friend + Y_cell_control_trip_solo) / 2, weights),
    ate_concert_solo = weighted.mean(Y_cell_mandate_concert_solo - Y_cell_control_concert_solo, weights),
    ate_restaurant_solo = weighted.mean(Y_cell_mandate_restaurant_solo - Y_cell_control_restaurant_solo, weights),
    ate_team_solo = weighted.mean(Y_cell_mandate_team_solo - Y_cell_control_team_solo, weights),
    ate_trip_solo = weighted.mean(Y_cell_mandate_trip_solo - Y_cell_control_trip_solo, weights),
    sd_activity = {
      effects <- c(
        weighted.mean((Y_cell_mandate_concert_friend + Y_cell_mandate_concert_solo) / 2 - (Y_cell_control_concert_friend + Y_cell_control_concert_solo) / 2, weights),
        weighted.mean((Y_cell_mandate_restaurant_friend + Y_cell_mandate_restaurant_solo) / 2 - (Y_cell_control_restaurant_friend + Y_cell_control_restaurant_solo) / 2, weights),
        weighted.mean((Y_cell_mandate_team_friend + Y_cell_mandate_team_solo) / 2 - (Y_cell_control_team_friend + Y_cell_control_team_solo) / 2, weights),
        weighted.mean((Y_cell_mandate_trip_friend + Y_cell_mandate_trip_solo) / 2 - (Y_cell_control_trip_friend + Y_cell_control_trip_solo) / 2, weights)
      )
      sqrt(mean((effects - mean(effects))^2))
    }
  ) +
  declare_assignment(
    Z = simple_ra(N, prob = share, conditions = c("control", "mandate")),
    activity = simple_ra(N, conditions = c("concert", "restaurant", "team", "trip")),
    version = simple_ra(N, conditions = c("solo", "friend")[seq_len(k_versions)])
  ) +
  declare_measurement(
    cell = str_c(Z, "_", activity, "_", version),
    Y = reveal_outcomes(Y ~ cell),
    T_mandate = as.numeric(Z == "mandate")
  ) +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = activity == "concert",
    term = "T_mandate", inquiry = "ate_concert", label = "ate_concert Lin") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = activity == "restaurant",
    term = "T_mandate", inquiry = "ate_restaurant", label = "ate_restaurant Lin") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = activity == "team",
    term = "T_mandate", inquiry = "ate_team", label = "ate_team Lin") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = activity == "trip",
    term = "T_mandate", inquiry = "ate_trip", label = "ate_trip Lin") +
  declare_estimator(Y ~ T_mandate, .method = lm_robust, weights = weights, se_type = "HC1", subset = activity == "concert",
    term = "T_mandate", inquiry = "ate_concert", label = "ate_concert DIM") +
  declare_estimator(Y ~ T_mandate, .method = lm_robust, weights = weights, se_type = "HC1", subset = activity == "restaurant",
    term = "T_mandate", inquiry = "ate_restaurant", label = "ate_restaurant DIM") +
  declare_estimator(Y ~ T_mandate, .method = lm_robust, weights = weights, se_type = "HC1", subset = activity == "team",
    term = "T_mandate", inquiry = "ate_team", label = "ate_team DIM") +
  declare_estimator(Y ~ T_mandate, .method = lm_robust, weights = weights, se_type = "HC1", subset = activity == "trip",
    term = "T_mandate", inquiry = "ate_trip", label = "ate_trip DIM") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = activity == "concert",
    term = "T_mandate", inquiry = "ate_concert", label = "ate_concert Lin unweighted") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = activity == "restaurant",
    term = "T_mandate", inquiry = "ate_restaurant", label = "ate_restaurant Lin unweighted") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = activity == "team",
    term = "T_mandate", inquiry = "ate_team", label = "ate_team Lin unweighted") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = activity == "trip",
    term = "T_mandate", inquiry = "ate_trip", label = "ate_trip Lin unweighted") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = activity == "concert" & version == "solo",
    term = "T_mandate", inquiry = "ate_concert_solo", label = "ate_concert_solo Lin") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = activity == "restaurant" & version == "solo",
    term = "T_mandate", inquiry = "ate_restaurant_solo", label = "ate_restaurant_solo Lin") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = activity == "team" & version == "solo",
    term = "T_mandate", inquiry = "ate_team_solo", label = "ate_team_solo Lin") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = activity == "trip" & version == "solo",
    term = "T_mandate", inquiry = "ate_trip_solo", label = "ate_trip_solo Lin") +
  declare_estimator(handler = label_estimator(heterogeneity_test), inquiry = "sd_activity", label = "sd_activity Wald test")

# Diagnosis ----
# Vary one axis at a time from the baseline, each under every held model. diagnosands_df
# drops a parameter that a redesign() did not vary, so the defaults are filled after binding.
recheck <- Sys.getenv("VARIATIONS_RECHECK") == "1"
sims <- if (recheck) 2000 else as.numeric(Sys.getenv("BK_G2_SIMS", "500"))
sizes <- c(5000, 10275, 20000, 40000, 80000)
by_n <- redesign(variation, model = if (recheck) variation_models[1] else variation_models, n = if (recheck) sizes[1:3] else sizes)
by_share <- redesign(variation, model = variation_models, share = 0.25)
by_versions <- redesign(variation, model = variation_models, k_versions = 1)
all_designs <- if (recheck) by_n else c(by_n, by_share, by_versions)
stopifnot(length(all_designs) == if (recheck) 3 else length(variation_models) * (length(sizes) + 2))

# A smoke run (BK_G2_SMOKE names a scratch folder) diagnoses the first and last designs only.
smoke <- Sys.getenv("BK_G2_SMOKE", "") != ""
if (smoke) {
  all_designs <- all_designs[c(1, length(all_designs))]
  output_dir <- Sys.getenv("BK_G2_SMOKE")
}
cell_dir <- file.path(output_dir, "cells")
dir.create(cell_dir, showWarnings = FALSE, recursive = TRUE)
cells <- imap(unname(all_designs), \(design, i) {
  path <- file.path(cell_dir, str_c(if (recheck) "recheck_" else "variations_", sims, "_", str_pad(i, 3, pad = "0"), ".rds"))
  if (file.exists(path)) return(read_rds(path))
  message(Sys.time(), " design ", i, " of ", length(all_designs))
  diagnosands_df <- as_tibble(diagnose_design(design, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)
  write_rds(diagnosands_df, path)
  diagnosands_df
})

# The model's parameters are columns joined from models.csv, so a page never parses a model label.
models <- read_csv(file.path("studies/baxter-king_etal_2025_study_g2/output", "models.csv"), show_col_types = FALSE)
variations <-
  cells |>
  list_rbind() |>
  # A recheck varies n only, and a cell drops any parameter its redesign() did not vary.
  bind_rows(tibble(n = numeric(), share = numeric(), k_versions = numeric())) |>
  mutate(
    method = str_remove(estimator, str_c("^", inquiry, " ")),
    n = replace_na(n, 10275),
    share = replace_na(share, 0.5),
    k_versions = replace_na(k_versions, 2),
    sims = sims
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, share, k_versions, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
write_csv(variations, file.path(output_dir, if (recheck) "variations_size_recheck.csv" else "variations.csv"))
print(variations, n = Inf, width = Inf)
