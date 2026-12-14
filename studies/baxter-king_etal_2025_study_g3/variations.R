# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment G-3: variations for a future design ----
# Run from the repository root. Holds four models fixed: ex ante effects of 0.015 and 0.03
# on the probability of choosing the more restrictive policy (0.015 is the published effect),
# which trace out power and, at an effect of zero in both parties, the power of the equivalence
# tests (the difference in conditional effects is zero in every ex ante model without a slope),
# and two ex post models with heterogeneous effects, Copula OLS and Forest at rho = 0, whose
# difference in conditional effects is not zero and whose standard errors check the estimators.
# Every estimator relies on random assignment and on the weights being fixed attributes of the
# respondents, so no model is built to make one fail. The inquiries are the weighted average effect
# (`ate`), and the Republican minus Democratic difference in conditional effects (`dic`), judged by
# the paper's two tests, the two-sided test of a zero difference and the equivalence tests at 5 and
# 10 points; a test's power is the share of simulations in which it rejects (for an equivalence
# test, in which it affirms equivalence). The estimators are the paper's weighted Lin and the
# weighted difference in means for `ate`, and the paper's within-party Lin for `dic`. Varies the number of respondents (5,000 to 70,000, past the
# realized size of 32,933) and the share assigned to treatment (0.25 against the as-run 0.5). The realized
# respondents are a finite population, so every variation (the original N included) resamples
# rows from the completed schedule with replacement, weights and all. The as-run assignment,
# simple random assignment at one half, is defined for any N, so the baseline variation is the
# design as run. Blocking is not varied: the paper's covariates (party ID among them) narrow the
# standard error of the weighted effect by 8 percent on the real data (Lin 0.00743
# against 0.00806 for the difference in means), below the 10 percent threshold. Writes output/variations.csv.

source("studies/baxter-king_etal_2025_study_g3/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/baxter-king_etal_2025_study_g3/schedules.R")
print(check_schedules(schedules, output_dir, "^Y_Z_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0.015, slope = 0", "Ex ante, effect = 0.03, slope = 0", "Copula OLS, rho = 0", "Forest, rho = 0")
schedules <- map(schedules[variation_models], \(s) select(s, weights, party, pid_7, race, age, gender, income, education, worried, risk_month, risk_comparative, risk_lifetime, flu_shot,
  matches("^Y_Z_")))

# The within-party estimator is the one the declaration uses ----
dic_estimator <- function(data) {
  covariates <- stats::as.formula("~ race + age + gender + income + education + worried + risk_month + risk_comparative + risk_lifetime + flu_shot")
  fit_party <- function(party) {
    fit <- estimatr::lm_lin(Y ~ T, covariates = covariates, data = data[data$party == party, ], weights = weights, se_type = "HC1")
    c(estimate = unname(stats::coef(fit)["T"]), std.error = unname(fit$std.error["T"]))
  }
  dem <- fit_party("Democrat")
  rep <- fit_party("Republican")
  dic <- rep[["estimate"]] - dem[["estimate"]]
  se <- sqrt(dem[["std.error"]]^2 + rep[["std.error"]]^2)
  tost <- function(bound) max(stats::pnorm((dic + bound) / se, lower.tail = FALSE), stats::pnorm((dic - bound) / se))
  estimate <- c(dem[["estimate"]], rep[["estimate"]], dic, dic, dic)
  std.error <- c(dem[["std.error"]], rep[["std.error"]], se, se, se)
  data.frame(
    term = c("cate_dem", "cate_rep", "dic", "dic_eq5", "dic_eq10"),
    estimate = estimate,
    std.error = std.error,
    statistic = estimate / std.error,
    p.value = c(2 * stats::pnorm(-abs(estimate[1:3] / std.error[1:3])), tost(0.05), tost(0.10)),
    conf.low = estimate - 1.96 * std.error,
    conf.high = estimate + 1.96 * std.error,
    df = NA_real_
  )
}

# The design, with the number of respondents and the treated share as parameters ----
model <- variation_models[1]
n <- 32933
share <- 0.5

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    ate = weighted.mean(Y_Z_treatment - Y_Z_control, weights),
    cate_dem = weighted.mean(Y_Z_treatment - Y_Z_control, weights * (party == "Democrat")),
    cate_rep = weighted.mean(Y_Z_treatment - Y_Z_control, weights * (party == "Republican")),
    dic = weighted.mean(Y_Z_treatment - Y_Z_control, weights * (party == "Republican")) - weighted.mean(Y_Z_treatment - Y_Z_control, weights * (party == "Democrat"))
  ) +
  declare_assignment(Z = simple_ra(N, prob = share, conditions = c("control", "treatment"))) +
  declare_measurement(
    Y = reveal_outcomes(Y ~ Z),
    T = as.numeric(Z == "treatment")
  ) +
  declare_estimator(Y ~ T, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1",
    term = "T", inquiry = "ate", label = "ate Lin") +
  declare_estimator(Y ~ T, .method = lm_robust, weights = weights, se_type = "HC1",
    term = "T", inquiry = "ate", label = "ate DIM") +
  declare_estimator(handler = label_estimator(dic_estimator),
    inquiry = c("cate_dem", "cate_rep", "dic", "dic", "dic"), label = "conditional effects")

# Diagnosis ----
# Vary one axis at a time from the baseline, each under every held model, and write each
# design's diagnosands to output/cells/ as it finishes. diagnosands_df drops a parameter that a
# redesign() did not vary, so the defaults are filled after binding.
sims <- as.numeric(Sys.getenv("BK_G3_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(5000, 10000, 20000, 32933, 50000, 70000))
by_share <- redesign(variation, model = variation_models, share = 0.25)
all_designs <- c(by_n, by_share)
stopifnot(length(all_designs) == length(variation_models) * 6 + length(variation_models))
models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
# A smoke run (BK_G3_SMOKE names a scratch folder) diagnoses the first and last designs only.
smoke <- Sys.getenv("BK_G3_SMOKE", "") != ""
if (smoke) {
  all_designs <- all_designs[c(1, length(all_designs))]
  output_dir <- Sys.getenv("BK_G3_SMOKE")
}
cell_dir <- file.path(output_dir, "cells")
dir.create(cell_dir, showWarnings = FALSE, recursive = TRUE)
cells <- imap(all_designs, \(design, i) {
  path <- file.path(cell_dir, str_c("variations_", sims, "_", str_pad(i, 3, pad = "0"), ".rds"))
  if (file.exists(path)) return(read_rds(path))
  message(Sys.time(), " design ", i)
  diagnosands_df <- as_tibble(diagnose_design(design, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)
  write_rds(diagnosands_df, path)
  diagnosands_df
})

variations <-
  cells |>
  list_rbind() |>
  filter(inquiry %in% c("ate", "dic")) |>
  mutate(
    method = case_when(
      term == "dic_eq5" ~ "equivalence 5", term == "dic_eq10" ~ "equivalence 10", term == "dic" ~ "Lin",
      .default = str_remove(estimator, str_c("^", inquiry, " "))
    ),
    n = replace_na(n, 32933),
    share = replace_na(share, 0.5),
    sims = sims
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, share, inquiry, term, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)
