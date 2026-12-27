# Offer-Westort, Coppock, and Green (2021), Study 1: variations for a future design ----
# Run from the repository root. Holds four models fixed: ex ante effects of 0.05 and 0.1 for the
# best wording of each topic over the other wordings (the models that trace out how well the
# bandit finds and measures a better wording), the constant model at the observed IPW means (the
# paper's own simulations treat them as the truth), and the copula OLS model at rho = 0 (an ex
# post model whose effects vary across respondents). Plain arm means rely on assignment
# probabilities that do not depend on outcomes, so under any model with a better wording the
# adaptive design makes them fail; the IPW means rely only on the recorded probabilities.
# Varies three things. The sample size, with the as-run Thompson design (10 batches) and a static
# design that assigns every batch uniformly. The estimator (inverse-probability-weighted or plain
# arm means). The number of batches at N = 1,000 (the adaptation frequency). The realized
# respondents are a finite population, so every variation (N = 1,000 included) resamples
# respondents from the completed schedule with replacement and then splits them into batches of
# equal size. The as-run batches are 99 to 101 respondents; the baseline here is exactly 100.
# Writes output/variations.csv. variations_recheck.R sources this file with OWG1_RECHECK set: the
# adaptive cells only, at more simulations, written to output/variations_recheck.csv.

source("studies/offer-westort_coppock_green_2021_study_1/data.R")

library(future)
plan(multisession, workers = as.numeric(Sys.getenv("OWG1_WORKERS", "4")))

source("studies/offer-westort_coppock_green_2021_study_1/schedules.R")
print(check_schedules(schedules, output_dir, "^Y_(mw|rtw)_Z_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0.05, slope = 0", "Ex ante, effect = 0.1, slope = 0", "Constant, observed DIM", "Copula OLS, rho = 0")
schedules <- map(schedules[variation_models], \(s) select(s, matches("^Y_(mw|rtw)_Z_"), best_mw, best_rtw))

# The design, with the sample size, the batches, and the allocation rule as parameters ----
# thompson_ra() is design.R's handler with one more switch: `adaptive = FALSE` draws every
# batch with equal probabilities (read from the `adaptive` column that the measurement step
# before the assignments sets from the design's parameter), the static design with the same N and batches.
model <- variation_models[1]
n <- 1000
batches <- 10
adaptive <- TRUE

thompson_ra <- function(data, assignment, outcome, arms, prob) {
  k <- length(arms)
  potential <- as.matrix(data[stringr::str_c(outcome, "_", assignment, "_", arms)])
  z <- integer(nrow(data))
  p_assigned <- numeric(nrow(data))
  successes <- trials <- numeric(k)
  for (b in sort(unique(data$batch))) {
    rows <- which(data$batch == b)
    p <- if (b == min(data$batch) || !data$adaptive[1]) rep(1 / k, k) else as.numeric(bandit::best_binomial_bandit_sim(successes, trials))
    p <- p / sum(p)
    z_batch <- match(randomizr::simple_ra(length(rows), prob_each = p, conditions = arms), arms)
    y_batch <- potential[cbind(rows, z_batch)]
    successes <- successes + tabulate(z_batch[y_batch == 1], nbins = k)
    trials <- trials + tabulate(z_batch, nbins = k)
    z[rows] <- z_batch
    p_assigned[rows] <- p[z_batch]
  }
  data[[assignment]] <- factor(arms[z], levels = arms)
  data[[prob]] <- p_assigned
  data
}

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    mean_mw_p1_Y = mean(Y_mw_Z_mw_p1_Y), mean_mw_p1_N = mean(Y_mw_Z_mw_p1_N),
    mean_mw_p2_Y = mean(Y_mw_Z_mw_p2_Y), mean_mw_p2_N = mean(Y_mw_Z_mw_p2_N),
    mean_mw_p3_Y = mean(Y_mw_Z_mw_p3_Y), mean_mw_p3_N = mean(Y_mw_Z_mw_p3_N),
    mean_mw_p4_Y = mean(Y_mw_Z_mw_p4_Y), mean_mw_p4_N = mean(Y_mw_Z_mw_p4_N),
    mean_mw_p5_Y = mean(Y_mw_Z_mw_p5_Y), mean_mw_p5_N = mean(Y_mw_Z_mw_p5_N),
    best_mw = max(
      mean(Y_mw_Z_mw_p1_Y), mean(Y_mw_Z_mw_p1_N), mean(Y_mw_Z_mw_p2_Y), mean(Y_mw_Z_mw_p2_N), mean(Y_mw_Z_mw_p3_Y),
      mean(Y_mw_Z_mw_p3_N), mean(Y_mw_Z_mw_p4_Y), mean(Y_mw_Z_mw_p4_N), mean(Y_mw_Z_mw_p5_Y), mean(Y_mw_Z_mw_p5_N)
    ),
    mean_rtw_p1_CA = mean(Y_rtw_Z_rtw_p1_CA), mean_rtw_p1_BM = mean(Y_rtw_Z_rtw_p1_BM),
    mean_rtw_p2_CA = mean(Y_rtw_Z_rtw_p2_CA), mean_rtw_p2_BM = mean(Y_rtw_Z_rtw_p2_BM),
    mean_rtw_p3_CA = mean(Y_rtw_Z_rtw_p3_CA), mean_rtw_p3_BM = mean(Y_rtw_Z_rtw_p3_BM),
    mean_rtw_p4_CA = mean(Y_rtw_Z_rtw_p4_CA), mean_rtw_p4_BM = mean(Y_rtw_Z_rtw_p4_BM),
    best_rtw = max(
      mean(Y_rtw_Z_rtw_p1_CA), mean(Y_rtw_Z_rtw_p1_BM), mean(Y_rtw_Z_rtw_p2_CA), mean(Y_rtw_Z_rtw_p2_BM),
      mean(Y_rtw_Z_rtw_p3_CA), mean(Y_rtw_Z_rtw_p3_BM), mean(Y_rtw_Z_rtw_p4_CA), mean(Y_rtw_Z_rtw_p4_BM)
    )
  ) +
  declare_measurement(batch = ceiling(batches * seq_len(N) / N), adaptive = adaptive) +
  declare_assignment(handler = thompson_ra, assignment = "Z_mw", outcome = "Y_mw", arms = !!arms_mw, prob = "prob_mw", label = "Thompson mw") +
  declare_assignment(handler = thompson_ra, assignment = "Z_rtw", outcome = "Y_rtw", arms = !!arms_rtw, prob = "prob_rtw", label = "Thompson rtw") +
  declare_measurement(
    Y_mw = reveal_outcomes(Y_mw ~ Z_mw),
    Y_rtw = reveal_outcomes(Y_rtw ~ Z_rtw)
  ) +
  declare_measurement(
    w_mw = 1 / prob_mw,
    w_rtw = 1 / prob_rtw,
    Z_mw_best_first = forcats::fct_relevel(Z_mw, best_mw[1]),
    Z_rtw_best_first = forcats::fct_relevel(Z_rtw, best_rtw[1])
  ) +
  declare_estimator(Y_mw ~ 0 + Z_mw, .method = lm_robust, weights = w_mw, se_type = "HC2", label = "mw IPW",
    term = c("Z_mwp1_Y", "Z_mwp1_N", "Z_mwp2_Y", "Z_mwp2_N", "Z_mwp3_Y", "Z_mwp3_N", "Z_mwp4_Y", "Z_mwp4_N", "Z_mwp5_Y", "Z_mwp5_N"),
    inquiry = c("mean_mw_p1_Y", "mean_mw_p1_N", "mean_mw_p2_Y", "mean_mw_p2_N", "mean_mw_p3_Y", "mean_mw_p3_N", "mean_mw_p4_Y", "mean_mw_p4_N", "mean_mw_p5_Y", "mean_mw_p5_N")) +
  declare_estimator(Y_rtw ~ 0 + Z_rtw, .method = lm_robust, weights = w_rtw, se_type = "HC2", label = "rtw IPW",
    term = c("Z_rtwp1_CA", "Z_rtwp1_BM", "Z_rtwp2_CA", "Z_rtwp2_BM", "Z_rtwp3_CA", "Z_rtwp3_BM", "Z_rtwp4_CA", "Z_rtwp4_BM"),
    inquiry = c("mean_rtw_p1_CA", "mean_rtw_p1_BM", "mean_rtw_p2_CA", "mean_rtw_p2_BM", "mean_rtw_p3_CA", "mean_rtw_p3_BM", "mean_rtw_p4_CA", "mean_rtw_p4_BM")) +
  declare_estimator(Y_mw ~ Z_mw_best_first, .method = lm_robust, weights = w_mw, se_type = "HC2", term = "(Intercept)", inquiry = "best_mw", label = "best mw IPW") +
  declare_estimator(Y_rtw ~ Z_rtw_best_first, .method = lm_robust, weights = w_rtw, se_type = "HC2", term = "(Intercept)", inquiry = "best_rtw", label = "best rtw IPW") +
  declare_estimator(Y_mw ~ 0 + Z_mw, .method = lm_robust, se_type = "HC2", label = "mw Plain",
    term = c("Z_mwp1_Y", "Z_mwp1_N", "Z_mwp2_Y", "Z_mwp2_N", "Z_mwp3_Y", "Z_mwp3_N", "Z_mwp4_Y", "Z_mwp4_N", "Z_mwp5_Y", "Z_mwp5_N"),
    inquiry = c("mean_mw_p1_Y", "mean_mw_p1_N", "mean_mw_p2_Y", "mean_mw_p2_N", "mean_mw_p3_Y", "mean_mw_p3_N", "mean_mw_p4_Y", "mean_mw_p4_N", "mean_mw_p5_Y", "mean_mw_p5_N")) +
  declare_estimator(Y_rtw ~ 0 + Z_rtw, .method = lm_robust, se_type = "HC2", label = "rtw Plain",
    term = c("Z_rtwp1_CA", "Z_rtwp1_BM", "Z_rtwp2_CA", "Z_rtwp2_BM", "Z_rtwp3_CA", "Z_rtwp3_BM", "Z_rtwp4_CA", "Z_rtwp4_BM"),
    inquiry = c("mean_rtw_p1_CA", "mean_rtw_p1_BM", "mean_rtw_p2_CA", "mean_rtw_p2_BM", "mean_rtw_p3_CA", "mean_rtw_p3_BM", "mean_rtw_p4_CA", "mean_rtw_p4_BM")) +
  declare_estimator(Y_mw ~ Z_mw_best_first, .method = lm_robust, se_type = "HC2", term = "(Intercept)", inquiry = "best_mw", label = "best mw Plain") +
  declare_estimator(Y_rtw ~ Z_rtw_best_first, .method = lm_robust, se_type = "HC2", term = "(Intercept)", inquiry = "best_rtw", label = "best rtw Plain")

# Diagnosis ----
sims <- as.numeric(Sys.getenv("OWG1_SIMS", "500"))
recheck <- Sys.getenv("OWG1_RECHECK") == "true"
by_n <- redesign(variation, model = variation_models, n = c(500, 1000, 2000), adaptive = if (recheck) TRUE else c(TRUE, FALSE))
by_batches <- redesign(variation, model = variation_models, batches = c(2, 5, 20))

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
diagnoses <- map(list(by_n, by_batches), \(designs) diagnose_design(designs, sims = sims, bootstrap_sims = FALSE))
variations <-
  diagnoses |>
  map(\(d) as_tibble(d$diagnosands_df)) |>
  list_rbind() |>
  mutate(
    method = str_extract(estimator, "[A-Za-z]+$"),
    n = replace_na(n, 1000),
    batches = replace_na(batches, 10),
    adaptive = replace_na(adaptive, TRUE)
  )
# The share of draws whose standard error is undefined (DeclareDesign's coverage drops them)
undefined <-
  diagnoses |>
  map(\(d) as_tibble(d$simulations_df)) |>
  list_rbind() |>
  mutate(n = replace_na(n, 1000), batches = replace_na(batches, 10), adaptive = replace_na(adaptive, TRUE)) |>
  summarize(share_undefined = mean(is.na(std.error)), .by = c(model, n, batches, adaptive, inquiry, estimator))
variations <-
  variations |>
  left_join(undefined, by = c("model", "n", "batches", "adaptive", "inquiry", "estimator")) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, batches, adaptive, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, share_undefined, n_sims)
if (!recheck) variations <- select(variations, -n_sims)
write_csv(variations, file.path(output_dir, if (recheck) "variations_recheck.csv" else "variations.csv"))
print(variations, n = Inf, width = Inf)
