# Murphy, Coppock, Hill, and Vavreck (2026): the respondent-level check of the normal approximation ----
# The experiment-level design draws each CATE's estimate from a normal distribution centred on its true effect with the
# published covariance. CHV's check (a week's pooled regression, about 760 respondents) does not cover these
# estimates, which come from a party within a week (about 280 respondents, 1 or 2 ads and a placebo) with the
# regression value ~ ad_id_fac + pid_7_pre, weighted, HC2 (the deposit's estimate_all_cates.R). This script refits that regression on the respondents in
# 12 typical cells of Trump favorability (4 weeks, 3 parties: two weeks with one ad, two with two ads) after the
# ad labels are re-randomized within the cell (complete random assignment with the realized arm sizes; the real
# assignment was within the week and the party subgroup is conditioned on, so the labels are exchangeable within
# it). Two models: the sharp null (every respondent keeps the observed outcome under every arm) and a heterogeneous
# effect (a fixed 20 percent of respondents, drawn once, move one scale step, 0.25, in the ad's direction and
# stay on the 0 to 1 support, so the average effect is a little under 0.05 in absolute value). 500 simulations per
# model and cell. The first block of the output confirms the refit on the real labels reproduces the published CATEs
# and SEs, and the output compares, per ad, the SD of the estimates with the published SE, and, for two-ad cells,
# the correlation between the two ads' estimates with the published covariance's. Writes
# output/normal_check_reproduction.csv and output/normal_check.csv. Run from the repository root.

suppressMessages({
  library(tidyverse)
  library(estimatr)
})

repro <- "~/git_projects/active_maintenance/murphy_etal_2026"
archive <- file.path(repro, "maintained/archive_run/replication_archive")
output_dir <- "studies/murphy_etal_2026_study_family/output"
sims <- if (identical(Sys.getenv("MURPHY_SMOKE"), "1")) 5 else 500
set.seed(343)

exps <- read_rds(file.path(archive, "data/exps_clean.rds")) |>
  filter(ad_valence %in% c("Pro Trump", "Anti Trump", "Control"), !is.na(favorDT_rev)) |>
  rename(value = favorDT_rev)
published <- read_csv(file.path(output_dir, "cate_estimates.csv"), show_col_types = FALSE) |> filter(outcome == "favorDT_rev")
vcov_cates <- read_rds(file.path(archive, "data/estimates/block_diagonal_vcov.rds"))
weeks <- as.Date(c("2016-07-04", "2016-09-12", "2016-05-09", "2016-10-10"))
parties <- c("Democrat", "Independent", "Republican")
step <- 0.25
share_moved <- 0.2

moment <- function(x, k) mean((x - mean(x))^k) / mean((x - mean(x))^2)^(k / 2)

# One cell: fit, reproduce, simulate ----
run_cell <- function(week, party) {
  d <- exps |> filter(date == week, pid_3_pre == party) |> droplevels()
  fit_ads <- function(d) {
    fit <- lm_robust(value ~ ad_id_fac + pid_7_pre, weights = weights, data = d)
    keep <- str_starts(names(fit$coefficients), "ad_id_fac")
    tibble(ad_id = as.numeric(str_remove(names(fit$coefficients)[keep], "^ad_id_fac")), estimate = fit$coefficients[keep], std.error = fit$std.error[keep])
  }
  ad_valence_of <- d |> distinct(ad_id, ad_valence) |> filter(ad_valence != "Control") |> mutate(sign = if_else(str_detect(ad_valence, "Anti"), -1, 1))
  real <- fit_ads(d) |> left_join(ad_valence_of, by = "ad_id") |> mutate(estimate = estimate * sign)
  pub <- published |> filter(date == week, pid_3_pre == party)
  reproduction <- real |>
    inner_join(pub, by = "ad_id", suffix = c("", "_published")) |>
    summarize(week = week, party = party, respondents = nrow(d), ads = n(), largest_estimate_gap = max(abs(estimate - estimate_published)), largest_se_gap = max(abs(std.error - std.error_published)))
  stopifnot(reproduction$ads == nrow(real), reproduction$ads == nrow(pub))
  pub_corr <- if (nrow(pub) == 2) {
    v <- as.matrix(vcov_cates[pub$row, pub$row])
    v[1, 2] / sqrt(v[1, 1] * v[2, 2])
  } else NA_real_

  y_obs <- d$value
  arm <- as.character(d$ad_id_fac)
  moved <- rbinom(nrow(d), 1, share_moved)
  signs <- ad_valence_of |> mutate(ad_id = as.character(ad_id)) |> select(ad_id, sign) |> deframe()
  y_treated <- function(ad) pmin(pmax(y_obs + signs[[ad]] * step * moved, 0), 1)
  truth <- c("Sharp null" = 0, "Heterogeneous effect" = NA)
  sate <- real$ad_id |> set_names() |> map_dbl(\(ad) mean(y_treated(as.character(ad)) - y_obs) * signs[[as.character(ad)]])

  draws <- c("Sharp null", "Heterogeneous effect") |> map(\(model) {
    map(seq_len(sims), \(s) {
      d_sim <- d
      d_sim$ad_id_fac <- factor(sample(arm), levels = levels(d$ad_id_fac))
      d_sim$value <- y_obs
      if (model == "Heterogeneous effect") {
        for (ad in names(signs)) {
          i <- d_sim$ad_id_fac == ad
          d_sim$value[i] <- y_treated(ad)[i]
        }
      }
      fit_ads(d_sim) |> left_join(ad_valence_of, by = "ad_id") |> mutate(estimate = estimate * sign, sim = s)
    }) |>
      list_rbind() |>
      mutate(model = model)
  }) |> list_rbind()

  summary <- draws |>
    inner_join(pub |> select(ad_id, published_se = std.error), by = "ad_id") |>
    mutate(target = if_else(model == "Sharp null", 0, sate[as.character(ad_id)])) |>
    summarize(
      published_se = first(published_se), sd_ratio = sd(estimate) / first(published_se), se_ratio = mean(std.error) / first(published_se),
      mean_error = mean(estimate - target), skewness = moment(estimate, 3), excess_kurtosis = moment(estimate, 4) - 3,
      ks_p = suppressWarnings(ks.test(estimate, "pnorm", mean(estimate), sd(estimate))$p.value), tail_two_sided = mean(abs(estimate - mean(estimate)) > 1.96 * first(published_se)),
      .by = c(model, ad_id)) |>
    mutate(week = week, party = party, respondents = nrow(d), ads_in_cell = nrow(pub))
  corr <- if (nrow(pub) == 2) {
    draws |> select(model, sim, ad_id, estimate) |> pivot_wider(names_from = ad_id, values_from = estimate) |>
      group_by(model) |>
      group_modify(\(g, k) tibble(simulated_correlation = cor(g[[2]], g[[3]]))) |>
      ungroup() |>
      mutate(published_correlation = pub_corr)
  } else tibble(model = c("Sharp null", "Heterogeneous effect"), simulated_correlation = NA_real_, published_correlation = NA_real_)
  list(reproduction = reproduction, summary = summary |> left_join(corr, by = "model"))
}

results <- expand_grid(week = weeks, party = parties) |> pmap(run_cell)
reproduction <- map(results, "reproduction") |> list_rbind()
normal_check <- map(results, "summary") |> list_rbind() |> mutate(sims = sims)
print(reproduction)
write_csv(reproduction, file.path(output_dir, "normal_check_reproduction.csv"))
write_csv(normal_check, file.path(output_dir, "normal_check.csv"))
print(normal_check |> summarize(sd_ratio = mean(sd_ratio), se_ratio = mean(se_ratio), skew = mean(skewness), kurt = mean(excess_kurtosis), min_ks = min(ks_p), .by = model))
