# Blair, Coppock, and Moor (2020): variations for a future literature and for one new list experiment ----
# Run from the repository root after meta_diagnose.R (it reads output/meta_cells.csv). Two questions.
# 1. How large a literature? In four cells (vote buying, turnout, authoritarian overreporting, all results overreporting;
#    the largest cells are left out because the nested multilevel fit with CR2 takes 10 seconds a fit at 768 estimates)
#    the true effects are nested (the cell's estimated paper-level share of tau^2, 0.5 where that estimate is zero), tau is
#    the published posterior mean, and mu is a meaningful bias named in advance on the corpus's own scale: 5 points
#    (0.05) in the predicted direction, about a third of the median SE of one list experiment's estimate (0.07 is 2.8 SEs
#    near 20 points) and the size the paper's Figure 2b says a list experiment of 2,000 respondents is about 12 points short
#    of detecting. The grid crosses K (papers: half, published, double, four times) with the respondents per experiment
#    (0.5, 1, 2, 4 times, through se_scale = 1 / sqrt(multiplier)); the published mu is run along K at one times n.
#    K counts papers, and papers are resampled whole with their experiments and given their own labels, so the expected
#    number of experiments is K times the cell's experiments per paper. 500 simulations each; every cell is written to
#    output/cells/ as it finishes. The estimators are the paper's Bayesian posterior, the plain mean clustered on the
#    paper, and the nested multilevel model with CR2 standard errors.
# 2. What should one new list experiment expect? Its true effect is a draw from N(mu, tau), so at the 25th, 50th, and 75th
#    percentile SEs of the 264 experiments, the power at the average effect, the power averaged over the distribution of
#    effects (numerical integration), and the share of true effects at least 2.8 SEs from zero, at the published tau and at
#    the ends of its 95 percent credible interval. Writes output/new_experiment.csv and checks one row by simulation.
# BCM_SMOKE=1 runs 2 simulations of the first 3 designs sequentially and writes nothing to output/.
# Writes output/meta_variations.csv, output/new_experiment.csv, output/new_experiment_check.csv.

source("studies/blair_coppock_moor_2020_study_meta/meta_design.R")

library(future)
smoke <- identical(Sys.getenv("BCM_SMOKE"), "1")
if (smoke) plan(sequential) else plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)
set.seed(343)
output_dir <- "studies/blair_coppock_moor_2020_study_meta/output"
cells <- read_csv(file.path(output_dir, "meta_cells.csv"), show_col_types = FALSE)
sims <- if (smoke) 2 else 500

# The variation design: the same model, three estimators ----
variation <-
  declare_model(handler = draw_corpus, cell = cell, k = k, se_scale = se_scale, mu = mu, tau = tau, icc = icc, error_cor = error_cor, selection = selection, se_slope = se_slope) +
  declare_inquiry(mu = mu, tau = tau) +
  declare_measurement(estimate = theta + error) +
  declare_estimator(handler = label_estimator(pool_meta), method = "Bayes", label = "Bayesian (paper)") +
  declare_estimator(handler = label_estimator(pool_meta), method = "mean", label = "Plain mean") +
  declare_estimator(handler = label_estimator(pool_meta), method = "MV", label = "Nested multilevel, CR2")

diagnosands <-
  declare_diagnosands(
    mean_estimand = mean(estimand), bias = mean(estimate - estimand, na.rm = TRUE), sd_estimate = sd(estimate, na.rm = TRUE), rmse = sqrt(mean((estimate - estimand)^2, na.rm = TRUE)),
    mean_se = mean(std.error, na.rm = TRUE), power = mean(p.value <= 0.05, na.rm = TRUE), coverage = mean(estimand <= conf.high & estimand >= conf.low, na.rm = TRUE),
    na_share = mean(is.na(estimate)), returned = n(), bootstrap_sims = FALSE)

# The grid ----
meaningful <- 0.05
headline <- tibble(cell = c("Vote buying, underreporting", "Turnout, overreporting", "Authoritarian regimes, overreporting", "All results, overreporting"), direction = c(-1, 1, 1, 1))
papers <- estimates |> summarize(papers = n_distinct(paper), estimates = n(), .by = cell)
grid <-
  headline |>
  left_join(cells, by = "cell") |>
  left_join(papers, by = "cell") |>
  mutate(grid = pmap(list(cell, direction, published_mu, published_tau, icc_used, papers, estimates), \(cell, direction, published_mu, published_tau, icc_used, papers, estimates) {
    k_multiples <- c(0.5, 1, 2, 4)
    n_multipliers <- c(0.5, 1, 2, 4)
    bind_rows(
      expand_grid(mu = direction * meaningful, k_multiple = k_multiples, n_multiplier = n_multipliers),
      expand_grid(mu = published_mu, k_multiple = k_multiples, n_multiplier = 1)) |>
      mutate(
        mu_basis = if_else(mu == published_mu, "published", "meaningful"), k = if_else(k_multiple == 1, NA_real_, floor(papers * k_multiple + 0.5)),
        k_papers = if_else(k_multiple == 1, papers, k), expected_estimates = k_papers * estimates / papers, tau = published_tau, icc = icc_used, se_scale = 1 / sqrt(n_multiplier))
  })) |>
  select(cell, grid) |>
  unnest(grid)

cell_dir <- if (smoke) file.path(tempdir(), "variations") else file.path(output_dir, "cells", "variations")
dir.create(cell_dir, recursive = TRUE, showWarnings = FALSE)
if (smoke) grid <- grid[c(1, 6, 17), ]
meta_variations <-
  map(seq_len(nrow(grid)), \(i) {
    g <- grid[i, ]
    path <- file.path(cell_dir, str_c(str_pad(i, 3, pad = "0"), ".csv"))
    if (file.exists(path)) return(read_csv(path, show_col_types = FALSE))
    design <- redesign(variation, cell = g$cell, mu = g$mu, tau = g$tau, icc = g$icc, k = g$k, se_scale = g$se_scale)
    out <-
      diagnose_design(design, sims = sims, diagnosands = diagnosands)$diagnosands_df |>
      as_tibble() |>
      select(estimator, inquiry, mean_estimand:returned) |>
      bind_cols(g |> select(cell, mu_basis, mu, tau, icc, k_multiple, n_multiplier, k_papers, expected_estimates)) |>
      mutate(sims = sims)
    write_csv(out, path)
    message(format(Sys.time(), "%H:%M:%S"), " design ", i, " of ", nrow(grid), " done")
    out
  }) |>
  list_rbind()
if (smoke) print(meta_variations |> count(estimator, inquiry))
if (!smoke) write_csv(meta_variations, file.path(output_dir, "meta_variations.csv"))

# One new experiment: numerical integration over the distribution of true effects ----
# The posterior of tau by the same quadrature as the paper's estimator, for the ends of its 95 percent interval.
tau_posterior <- function(y, s, n_grid = 2000) {
  conditional <- function(t) {
    w <- 1 / (s^2 + t^2)
    v <- 1 / sum(w)
    m <- v * sum(w * (y))
    0.5 * log(v) + 0.5 * sum(log(w)) - 0.5 * sum(w * (y - m)^2)
  }
  upper <- 10 * max(sd(y), median(s))
  tau <- seq(0, upper, length.out = n_grid)
  p <- exp(map_dbl(tau, conditional) - max(map_dbl(tau, conditional)))
  p <- p / sum(p)
  tibble(tau_mean = sum(p * tau), tau_low = tau[min(which(cumsum(p) >= 0.025))], tau_high = tau[min(which(cumsum(p) >= 0.975))])
}
tau_ends <-
  map(cells$cell, \(cell_name) {
    d <- estimates |> filter(cell == cell_name)
    tau_posterior(d$estimate, d$se) |> mutate(cell = cell_name)
  }) |>
  list_rbind() |>
  left_join(cells |> select(cell, published_mu, published_tau), by = "cell")
if (!smoke) write_csv(tau_ends, file.path(output_dir, "tau_interval.csv"))
stopifnot(all(abs(tau_ends$tau_mean - tau_ends$published_tau) < 0.005))

# The corpus's own SE percentiles are over all 264 experiments' direct-minus-list SEs.
se_quartiles <- estimates |> distinct(study_id, se) |> reframe(q = c(0.25, 0.5, 0.75), se = quantile(se, q))
new_experiment <-
  expand_grid(tau_ends, se_quartiles, mu_basis = c("published", "meaningful"), tau_end = c("published tau", "lower end", "upper end")) |>
  mutate(
    mu_used = if_else(mu_basis == "published", published_mu, sign(published_mu) * meaningful),
    tau_used = case_when(tau_end == "published tau" ~ published_tau, tau_end == "lower end" ~ tau_low, tau_end == "upper end" ~ tau_high),
    power_at_average = pnorm(abs(mu_used) / se - qnorm(0.975)) + pnorm(-abs(mu_used) / se - qnorm(0.975)),
    power_averaged = pmap_dbl(list(mu_used, tau_used, se), \(m, t, s) {
      integrate(\(theta) dnorm(theta, m, t) * (pnorm(abs(theta) / s - qnorm(0.975)) + pnorm(-abs(theta) / s - qnorm(0.975))), m - 8 * t, m + 8 * t, subdivisions = 1000L)$value
    }),
    share_detectable = pmap_dbl(list(mu_used, tau_used, se), \(m, t, s) pnorm((-2.8 * s - m) / t) + 1 - pnorm((2.8 * s - m) / t)),
    minimum_detectable = 2.8 * se) |>
  select(cell, mu_basis, mu = mu_used, tau_end, tau = tau_used, se_quantile = q, se, power_at_average, power_averaged, share_detectable, minimum_detectable)
if (!smoke) write_csv(new_experiment, file.path(output_dir, "new_experiment.csv"))

# Check one row by simulation (50,000 draws): the all-results overreporting cell at the median SE, published mu and tau ----
check_row <- new_experiment |> filter(cell == "All results, overreporting", se_quantile == 0.5, mu_basis == "published", tau_end == "published tau")
set.seed(343)
theta <- rnorm(5e4, check_row$mu, check_row$tau)
y <- theta + rnorm(5e4, 0, check_row$se)
new_experiment_check <-
  tibble(
    cell = check_row$cell, se = check_row$se, draws = 5e4,
    power_at_average_integrated = check_row$power_at_average, power_at_average_simulated = mean(abs(check_row$mu + rnorm(5e4, 0, check_row$se)) / check_row$se > qnorm(0.975)),
    power_averaged_integrated = check_row$power_averaged, power_averaged_simulated = mean(abs(y) / check_row$se > qnorm(0.975)),
    share_detectable_integrated = check_row$share_detectable, share_detectable_simulated = mean(abs(theta) >= 2.8 * check_row$se))
if (!smoke) write_csv(new_experiment_check, file.path(output_dir, "new_experiment_check.csv"))
print(new_experiment_check, width = Inf)
