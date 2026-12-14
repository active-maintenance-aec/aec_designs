# Green et al. (2016), the meta-analysis: what one new experiment can expect ----
# The outline's second question for a meta-analysis. A new experiment at a cell's median published SE has a true effect
# drawn from N(mu, tau); this script reports, for each cell and each tau, its power at the average effect (mu), its power
# averaged over the distribution of true effects (the integration formula of coppock_etal_2026_study_meta/variations.R,
# here for a null of zero), the share of true effects at least 2.8 SEs from zero (where power is at least 0.8), and the
# same at the smallest and largest published SEs (the best and worst of the four experiments). Writes
# output/new_experiment.csv, with one row checked by simulation (output/new_experiment_check.csv). Run from the
# repository root.

library(tidyverse)

output_dir <- "studies/green_etal_2016_study_meta/output"
parameters <- read_csv(file.path(output_dir, "parameters.csv"), show_col_types = FALSE)

test_power <- function(effect, se) pnorm(-qnorm(0.975) + effect / se) + pnorm(-qnorm(0.975) - effect / se)
average_power <- function(mu, tau, se) {
  if (tau == 0) return(test_power(mu, se))
  integrate(\(theta) test_power(theta, se) * dnorm(theta, mu, tau), mu - 8 * tau, mu + 8 * tau, subdivisions = 1000, rel.tol = 1e-9)$value
}
share_detectable <- function(mu, tau, se) {
  if (tau == 0) return(as.numeric(abs(mu) >= 2.8 * se))
  pnorm(-2.8 * se, mu, tau) + pnorm(2.8 * se, mu, tau, lower.tail = FALSE)
}

new_experiment <-
  expand_grid(parameters, tau = c(0, 0.005, 0.01, 0.02), se_which = c("smallest", "median", "largest")) |>
  mutate(
    mu = mu_fe, se = case_when(se_which == "smallest" ~ min_se, se_which == "median" ~ median_se, .default = max_se),
    power_at_mu = map2_dbl(se, mu, \(s, m) test_power(m, s)),
    power_averaged = pmap_dbl(list(mu, tau, se), average_power),
    share_detectable = pmap_dbl(list(mu, tau, se), share_detectable)
  ) |>
  select(cell, tau, se_which, se, mu, power_at_mu, power_averaged, share_detectable)
write_csv(new_experiment, file.path(output_dir, "new_experiment.csv"))
print(new_experiment, n = Inf)

# One row by simulation: the median-SE experiment in the spillover cell at tau = 1 point ----
set.seed(343)
row <- filter(new_experiment, cell == "spillover", tau == 0.01, se_which == "median")
theta <- rnorm(200000, row$mu, row$tau)
estimate <- theta + row$se * rnorm(200000)
new_experiment_check <- tibble(formula = row$power_averaged, simulated = mean(abs(estimate) / row$se > qnorm(0.975)), sims = 200000)
write_csv(new_experiment_check, file.path(output_dir, "new_experiment_check.csv"))
print(new_experiment_check)
