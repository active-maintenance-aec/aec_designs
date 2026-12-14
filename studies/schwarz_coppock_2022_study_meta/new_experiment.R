# Schwarz and Coppock (2022): what should one new candidate-choice experiment expect? ----
# A new experiment's true effect of a female candidate is a draw from N(mu, tau), the distribution the corpus estimates;
# its estimate is the true effect plus a normal error with the experiment's SE. At the corpus's 25th, 50th, and 75th
# percentile SEs (of all 67 SEs, `horiuchi_1` from its microdata), this computes by numerical integration over the
# distribution of true effects (1) the power of the experiment's own two-sided 0.05 test at the average effect mu,
# (2) the power averaged over the distribution of true effects, and (3) the share of true effects at least 2.8 SEs from
# zero (the effects an experiment of that size detects with power about 0.8). tau is the DL value and the two ends of
# the REML profile-likelihood interval for tau (the DL point estimate is not the center of an interval computed this way).
# mu is the DL pooled mean. One row is checked by
# simulation. Writes output/new_experiment.csv and output/new_experiment_check.csv. Run from the repository root.

library(tidyverse)

output_dir <- "studies/schwarz_coppock_2022_study_meta/output"
estimates <- read_csv(file.path(output_dir, "estimates.csv"), show_col_types = FALSE) |> filter(cell == "all")
se_quartiles <- quantile(estimates$std.error, c(0.25, 0.5, 0.75)) |> set_names(c("25th", "50th", "75th"))

dl <- metafor::rma(yi = estimate, sei = std.error, method = "DL", data = estimates)
reml <- metafor::rma(yi = estimate, sei = std.error, method = "REML", data = estimates)
tau_ci <- confint(reml)$random["tau", ]
taus <- c(`lower end of REML interval` = tau_ci[["ci.lb"]], DL = sqrt(dl$tau2), `upper end of REML interval` = tau_ci[["ci.ub"]])
mu_pub <- as.numeric(dl$b)

two_sided_power <- function(theta, se) stats::pnorm(theta / se - qnorm(0.975)) + stats::pnorm(-theta / se - qnorm(0.975))

new_experiment <-
  expand_grid(se_percentile = names(se_quartiles), tau_label = names(taus)) |>
  mutate(
    se = se_quartiles[se_percentile], tau = taus[tau_label], mu = mu_pub,
    power_at_mu = two_sided_power(mu_pub, se),
    power_averaged = map2_dbl(se, tau, \(s, t) integrate(\(theta) two_sided_power(theta, s) * dnorm(theta, mu_pub, t), mu_pub - 10 * t, mu_pub + 10 * t)$value),
    share_detectable = pnorm(-2.8 * se, mu_pub, tau) + pnorm(2.8 * se, mu_pub, tau, lower.tail = FALSE),
    share_positive = pnorm(0, mu_pub, tau, lower.tail = FALSE))
write_csv(new_experiment, file.path(output_dir, "new_experiment.csv"))
print(new_experiment, width = Inf)

# One row by simulation: the median SE at the published tau ----
set.seed(343)
row <- new_experiment |> filter(se_percentile == "50th", tau_label == "DL")
n_sim <- 2e5
theta <- rnorm(n_sim, mu_pub, row$tau)
estimate <- theta + rnorm(n_sim, 0, row$se)
check <-
  tibble(
    quantity = c("power at mu", "power averaged over effects", "share of effects 2.8 SEs from zero"),
    integration = c(row$power_at_mu, row$power_averaged, row$share_detectable),
    simulation = c(
      mean(abs(mu_pub + rnorm(n_sim, 0, row$se)) / row$se > qnorm(0.975)),
      mean(abs(estimate) / row$se > qnorm(0.975)),
      mean(abs(theta) >= 2.8 * row$se)),
    sims = n_sim) |>
  mutate(gap = simulation - integration)
write_csv(check, file.path(output_dir, "new_experiment_check.csv"))
print(check)
