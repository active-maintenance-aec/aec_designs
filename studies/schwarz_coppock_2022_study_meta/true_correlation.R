# Schwarz and Coppock (2022): the correlation of true effects within an experiment, and the share of tau^2 between papers ----
# The paper's contrasts (women and men, Democrats and Republicans, White and Black candidates) are z tests on two pooled
# estimates treated as independent, though the same experiments sit on both sides. If an experiment's true effect for one
# subgroup resembles its true effect for the other, the two pooled estimates are positively correlated, and the z test's SE
# (the square root of the sum of the variances) is too large. This script estimates that correlation from the published
# subgroup estimates, one pair of subgroups at a time (a bivariate random-effects model, `rma.mv` with an unstructured
# covariance of the two true effects and the published SEs as the sampling variances), and the share of tau^2 that sits
# between papers (`~ 1 | paper / experiment`) in the average effects. An estimate on the boundary of the parameter space
# (a correlation of 1 or -1, or a variance at 0) is not used: the design uses 0.5 and the page says it is hypothesized.
# Writes output/true_correlation.csv and output/paper_share.csv. Run from the repository root.

library(tidyverse)
library(metafor)

output_dir <- "studies/schwarz_coppock_2022_study_meta/output"
estimates <- read_csv(file.path(output_dir, "estimates.csv"), show_col_types = FALSE)

pairs <-
  tribble(
    ~cell, ~pair, ~group_a, ~group_b,
    "gender", "Female minus male respondents", "Female respondents", "Male respondents",
    "party", "Democratic minus Republican respondents", "Democratic respondents", "Republican respondents",
    "party", "Independent minus Republican respondents", "Independent respondents", "Republican respondents",
    "race", "White minus Black candidate", "White candidate", "Black candidate")

true_correlation <-
  pmap(pairs, \(cell, pair, group_a, group_b) {
    x <- estimates |> filter(.data$cell == .env$cell, group %in% c(group_a, group_b)) |> add_count(experiment) |> filter(n == 2)
    x$g <- factor(x$group, levels = c(group_a, group_b))
    fit <- tryCatch(rma.mv(estimate, std.error^2, mods = ~ 0 + g, random = ~ g | experiment, struct = "UN", data = x), error = \(e) NULL)
    ci <- tryCatch(confint(fit, rho = 1)$random, error = \(e) NULL)
    tibble(cell, pair, experiments = n_distinct(x$experiment), tau_a = sqrt(fit$tau2[1]), tau_b = sqrt(fit$tau2[2]), rho_hat = fit$rho,
      rho_low = if (is.null(ci)) NA_real_ else ci[1, "ci.lb"], rho_high = if (is.null(ci)) NA_real_ else ci[1, "ci.ub"])
  }) |>
  list_rbind() |>
  mutate(on_boundary = abs(rho_hat) > 0.95, rho_used = if_else(on_boundary, 0.5, rho_hat))
write_csv(true_correlation, file.path(output_dir, "true_correlation.csv"))
print(true_correlation, width = Inf)

# Share of tau^2 between papers in the average effects ----
all_estimates <- estimates |> filter(cell == "all")
paper_share <-
  list(corrected = all_estimates, recorded = filter(read_csv(file.path(output_dir, "estimates_recorded.csv"), show_col_types = FALSE), cell == "all"), without = filter(all_estimates, experiment != "horiuchi_1")) |>
  imap(\(x, sample) {
    flat <- rma.mv(estimate, std.error^2, random = ~ 1 | experiment, data = x)
    nested <- rma.mv(estimate, std.error^2, random = ~ 1 | paper / experiment, data = x)
    tibble(sample = sample, sd_between_papers = sqrt(nested$sigma2[1]), sd_within_papers = sqrt(nested$sigma2[2]), paper_share = nested$sigma2[1] / sum(nested$sigma2),
      lrt_p = anova(nested, flat)$pval, papers = n_distinct(x$paper), experiments = nrow(x))
  }) |>
  list_rbind()
write_csv(paper_share, file.path(output_dir, "paper_share.csv"))
print(paper_share, width = Inf)
