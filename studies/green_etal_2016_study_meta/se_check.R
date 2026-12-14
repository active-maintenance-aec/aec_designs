# Green et al. (2016), the meta-analysis: do the published SEs describe the estimates' sampling variability? ----
# The meta-design draws each experiment's estimate around its true effect at the published SE, and so takes that SE as
# the truth. The outline's check of the normal approximation is the respondent-level design; here the four experiments'
# own declarations (studies 1 to 4) are that design. For each experiment and effect, this script sets the SD of the
# covariate-adjusted estimates under the sharp null (the diagnosis' model that keeps the observed outcomes) and the
# 2,000-simulation size of its HC2 test beside the published SE (the SE the meta-analysis weights by). A ratio of the SD to
# the published SE above 1 means the meta-design's SE is smaller than the experiment's sampling SD. Writes output/se_check.csv.
# Run from the repository root.

library(tidyverse)

studies <- c("Experiment 1" = "green_etal_2016_study_1", "Experiment 2" = "green_etal_2016_study_2", "Experiment 3" = "green_etal_2016_study_3", "Experiment 4" = "green_etal_2016_study_4")
se_check <-
  imap(studies, \(s, experiment) {
    out <- file.path("studies", s, "output")
    size <- read_csv(file.path(out, "size_recheck.csv"), show_col_types = FALSE) |>
      filter(design == "Sharp null", estimator == "IPW covariates") |>
      transmute(cell = if_else(inquiry == "ATE_direct", "direct", "spillover"), sd_sharp_null = sd_estimate, rejection_sharp_null = power, sims = n_sims)
    published <- read_csv(file.path(out, "real_data_check.csv"), show_col_types = FALSE) |>
      filter(estimator == "IPW covariates") |>
      transmute(cell = if_else(inquiry == "ATE_direct", "direct", "spillover"), published_se)
    left_join(size, published, by = "cell") |> mutate(experiment = experiment)
  }) |>
  list_rbind() |>
  mutate(sd_over_published_se = sd_sharp_null / published_se) |>
  select(experiment, cell, published_se, sd_sharp_null, sd_over_published_se, rejection_sharp_null, sims) |>
  arrange(cell, experiment)
write_csv(se_check, "studies/green_etal_2016_study_meta/output/se_check.csv")
print(se_check, width = Inf)
