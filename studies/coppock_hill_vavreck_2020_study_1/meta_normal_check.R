# Coppock, Hill, and Vavreck (2020), Study 1: does the respondent-level design support the meta design? ----
# Run from the repository root after diagnose.R. The meta design draws each experiment's estimate from a normal
# distribution at its published SE. Under each respondent-level model this compares, per experiment, the SD of the
# simulated weekly estimates with the published SE, and the middle 95 percent of the estimates with the width a
# normal distribution of that SD would give (a ratio of 1 is normal). Writes output/normal_approx_check.csv.

library(tidyverse)

output_dir <- "studies/coppock_hill_vavreck_2020_study_1/output"
published <- read_csv(file.path(output_dir, "real_data_check.csv"), show_col_types = FALSE) |> select(inquiry, published_se)
quantiles <- read_csv(file.path(output_dir, "estimate_quantiles.csv"), show_col_types = FALSE) |> select(design, inquiry, q025, q975)

normal_approx_check <-
  read_csv(file.path(output_dir, "diagnosands.csv"), show_col_types = FALSE) |>
  filter(!str_starts(inquiry, "pooled")) |>
  select(design, inquiry, sd_estimate, coverage) |>
  inner_join(published, by = "inquiry") |>
  inner_join(quantiles, by = c("design", "inquiry")) |>
  mutate(sd_to_se = sd_estimate / published_se, width_to_normal = (q975 - q025) / (2 * qnorm(0.975) * sd_estimate)) |>
  summarize(
    experiments = n(),
    sd_to_se_mean = mean(sd_to_se), sd_to_se_min = min(sd_to_se), sd_to_se_max = max(sd_to_se),
    width_to_normal_mean = mean(width_to_normal), width_to_normal_min = min(width_to_normal), width_to_normal_max = max(width_to_normal),
    coverage_mean = mean(coverage),
    .by = design
  )
write_csv(normal_approx_check, file.path(output_dir, "normal_approx_check.csv"))
print(normal_approx_check, width = Inf)
