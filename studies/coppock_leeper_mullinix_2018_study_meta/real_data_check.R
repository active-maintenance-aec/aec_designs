# Coppock, Leeper, and Mullinix (2018): the real-data check ----
# Applies the paper's answer strategy to the paired CATEs (pairs.csv) and compares with the maintained reproduction's
# output files: Table 2 (within each of 16 subgroups, the Deming regression of original CATEs on MTurk CATEs across
# studies, `deming::deming` with the two SEs as known error SDs and its default jackknife CI), Table 1 (the same within
# each of 27 studies, across its subgroups), and the text's count of significant differences in CATEs (a z test on the
# difference of two independent CATEs) and of sign disagreements among pairs significant in both samples. Then a failure
# test: one MTurk CATE moved by one SE must break the reproduction. Run from the repository root.

library(tidyverse)
library(deming)

repro <- "~/git_projects/active_maintenance/coppock_leeper_mullinix_2018/maintained/output"
output_dir <- "studies/coppock_leeper_mullinix_2018_study_meta/output"
pairs <- read_csv(file.path(output_dir, "pairs.csv"), show_col_types = FALSE)

# The paper's estimators ----
deming_slope <- function(d) {
  fit <- deming(estimate_original ~ estimate_mt, ystd = se_original, xstd = se_mt, data = d)
  tibble(slope = unname(fit$coefficients[2]), slope_se = unname(fit$se[2]), ci_low = fit$ci[2, 1], ci_high = fit$ci[2, 2])
}

text_counts <- function(d) {
  z_diff <- (d$estimate_original - d$estimate_mt) / sqrt(d$se_original^2 + d$se_mt^2)
  significant_mt <- abs(d$estimate_mt / d$se_mt) > qnorm(0.975)
  significant_original <- abs(d$estimate_original / d$se_original) > qnorm(0.975)
  tibble(
    quantity = c("Difference-in-CATEs significant", "Sign disagreements with both versions significant"),
    value = c(sum(abs(z_diff) > qnorm(0.975)), sum(sign(d$estimate_mt) != sign(d$estimate_original) & significant_mt & significant_original)))
}

reproduce <- function(d) {
  table_2 <- d |> reframe(deming_slope(pick(everything())), .by = group) |> mutate(table = "Table 2", unit = group, .keep = "unused")
  table_1 <- d |> reframe(deming_slope(pick(everything())), .by = study_label) |> mutate(table = "Table 1", unit = study_label, .keep = "unused")
  slopes <- bind_rows(table_2, table_1) |> pivot_longer(c(slope, slope_se, ci_low, ci_high), names_to = "quantity")
  bind_rows(slopes, text_counts(d) |> mutate(table = "Text", unit = "All pairs"))
}

# Published values ----
published <-
  bind_rows(
    read_csv(file.path(repro, "table_2_across_study_correspondence.csv"), show_col_types = FALSE) |> transmute(table = "Table 2", unit = covariate_class, slope, slope_se, ci_low, ci_high),
    read_csv(file.path(repro, "table_1_within_study_correspondence.csv"), show_col_types = FALSE) |> transmute(table = "Table 1", unit = study_label, slope, slope_se, ci_low, ci_high)) |>
  pivot_longer(c(slope, slope_se, ci_low, ci_high), names_to = "quantity", values_to = "published") |>
  bind_rows(
    read_csv(file.path(repro, "text_correspondence_summary.csv"), show_col_types = FALSE) |>
      filter(quantity %in% c("Difference-in-CATEs significant", "Sign disagreements with both versions significant")) |>
      transmute(table = "Text", unit = "All pairs", quantity, published = value))

compare <- function(d) {
  published |>
    left_join(reproduce(d), by = c("table", "unit", "quantity")) |>
    mutate(difference = value - published, reproduces = abs(difference) < 1e-6)
}

check <- compare(pairs)
write_csv(check, file.path(output_dir, "real_data_check.csv"))
print(check |> summarize(rows = n(), reproduce = sum(reproduces, na.rm = TRUE), missing = sum(is.na(value)), .by = table))

# Seeded failure: the first pair's MTurk CATE moved by one SE ----
seeded <- pairs
seeded$estimate_mt[1] <- seeded$estimate_mt[1] + seeded$se_mt[1]
seeded_check <- compare(seeded)
write_csv(seeded_check, file.path(output_dir, "real_data_check_seeded_failure.csv"))
print(seeded_check |> summarize(rows = n(), reproduce = sum(reproduces, na.rm = TRUE), .by = table))
stopifnot(all(check$reproduces), !all(seeded_check$reproduces))
