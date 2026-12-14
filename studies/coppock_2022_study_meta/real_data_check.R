# Coppock (2022), chapter 6: does the declared Table 6.2 estimator reproduce the book on the real data? ----
# Three pooled ratios (overall and in each prediction group, DerSimonian and Laird on the published ratios and their
# respondent-bootstrap SEs) against the printed Table 6.2 and the maintained table, and each of the 38 ratios against its
# two estimates, unrounded. The book's bootstrap is unseeded: over 20 seeds the maintained reproduction's pooled values
# run 0.34 to 0.35 (overall), 0.50 to 0.51 (stronger), and 0.21 (weaker), and a pooled value passes if it rounds into that
# range. A seeded failure moves the MTurk veterans op-ed's wave-2 estimate up two SEs (its ratio has the smallest SE but
# one, so it carries weight) and must fail. Run from the repository root.

library(tidyverse)
library(metafor)

output_dir <- "studies/coppock_2022_study_meta/output"
pairs <- read_csv(file.path(output_dir, "pairs.csv"), show_col_types = FALSE)

check <- function(pairs) {
  pooled <- function(d) as.numeric(rma(yi = d$ratio, sei = d$se_ratio, method = "DL")$b)
  values <- c(
    overall = pooled(pairs),
    stronger = pooled(filter(pairs, prediction == "stronger persistence")),
    weaker = pooled(filter(pairs, prediction == "weaker persistence")))
  printed <- tibble(
    quantity = c("overall", "stronger", "weaker"), printed = c(0.34, 0.50, 0.21), maintained = c(0.35, 0.50, 0.21),
    seed_low = c(0.34, 0.50, 0.21), seed_high = c(0.35, 0.51, 0.21)) |>
    mutate(estimate = values[quantity], rounded = round(estimate, 2),
      pass = rounded >= seed_low & rounded <= seed_high & rounded == maintained)
  ratios <- pairs |>
    transmute(quantity = str_c("ratio: ", cell, ": ", effect), estimate = estimate_w2 / estimate_w1, published = ratio,
      pass = abs(estimate - published) < 1e-9)
  bind_rows(printed, ratios)
}

real <- check(pairs)
write_csv(real, file.path(output_dir, "real_data_check.csv"))
seeded <- pairs |>
  mutate(estimate_w2 = if_else(cell == "Coppock, Ekins, and Kirby (2018): MTurk" & effect == "Veterans op-ed", estimate_w2 + 2 * se_w2, estimate_w2)) |>
  mutate(ratio = if_else(cell == "Coppock, Ekins, and Kirby (2018): MTurk" & effect == "Veterans op-ed", estimate_w2 / estimate_w1, ratio)) |>
  check()
write_csv(seeded, file.path(output_dir, "real_data_check_seeded_failure.csv"))

print(real |> filter(!str_starts(quantity, "ratio")) |> select(quantity, estimate, printed, maintained, pass))
print(str_glue("Real data: {sum(real$pass)} of {nrow(real)} pass. Seeded failure: {sum(!seeded$pass)} of {nrow(seeded)} fail."))
print(seeded |> filter(!pass) |> select(quantity, estimate, rounded))
stopifnot(all(real$pass), any(!seeded$pass))
