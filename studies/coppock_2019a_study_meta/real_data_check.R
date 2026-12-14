# Coppock (2019): the real-data check ----
# Applies the paper's answer strategy to the 40 paired estimates (pairs.csv) and compares with the published values: the
# Pearson correlation of the MTurk and original estimates over all 40 (Introduction and Results I, 0.85), over the ten
# with a TESS/GfK version (0.90), and of GfK with MTurk (0.96) and with the original (0.85); and the replication count of
# Results I: of the 25 coefficients significant (p <= 0.05) in the original studies, 18 are significant on MTurk, and of
# the 15 not significant, 11 are not significant on MTurk, a rate of 72.5 percent. Significance takes no account of sign
# (none of the 18 disagree in sign). Each value is checked twice: against the printed value at its printed digits, which
# is independent of pairs.csv, and against the maintained reproduction's value (ground truth value_rewrite) to 1e-9. Then
# a failure test: one MTurk estimate moved by two SEs must break the reproduction. Run from the repository root.

library(tidyverse)

output_dir <- "studies/coppock_2019a_study_meta/output"
pairs <- read_csv(file.path(output_dir, "pairs.csv"), show_col_types = FALSE)
ground_truth <- read_csv("~/git_projects/active_maintenance/coppock_2019a/ground_truth/coppock_2019a_ground_truth.csv", show_col_types = FALSE)

reproduce <- function(d) {
  g <- filter(d, !is.na(estimate_gfk))
  sig_orig <- d$p_orig <= 0.05
  sig_mt <- d$p_mt <= 0.05
  tibble(
    claim_id = c("intro_correlation", "results_cor_mt_orig_gfk", "results_cor_gfk_mt", "results_cor_gfk_orig", "results_orig_sig", "results_replicated", "results_orig_nonsig", "results_nonsig_maintained", "results_replication_rate"),
    quantity = c("Pearson correlation, MTurk and original, 40 pairs", "Pearson correlation, MTurk and original, 10 with GfK", "Pearson correlation, GfK and MTurk", "Pearson correlation, GfK and original", "Significant in the original", "Of those, significant on MTurk", "Not significant in the original", "Of those, not significant on MTurk", "Replication rate (percent)"),
    value = c(cor(d$estimate_mt, d$estimate_orig), cor(g$estimate_mt, g$estimate_orig), cor(g$estimate_gfk, g$estimate_mt), cor(g$estimate_gfk, g$estimate_orig),
      sum(sig_orig), sum(sig_orig & sig_mt), sum(!sig_orig), sum(!sig_orig & !sig_mt), 100 * mean(sig_orig == sig_mt)))
}

published <- ground_truth |> distinct(claim_id, .keep_all = TRUE) |> select(claim_id, printed = value_paper, digits, maintained = value_rewrite)

compare <- function(d) {
  reproduce(d) |>
    left_join(published, by = "claim_id") |>
    mutate(matches_printed = round(value, digits) == round(printed, digits), matches_maintained = abs(value - maintained) < 1e-9, reproduces = matches_printed & matches_maintained)
}

check <- compare(pairs)
stopifnot(nrow(check) == 9, !anyNA(check$printed))
write_csv(check, file.path(output_dir, "real_data_check.csv"))
print(check |> select(quantity, value, printed, maintained, reproduces), width = 200)

# Seeded failure: the first pair's MTurk estimate moved by two SEs ----
seeded <- pairs
seeded$estimate_mt[1] <- seeded$estimate_mt[1] + 2 * seeded$se_mt[1]
seeded_check <- compare(seeded)
write_csv(seeded_check, file.path(output_dir, "real_data_check_seeded_failure.csv"))
print(seeded_check |> select(quantity, value, printed, matches_printed, matches_maintained), width = 200)
stopifnot(all(check$reproduces), !all(seeded_check$reproduces))
