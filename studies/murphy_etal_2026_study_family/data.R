# Murphy, Coppock, Hill, and Vavreck (2026): the published CATEs, their covariance blocks, and the emotion ratings ----
# Reads the deposit's estimates as rerun by the maintained reproduction (maintained/archive_run: all_cates.rds,
# block_diagonal_vcov.rds, ratings_pid.rds, ad_df_emotions.csv) and keeps what the meta-analysis design needs: one row
# per CATE (outcome by week by party by ad) with its signed estimate, and for each of the four dvs the rows, the
# ad's rating on each of the three emotion indices among that party, and the dv's block-diagonal covariance. The
# indices are built as in the maintained corrected_slopes.R (and the deposit's estimate_meta_regressions.R), and
# the Sanders favorability rescaling error is left in, since "published" means what the deposit produced.
# Run from the repository root.

library(tidyverse)
library(Matrix)

repro <- "~/git_projects/active_maintenance/murphy_etal_2026"
archive <- file.path(repro, "maintained/archive_run/replication_archive")
output_dir <- "studies/murphy_etal_2026_study_family/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

cates <- read_rds(file.path(archive, "data/estimates/all_cates.rds"))
vcov_cates <- read_rds(file.path(archive, "data/estimates/block_diagonal_vcov.rds"))
ratings <- read_rds(file.path(archive, "data/estimates/ratings_pid.rds"))
tones <- read_csv(file.path(archive, "data/ad_df_emotions.csv"), show_col_types = FALSE)
stopifnot(nrow(cates) == nrow(vcov_cates))

cates <- cates |>
  mutate(
    row = row_number(),
    dv = case_when(
      str_detect(outcome, "favor") ~ "Favorability",
      str_detect(outcome, "general_vote") ~ "Vote Choice",
      outcome == "will_vote" ~ "Turnout Intentions",
      str_detect(outcome, "Base") ~ "Target Issue Support"))

index_wide <- ratings |>
  filter(rating_outcome %in% c("positive_index", "negative_index")) |>
  select(ad_id, pid_3_pre, date, rating_outcome, rating_estimate) |>
  pivot_wider(names_from = rating_outcome, values_from = rating_estimate) |>
  left_join(select(tones, ad_id, emotion_valence), by = join_by(ad_id)) |>
  mutate(intended = case_when(
    emotion_valence == "negative" ~ negative_index - positive_index,
    emotion_valence == "positive" ~ positive_index - negative_index,
    emotion_valence == "both" ~ positive_index + negative_index)) |>
  select(ad_id, pid_3_pre, date, positive_index, negative_index, intended)
stopifnot(!anyDuplicated(index_wide[c("ad_id", "pid_3_pre", "date")]))

panel <- cates |>
  left_join(index_wide, by = join_by(ad_id, pid_3_pre, date), relationship = "many-to-one") |>
  transmute(row, dv, outcome, date, pid_3_pre, ad_id, ad_valence, estimate, std.error, positive_index, negative_index, intended)
stopifnot(!anyNA(panel$positive_index))

# The block structure: each (outcome, week, party) regression is one block, in the row order of the covariance
# matrix; the blocks are written with the rows' position within their dv ----
panel <- panel |>
  mutate(block = str_c(outcome, "|", date, "|", pid_3_pre))
blocks <- panel |>
  group_by(dv) |>
  group_map(\(d, k) {
    v <- as.matrix(vcov_cates[d$row, d$row])
    list(dv = k$dv, rows = d$row, v = v)
  })
write_csv(panel, file.path(output_dir, "cate_estimates.csv"))
write_rds(blocks, file.path(output_dir, "dv_vcov.rds"))
print(panel |> summarize(cates = n(), weeks = n_distinct(date), blocks = n_distinct(block), median_se = median(std.error), .by = dv))
