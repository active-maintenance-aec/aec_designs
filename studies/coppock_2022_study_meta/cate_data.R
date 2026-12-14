# Coppock (2022), Persuasion in Parallel, Figure 5.16: the subgroup effects (CATEs) of each experiment, in pairs ----
# Figure 5.16 plots, for six demographic contrasts, each experiment's CATE in one group against its CATE in the other
# (Democrats against Republicans, and so on) and reports the Pearson correlation. The maintained reproduction writes the
# plotted pairs (figure_5.16_cate_pairs.csv) but not their SEs or which experiment each point is, so this script re-runs
# its regressions (the specifications of the maintained figure_5.16_cate_correlations.R, copied below) on the deposit's
# data, keeps the HC2 SEs and the identifiers, and checks the point estimates against the maintained pairs row by row.
# A point is one regression term in one study, sample, and topic. Its two CATEs come from disjoint respondents, so
# their sampling errors are independent; two points' CATEs in the same group come from the same respondents when they
# share a data file and sample (several arms against one control, several topics answered by the same people, or the
# Hiscox expert and valence contrasts of one free-trade experiment), and those errors are correlated. Their correlations
# come from 500 bootstraps of respondents (anon_ID, resampled within each file and sample). Run from the repository root.

library(tidyverse)
library(estimatr)

archive <- "~/git_projects/active_maintenance/coppock_2022/original_extracted/replication_archive/data"
repro <- "~/git_projects/active_maintenance/coppock_2022/maintained/output"
output_dir <- "studies/coppock_2022_study_meta/output"
read_deposit <- \(f) read_rds(file.path(archive, f))
attrs <- c("pid_3", "female", "race_4", "ideo_3", "college", "age_3")
lengthen <- \(d) d |>
  pivot_longer(cols = all_of(attrs), names_to = "attribute", values_to = "level", values_transform = list(level = as.character)) |>
  filter(!is.na(level))

# The maintained script's data, filters, and regressions, one entry per data file. `fits` names each set of regressions
# run on the file: its outcome, treatment, weights, and the variables (beyond attribute and level) it is grouped by ----
files <- list(
  patriot_act = list(data = read_deposit("patriot_act_stacked.rds") |> filter(T1_content != "Both", !is.na(Y_w1_s)),
    fits = list(patriot_act = c(y = "Y_w1_s", z = "T1_content", w = "weights"))),
  immigration = list(data = read_deposit("immigration_stacked.rds") |> filter(!is.na(Y_w1_s)),
    fits = list(immigration = c(y = "Y_w1_s", z = "Z_brader_pos_neg", w = "weights"))),
  free_trade = list(data = read_deposit("free_trade_stacked.rds") |> filter(Z_Hiscox_valence != "both", !is.na(Y_w1_s)),
    fits = list(free_trade_expert = c(y = "Y_w1_s", z = "Z_Hiscox_expert", w = "weights"),
      free_trade_valence = c(y = "Y_w1_s", z = "Z_Hiscox_valence", w = "weights"))),
  expert_economists = list(data = read_deposit("expert_economists_stacked_long.rds") |> filter(!is.na(Y_w1_s)),
    fits = list(expert_economist = c(y = "Y_w1_s", z = "Z_expert_all", w = "weights"))),
  opeds = list(data = read_deposit("opeds_long.rds") |> filter(!is.na(Y_w1_s)),
    fits = list(opeds = c(y = "Y_w1_s", z = "Z", w = "weights", by = "topic"))),
  frame_breath = list(data = read_deposit("frame_breath_topic.rds") |> filter(!is.na(Y_w1_s)),
    fits = list(frame_breath = c(y = "Y_w1_s", z = "Z", w = "weights"))),
  death_penalty = list(data = read_deposit("death_penalty_stacked.rds") |> filter(!is.na(Y_w1_s)),
    fits = list(death_penalty = c(y = "Y_w1_s", z = "Z", w = "weights"))),
  flavin = list(data = read_deposit("flavin_clean.rds") |> filter(!is.na(Z)),
    fits = list(flavin = c(y = "Y_s", z = "Z", w = "weight"))),
  gash_murakami = list(data = read_deposit("gash_murakami_clean.rds") |>
      pivot_longer(cols = c(Ballot, Courts, Legislature), names_to = "topic", values_to = "condition") |> filter(!is.na(condition)),
    fits = list(gash_murakami = c(y = "Y_s", z = "condition", w = "weight", by = "topic"))),
  mutz = list(data = read_deposit("mutz_clean.rds") |> filter(!is.na(Z)), fits = list(mutz = c(y = "Y_s", z = "Z", w = "weight"))),
  trump_white = list(data = read_deposit("trump_white_clean.rds") |> filter(!is.na(Z)), fits = list(trump_white = c(y = "Y_s", z = "Z", w = "weight"))),
  kreps_wallace = list(data = read_deposit("kreps_wallace_clean.rds") |> filter(!is.na(Z)), fits = list(kreps_wallace = c(y = "Y_s", z = "Z", w = "weight"))))
files <- map(files, \(f) {
  if (!"sample_label" %in% names(f$data)) f$data$sample_label <- NA_character_
  f$data <- lengthen(f$data)
  f
})

# The CATEs of one file's data: every fit, by attribute, level, sample, and topic. `se = FALSE` is the bootstrap's fast
# path (weighted least squares coefficients only) ----
fit_cate <- function(x, spec, se) {
  x <- x[!is.na(x[[spec[["y"]]]]) & !is.na(x[[spec[["z"]]]]) & !is.na(x[[spec[["w"]]]]), ]
  form <- reformulate(spec[["z"]], spec[["y"]])
  if (se) return(tidy(lm_robust(form, weights = x[[spec[["w"]]]], data = x)) |> select(term, estimate, std.error))
  # droplevels: the Patriot Act's filtered-out "Both" arm leaves an empty factor level, an all-zero column that
  # lm_robust drops and lm.wfit would pivot on
  if (is.factor(x[[spec[["z"]]]])) x[[spec[["z"]]]] <- droplevels(x[[spec[["z"]]]])
  # A small subgroup can draw a single arm in a resample; it has no CATE in that draw
  if (n_distinct(x[[spec[["z"]]]]) < 2) return(tibble(term = character(), estimate = double()))
  b <- lm.wfit(model.matrix(form, x), x[[spec[["y"]]]], x[[spec[["w"]]]])$coefficients
  tibble(term = names(b), estimate = unname(b))
}
file_cates <- function(f, d, se = TRUE) {
  imap(f$fits, \(spec, study) {
    by <- c("attribute", "level", "sample_label", if (!is.na(spec["by"])) spec[["by"]])
    d |>
      group_by(across(all_of(by))) |>
      reframe(fit_cate(pick(everything()), spec, se)) |>
      filter(term != "(Intercept)") |>
      mutate(study = study)
  }) |>
    list_rbind()
}

# The six contrasts of Figure 5.16: group 1 on the x axis, group 2 on the y axis ----
contrasts <- tribble(
  ~facet, ~attribute, ~level_1, ~level_2,
  "Partisanship", "pid_3", "Democrat", "Republican",
  "Ideology", "ideo_3", "Liberal", "Conservative",
  "Race", "race_4", "White", "Black",
  "Gender", "female", "1", "0",
  "Age", "age_3", "More than 60", "18 - 39",
  "Education", "college", "1", "0")

cates <- imap(files, \(f, file) file_cates(f, f$data) |> mutate(file = file)) |> list_rbind()
point_key <- \(d) str_c(d$study, " | ", replace_na(d$sample_label, "-"), " | ", replace_na(d$topic, "-"), " | ", d$term)
cates <- cates |> mutate(point = point_key(cates), cluster = str_c(file, " | ", replace_na(sample_label, "-")))

# One row per plotted point, in the maintained script's row order (bind_rows of the studies, then pivot_wider), with
# both CATEs and their SEs. Points missing a CATE in either group (a sample with no Black or no young respondents in an
# arm, or with a CATE only in the middle group) are kept here, as in the maintained pairs, and dropped from the
# correlation by complete.obs.
study_order <- c("patriot_act", "immigration", "free_trade_expert", "free_trade_valence", "expert_economist", "opeds", "frame_breath", "death_penalty", "flavin", "gash_murakami", "mutz", "trump_white", "kreps_wallace")
cate_pairs_all <-
  pmap(contrasts, \(facet, attribute, level_1, level_2) {
    x <- cates |> filter(attribute == .env$attribute) |> mutate(study = factor(study, study_order)) |> arrange(study)
    g <- \(l, s) x |> filter(level == l) |> select(point, "estimate_{s}" := estimate, "se_{s}" := std.error)
    x |> distinct(point, study, cluster, sample_label, topic, term) |>
      left_join(g(level_1, 1), by = "point") |> left_join(g(level_2, 2), by = "point") |>
      mutate(facet = facet, study = as.character(study), .before = 1)
  }) |>
  list_rbind()

# Check: the point estimates are the maintained pairs, row for row, and the correlations are the maintained six ----
maintained <- read_csv(file.path(repro, "figure_5.16_cate_pairs.csv"), show_col_types = FALSE)
maintained_cor <- read_csv(file.path(repro, "figure_5.16_cate_correlations.csv"), show_col_types = FALSE)
same <- \(a, b) (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & abs(a - b) < 1e-10)
stopifnot(nrow(cate_pairs_all) == nrow(maintained),
  all(cate_pairs_all$facet == maintained$facet),
  all(same(cate_pairs_all$estimate_1, maintained$estimate_group_1)),
  all(same(cate_pairs_all$estimate_2, maintained$estimate_group_2)))
cate_pairs <- cate_pairs_all |> filter(!is.na(estimate_1), !is.na(estimate_2))
check <- cate_pairs |> summarize(points = n(), correlation = cor(estimate_1, estimate_2), .by = facet) |>
  left_join(maintained_cor |> rename(maintained = correlation), by = "facet")
stopifnot(all(abs(check$correlation - check$maintained) < 1e-12))
print(check)
print(str_glue("{nrow(cate_pairs)} complete pairs of {nrow(cate_pairs_all)} plotted rows"))
write_csv(cate_pairs, file.path(output_dir, "cate_pairs.csv"))

# Bootstrap of respondents within each file and sample ----
set.seed(343)
boots <- if (identical(Sys.getenv("META_SMOKE"), "1")) 10 else 500
resample <- function(d) {
  d |>
    group_by(sample_label) |>
    group_modify(\(x, key) {
      rows <- split(seq_len(nrow(x)), x$anon_ID)
      x[unlist(rows[sample.int(length(rows), length(rows), replace = TRUE)], use.names = FALSE), ]
    }) |>
    ungroup()
}
keep_points <- unique(cate_pairs$point)
draws <- map(seq_len(boots), \(b) {
  imap(files, \(f, file) file_cates(f, resample(f$data), se = FALSE)) |>
    list_rbind() |>
    mutate(point = point_key(pick(everything()))) |>
    filter(point %in% keep_points) |>
    select(point, attribute, level, estimate) |>
    mutate(boot = b)
}) |>
  list_rbind()

# Per facet and group: the bootstrap SD of each CATE against its HC2 SE, and the correlation of the bootstrap draws
# of two CATEs in one cluster (file and sample) ----
side_draws <-
  pmap(contrasts, \(facet, attribute, level_1, level_2) {
    draws |> filter(attribute == .env$attribute, level %in% c(level_1, level_2)) |>
      mutate(facet = facet, side = if_else(level == level_1, 1L, 2L)) |>
      semi_join(cate_pairs |> filter(facet == .env$facet), by = "point")
  }) |>
  list_rbind()
boot_se <-
  side_draws |>
  summarize(boot_sd = sd(estimate), boot_draws = n(), .by = c(facet, side, point)) |>
  left_join(cate_pairs |> pivot_longer(c(se_1, se_2), names_to = "side", values_to = "se", names_transform = \(s) as.integer(str_sub(s, 4))) |>
    select(facet, side, point, se), by = c("facet", "side", "point")) |>
  mutate(ratio = boot_sd / se)
write_csv(boot_se, file.path(output_dir, "cate_boot_se.csv"))

error_correlation <-
  cate_pairs |>
  select(facet, point, cluster) |>
  group_by(facet, cluster) |>
  filter(n() > 1) |>
  reframe(as_tibble(t(combn(point, 2)), .name_repair = \(x) c("point_a", "point_b"))) |>
  ungroup() |>
  cross_join(tibble(side = 1:2)) |>
  mutate(correlation = pmap_dbl(list(facet, side, point_a, point_b), \(f, s, a, b) {
    w <- side_draws |> filter(facet == f, side == s, point %in% c(a, b)) |> select(boot, point, estimate) |> pivot_wider(names_from = point, values_from = estimate)
    cor(w[[a]], w[[b]], use = "complete.obs")
  }))
write_csv(error_correlation, file.path(output_dir, "cate_error_correlation.csv"))

print(cate_pairs |> count(facet, name = "points") |> left_join(cate_pairs |> distinct(facet, cluster) |> count(facet, name = "clusters"), by = "facet"))
print(boot_se |> summarize(min_draws = min(boot_draws), median_ratio = median(ratio), min_ratio = min(ratio), max_ratio = max(ratio), .by = facet))
print(error_correlation |> summarize(pairs = n(), median = median(correlation), min = min(correlation), max = max(correlation), .by = facet))
