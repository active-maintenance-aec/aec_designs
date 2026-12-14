# Coppock (2022), chapter 6: the joint sampling errors of the immediate and ten-day estimates within each cell ----
# A cell's wave-1 and wave-2 estimates come from the same respondents, and its arms often share a control, so all of its
# estimates have correlated errors. This script re-runs the published regressions (the specifications and filters of the
# maintained figure_6.1_and_6.2_table_6.2_and_6.4_persistence.R) on 1,000 resamples of respondents (anon_ID or anon_id)
# within each cell and keeps the full covariance of the cell's 2 x effects estimates. The point fits must reproduce the
# published estimates to 1e-9 before resampling. Respondents are distinct across cells (different samples or studies).
# Run from the repository root.

library(tidyverse)
library(estimatr)

data_dir <- "~/git_projects/active_maintenance/coppock_2022/original_extracted/replication_archive/data"
output_dir <- "studies/coppock_2022_study_meta/output"
pairs <- read_csv(file.path(output_dir, "pairs.csv"), show_col_types = FALSE)
rd <- \(f) read_rds(file.path(data_dir, str_c(f, ".rds")))

# The maintained script's filters ----
patriot_act <- rd("patriot_act_stacked") |> filter(T1_content != "Both", pid_3 != "Independent", !is.na(Y_w1_s), !is.na(Y_w2_s)) |> mutate(T1_content = relevel(T1_content, ref = "Control"), id = anon_ID)
immigration <- rd("immigration_stacked") |> filter(pid_3 != "Independent", !is.na(Y_w1_s), !is.na(Y_w2_s)) |> mutate(Z_brader_pos_neg = relevel(Z_brader_pos_neg, ref = "control"), id = anon_ID)
free_trade <- rd("free_trade_stacked") |> filter(pid_3 != "Independent", Z_Hiscox_valence != "Both", !is.na(Y_w1_s), !is.na(Y_w2_s)) |> mutate(Z_Hiscox_valence = relevel(Z_Hiscox_valence, ref = "Control"), id = anon_ID)
expert_economists <- rd("expert_economists_stacked_long") |> filter(pid_3 != "Independent", !is.na(Y_w1_s), !is.na(Y_w2_s)) |> mutate(id = anon_ID)
opeds <- rd("opeds_long") |> filter(pid_3 != "Independent", !is.na(Y_w1_s), !is.na(Y_w2_s)) |> mutate(id = anon_ID)
frame_breath <- rd("frame_breath_topic") |> filter(pid_3 != "Independent", !is.na(Y_w1_s), !is.na(Y_w2_s)) |> mutate(id = anon_ID)
mw <- rd("GC_study_2_clean") |>
  mutate(Y_w1_s = amount_T2 / sd(amount_T1, na.rm = TRUE), Y_w2_s = amount_T3 / sd(amount_T1, na.rm = TRUE), weights = 1, id = anon_id) |>
  filter(initial_position != "inconsistent_raise", condition_type %in% c("ConYoung_ConOld", "Placebo", "ProYoung_ProOld"), !is.na(Y_w1_s), !is.na(Y_w2_s))
lrl <- rd("GC_study_3_clean") |>
  mutate(Y_w1_s = support_recode_T2 / sd(support_recode_T1, na.rm = TRUE), Y_w2_s = support_recode_T3 / sd(support_recode_T1, na.rm = TRUE), weights = 1, id = anon_id) |>
  filter(condition.factor %in% c("CC", "NN", "PP"), !is.na(Y_w1_s), !is.na(Y_w2_s))

# One regression pair: the treatment coefficients of wave 1 and wave 2, named "w1|label" and "w2|label" ----
fit_pair <- function(d, rhs, labels) {
  f1 <- lm_robust(formula(str_c("Y_w1_s", rhs)), weights = weights, data = d, se_type = "none")
  f2 <- lm_robust(formula(str_c("Y_w2_s", rhs)), weights = weights, data = d, se_type = "none")
  c(set_names(coef(f1)[names(labels)], str_c("w1|", labels)), set_names(coef(f2)[names(labels)], str_c("w2|", labels)))
}
# One fit pair per topic; the treatment term is the first coefficient after the intercept, whatever its factor level name
by_topic <- function(d, rhs, topics, labels = topics) {
  unlist(map2(topics, labels, \(t, l) {
    x <- d[d$topic == t, ]
    fit_pair(x, rhs, set_names(l, names(coef(lm_robust(formula(str_c("Y_w1_s", rhs)), data = x, se_type = "none")))[2]))
  }))
}
ee_topics <- c("Immigration", "Health Care", "Trade with China", "Tax Cut", "Gold Standard")
fb_topics <- c(Crime = "Crime statement", Health = "Health statement", Stimulus = "Stimulus statement", Terror = "Terror statement")
oped_labels <- c(amtrak = "Amtrak op-ed", climate = "Climate op-ed", flat = "Flat tax op-ed", veterans = "Veterans op-ed", wallstreet = "Wallstreet op-ed")
oped_terms <- c(amtrak = "Zamtrak", climate = "Zclimate", flat = "Zpaul", veterans = "Zveterans", wallstreet = "Zwallstreet")

cells <- list(
  list(study = "Chong and Druckman (2010)", data = patriot_act, samples = c("Original Study" = "Original Study", "Mechanical Turk Replication" = "MTurk"),
    fit = \(d) fit_pair(d, "~ T1_content + pid_7", c(T1_contentCon = "Six anti-Patriot Act statements", T1_contentPro = "Six pro-Patriot Act statements"))),
  list(study = "Hiscox (2006)", data = free_trade, samples = c("Mechanical Turk Replication" = "MTurk", "GfK Replication" = "GfK"),
    fit = \(d) c(fit_pair(d, "~ Z_Hiscox_expert + pid_7", c("Z_Hiscox_expertExpert treatment" = "Expert cue")),
      fit_pair(d, "~ Z_Hiscox_valence + pid_7", c(Z_Hiscox_valenceNegative = "Negative frame", Z_Hiscox_valencePositive = "Positive frame")))),
  list(study = "Brader, Valentino, and Suhay (2008)", data = immigration, samples = c("Mechanical Turk Replication" = "MTurk"),
    fit = \(d) fit_pair(d, "~ Z_brader_pos_neg + pid_7", c(Z_brader_pos_negnegative = "Negative article", Z_brader_pos_negpositive = "Positive article"))),
  list(study = "Johnston and Ballard (2016)", data = expert_economists, samples = c("Mechanical Turk Replication" = "MTurk"),
    fit = \(d) by_topic(d, "~ Z_expert_all + pid_7", ee_topics)),
  list(study = "Coppock, Ekins, and Kirby (2018)", data = opeds, samples = c("Mechanical Turk Sample" = "MTurk", "Policy Professional Sample" = "Policy Professionals"),
    fit = \(d) { t <- intersect(names(oped_terms), unique(d$topic)); unlist(map(t, \(x) fit_pair(d[d$topic == x, ], "~ Z + pid_7", set_names(oped_labels[[x]], oped_terms[[x]])))) }),
  list(study = "Hopkins and Mummolo (2017)", data = frame_breath, samples = c("Mechanical Turk Replication" = "MTurk", "GfK Replication" = "GfK"),
    fit = \(d) by_topic(d, "~ Z + pid_7", names(fb_topics), fb_topics)),
  list(study = "Guess and Coppock (2018)", data = mw, samples = c("MTurk"),
    fit = \(d) fit_pair(d, " ~ condition_type + amount_T1", c(condition_typeConYoung_ConOld = "Two anti-minimum wage videos", condition_typeProYoung_ProOld = "Two pro-minimum wage videos"))),
  list(study = "Lord, Ross, and Lepper (1979)", data = lrl, samples = c("MTurk"),
    fit = \(d) fit_pair(d, " ~ condition.factor + support_recode_T1", c(condition.factorCC = "Two con studies", condition.factorPP = "Two pro studies"))))

set.seed(343)
boots <- 1000
results <- list()
for (cl in cells) {
  for (i in seq_along(cl$samples)) {
    d <- if (is.null(names(cl$samples))) cl$data else cl$data[cl$data$sample_label == names(cl$samples)[i], ]
    cell <- str_c(cl$study, ": ", cl$samples[[i]])
    point <- cl$fit(d)
    pub <- pairs |> filter(cell == .env$cell)
    published <- c(set_names(pub$estimate_w1, str_c("w1|", pub$effect)), set_names(pub$estimate_w2, str_c("w2|", pub$effect)))
    stopifnot(setequal(names(point), names(published)), all(abs(point[names(published)] - published) < 1e-9))
    ids <- unique(d$id)
    rows <- split(seq_len(nrow(d)), d$id)[as.character(ids)]
    b <- t(replicate(boots, cl$fit(d[unlist(rows[sample.int(length(ids), replace = TRUE)], use.names = FALSE), ])))
    results[[cell]] <- list(cell = cell, draws = b[, names(published)], respondents = length(ids))
    message(format(Sys.time(), "%H:%M:%S "), cell, ": ", length(ids), " respondents, ", ncol(b), " estimates")
  }
}

covariance <-
  map(results, \(x) {
    v <- cov(x$draws)
    as_tibble(v, rownames = "a") |> pivot_longer(-a, names_to = "b", values_to = "covariance") |> mutate(cell = x$cell, .before = 1)
  }) |>
  list_rbind() |>
  separate_wider_delim(a, "|", names = c("wave_a", "effect_a")) |>
  separate_wider_delim(b, "|", names = c("wave_b", "effect_b"))
write_csv(covariance, file.path(output_dir, "error_covariance.csv"))

boot_se <-
  covariance |>
  filter(wave_a == wave_b, effect_a == effect_b) |>
  transmute(cell, effect = effect_a, wave = wave_a, boot_se = sqrt(covariance)) |>
  pivot_wider(names_from = wave, values_from = boot_se, names_prefix = "boot_se_") |>
  left_join(pairs |> select(cell, effect, se_w1, se_w2), by = c("cell", "effect")) |>
  left_join(covariance |> filter(wave_a == "w1", wave_b == "w2", effect_a == effect_b) |> transmute(cell, effect = effect_a, cov_w1w2 = covariance), by = c("cell", "effect")) |>
  mutate(ratio_w1 = boot_se_w1 / se_w1, ratio_w2 = boot_se_w2 / se_w2, error_cor_w1w2 = cov_w1w2 / (boot_se_w1 * boot_se_w2))
write_csv(boot_se, file.path(output_dir, "error_boot_se.csv"))

print(summary(select(boot_se, ratio_w1, ratio_w2, error_cor_w1w2)))
print(boot_se |> select(cell, effect, error_cor_w1w2), n = 38)
