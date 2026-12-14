# Peyton, Huber, and Coppock (2022): how correlated are the sampling errors of the published summary estimates that share respondents? ----
# Each of the 69 effects is a pre-COVID summary and a COVID-era (Lucid YCLS) summary: an inverse-variance fixed-effect pool of
# per-survey estimates (Glass's delta for the non-conjoint effects, AMCEs for the conjoint). Within one survey, the effects of
# one study group share respondents: several outcomes of one treatment (Peyton's first stage and reduced form, Porter's six
# stories, Trump and White's five outcomes, Press's approve and prefer items), several arms against one control (Press's 90/70
# and 90/45 arms), and all 41 conjoint AMCEs from one regression. Their errors are correlated, so the covariance of two pooled
# summaries is sum over surveys s of w_as w_bs cov_s(a, b), with the fixed weights w_as = (1 / se_as^2) / sum_s (1 / se_as^2)
# and the sign the deposit applies before pooling (the absolute value for the conjoint and Trump and White effects, a flip for
# the retrospective Press items). Surveys are independent of one another, so an effect missing from a survey contributes no term.
#
# The per-survey covariance cov_s(a, b) is the HC2 cross-fit: the deposit's per-survey estimates come from lm_robust (HC2) fits of
# a Glass-standardized outcome (the control-group SD is a fixed constant of the fit, which is how the published SE is computed),
# so each fit gives every respondent a score u_i = (X'X)^-1 x_i e_i / sqrt(1 - h_i), the sum of u_ia * u_ib over respondents is the
# covariance of a and b, and a = b reproduces the published HC2 variance exactly. For the conjoint, cov_s is the CR2 vcov() of the
# one lm_robust fit per sample (clustered by respondent; the original is weighted by weight2). The deposit's code is run through
# the maintained reproduction's mechanism (the deposited appendix_section_a.R lines 1 to 2958, with rmeta replaced by the
# metafor fixed-effect pool and the one restored filter), with the study frames snapshotted for the fits here.
#
# Left at zero: covariance across study groups (different randomizations, treated as independent), and between the pre-COVID and YCLS summaries (independent samples). Press's prospective
# and retrospective blocks are checked, not assumed: no respondent has both a prospective and a retrospective arm in any survey, so
# the blocks are uncorrelated by construction. Druckman's three label arms are disjoint sets of respondents within a survey, so
# they come out at zero too. Run from the repository root; it needs network access only if the deposit does (the ManyLabs files).

library(tidyverse)
library(estimatr)

set.seed(343)
start_time <- Sys.time()

output_dir <- "studies/peyton_huber_coppock_2022_study_meta/output"
pairs <- read_csv(file.path(output_dir, "pairs.csv"), show_col_types = FALSE)
multi_clusters <- pairs |> count(cluster) |> filter(n > 1) |> pull(cluster)
stopifnot(setequal(multi_clusters, c("Hainmueller & Hopkins (2015)", "Druckman (2001)", "Peyton (2020)", "Porter et al. (2018)", "Press et al. (2013)", "Trump & White (2018)")))

# Run the deposit through the maintained mechanism ----
repro_dir <- path.expand("~/git_projects/active_maintenance/peyton_huber_coppock_2022")
withr::with_dir(repro_dir, source("maintained/helpers.R", local = TRUE))
sandbox <- file.path(tempdir(), "appendix_sandbox")
unlink(sandbox, recursive = TRUE)
dir.create(sandbox)
walk(list.files(file.path(repro_dir, "original"), full.names = TRUE), \(f) file.symlink(f, file.path(sandbox, basename(f))))

appendix_lines <- read_lines(file.path(repro_dir, "original", "appendix_section_a.R"))[1:2958] |>
  str_replace_all(fixed("rmeta::meta.summaries("), "meta_summaries_fe(")
prospective_filter <- which(appendix_lines == '  filter(str_detect(survey, "Week")) %>% ')
stopifnot(length(prospective_filter) == 1)
appendix_lines[prospective_filter] <- '  filter(str_detect(survey, "Week"), estimate_type == "Unstandardized") %>% '
position_dodgev <- function(height = 0.75, ...) position_dodge(width = height)

# The deposit reuses the name combined_dat, so the Druckman and Press frames are snapshotted when their blocks end
script_env <- environment()
run_lines <- \(lo, hi) withr::with_dir(sandbox, eval(parse(text = paste(appendix_lines[lo:hi], collapse = "\n")), envir = script_env))
run_lines(1, 975)
druckman_frame <- combined_dat
run_lines(976, 1606)
press_frame <- combined_dat
run_lines(1607, 2958)
deposit <- combined_dat |> ungroup()

# HC2 scores ----
# Scores of one lm_robust-style fit, placed on the survey frame's rows (zero for rows the fit drops)
hc2_fit <- function(formula, d, term_pattern, n) {
  d <- as.data.frame(d)
  rownames(d) <- d$.row
  fit <- lm(formula, data = d)
  x <- model.matrix(fit)
  scores <- (x %*% solve(crossprod(x))) * (resid(fit) / sqrt(1 - hatvalues(fit)))
  term <- grep(term_pattern, colnames(x), value = TRUE)
  stopifnot(length(term) == 1)
  score <- numeric(n)
  score[as.integer(rownames(x))] <- scores[, term]
  tibble(est = unname(coef(fit)[term]), se = sqrt(sum(score^2)), score = list(score))
}

survey_slots <- function(frame, specs, cluster, survey) {
  frame <- frame |> mutate(.row = row_number())
  specs |>
    mutate(fit = pmap(list(formula, subset, term_pattern), \(f, s, p) hc2_fit(as.formula(f), frame[s(frame), ], p, nrow(frame)))) |>
    unnest(fit) |>
    transmute(cluster = cluster, survey = survey, effect, sign, est, se, score)
}

# Per-survey fits, mirroring the deposit's blocks ----
all_rows <- \(d) rep(TRUE, nrow(d))

druckman_slots <-
  druckman_frame |>
  ungroup() |>
  group_by(survey, AD_Z_party_sure_thing) |>
  mutate(y_s = glass_delta(Y = AD_Y_sure_thing, Z = AD_Z_gain, level = 0)) |>
  ungroup() |>
  group_split(survey) |>
  map(\(d) {
    d <- mutate(d, .row = row_number())
    d |>
      distinct(AD_Z_party_sure_thing) |>
      mutate(effect = str_replace(as.character(AD_Z_party_sure_thing), "'\n ", "' "), sign = 1) |>
      mutate(fit = map(AD_Z_party_sure_thing, \(g) hc2_fit(y_s ~ AD_Z_gain, d[d$AD_Z_party_sure_thing == g, ], "AD_Z_gain", nrow(d)))) |>
      unnest(fit) |>
      transmute(cluster = "Druckman (2001)", survey = as.character(d$survey[1]), effect, sign, est, se, score)
  }) |>
  list_rbind()

press_specs <- tribble(
  ~effect, ~formula, ~term_pattern, ~sign,
  "Approve Nukes (90/70)", "psv_approve_nuke_binary_s ~ psv_Z_prospective", "70%", 1,
  "Approve Nukes (90/45)", "psv_approve_nuke_binary_s ~ psv_Z_prospective", "45%", 1,
  "Prefer Nukes (90/70)", "psv_prefer_binary_s ~ psv_Z_prospective", "70%", 1,
  "Prefer Nukes (90/45)", "psv_prefer_binary_s ~ psv_Z_prospective", "45%", 1,
  "Approve Strike (Nuclear)", "psv_retrospective_approve_binary_s ~ psv_Z_retrospective", "psv_Z_retrospective", -1,
  "Ethical Strike (Nuclear)", "psv_retrospective_ethical_binary_s ~ psv_Z_retrospective", "psv_Z_retrospective", -1
) |>
  mutate(subset = list(all_rows))
press_slots <-
  press_frame |>
  ungroup() |>
  group_split(survey) |>
  map(\(d) survey_slots(d, press_specs, "Press et al. (2013)", as.character(d$survey[1]))) |>
  list_rbind()

porter_stories <- c(scaramucci = "Scaramucci", pizza = "D.C. Pizzagate", podesta = "Podesta", pedo = "Sex trafficking", obama = "Obama Birtherism", vermont = "Russian hackers")
porter_specs <- \(pre) tibble(
  effect = unname(porter_stories),
  formula = str_c("fakenews_", names(porter_stories), "_Y_std ~ ", if (pre) "treatment_2" else str_c("fakenews_", names(porter_stories), if_else(names(porter_stories) == "vermont", "_Z2", "_Z"))),
  term_pattern = if (pre) "treatment_2" else str_c("fakenews_", names(porter_stories), "_Z"),
  sign = 1,
  subset = list(all_rows)
)
porter_slots <- bind_rows(
  survey_slots(pwk_original, porter_specs(TRUE), "Porter et al. (2018)", "Porter et al. (2018)"),
  survey_slots(pwk_replication, porter_specs(FALSE), "Porter et al. (2018)", "Week 4")
)

tw_outcomes <- c(tw_manip_1_s = "Inequality increased", tw_manip_2_s = "Rich's share of income changed", tw_scale_1_s = "System Justification", tw_scale_2_s = "Institutional Trust", tw_scale_3_s = "Economic System Justification")
tw_specs <- \(pid) tibble(effect = unname(tw_outcomes), formula = str_c(names(tw_outcomes), " ~ tw_Z + ", pid), term_pattern = "^tw_Z", sign = 1, subset = list(all_rows))
tw_slots <- bind_rows(
  survey_slots(tw_original, tw_specs("pid_7n"), "Trump & White (2018)", "Trump & White (2018)"),
  survey_slots(tw_replication, tw_specs("x_pid7"), "Trump & White (2018)", "Week 2")
)

peyton_frame <-
  bind_rows(
    `MTurk sample, Jun 2014` = peyton_original |> filter(experiment == "MTurk_Pols14"),
    `Qualtrics sample, Sep 2014` = peyton_original |> filter(experiment == "GenPop_Pols14"),
    `MTurk sample, Mar 2017` = peyton_original |> filter(experiment == "MTurk_Pols17"),
    `Week 9 Replication` = peyton_rep,
    .id = "survey"
  ) |>
  filter(!is.na(Z_trust))
peyton_specs <- tribble(
  ~effect, ~formula, ~term_pattern, ~sign,
  "Trust in Government", "D ~ Z_trust_n", "Z_trust_n", 1,
  "Redistribution", "Y ~ Z_trust_n", "Z_trust_n", 1
) |>
  mutate(subset = list(all_rows))
peyton_slots <-
  peyton_frame |>
  group_split(survey) |>
  map(\(d) survey_slots(d, peyton_specs, "Peyton (2020)", d$survey[1])) |>
  list_rbind()

sample_of <- \(survey) if_else(survey %in% c("Week 2", "Week 4", "Week 5", "Week 6", "Week 7", "Week 8", "Week 9 Replication", "Week 13", "Week 13 (direct replication)"), "ycls", "pre")
nonconjoint_slots <-
  bind_rows(druckman_slots, press_slots, porter_slots, tw_slots, peyton_slots) |>
  mutate(sample = sample_of(survey), .after = survey)

# Per-survey check against the deposit's rows, and the signs the deposit applies before pooling ----
deposit_rows <- deposit |>
  filter(study_group %in% setdiff(multi_clusters, "Hainmueller & Hopkins (2015)")) |>
  transmute(effect = as.character(study_group_detail), survey = as.character(survey), dep_est = estimate, dep_se = std.error)
nonconjoint_slots <-
  nonconjoint_slots |>
  inner_join(deposit_rows, by = c("effect", "survey")) |>
  mutate(sign = if_else(str_detect(cluster, "Trump"), if_else(dep_est < 0, -1, 1), sign))
stopifnot(nrow(nonconjoint_slots) == nrow(deposit_rows), nrow(deposit_rows) == 72)

# Conjoint: one lm_robust fit per sample, CR2 vcov ----
conjoint_rhs <- ~ gender_ + education_ + language_ + country_ + profession_ + experience_ + employment_ + reason_ + trips_
conjoint_fits <- list(
  pre = lm_robust(update(Chosen_Immigrant ~ ., conjoint_rhs), clusters = CaseID, weights = weight2, data = conjoint_original),
  ycls = lm_robust(update(conjoint_chosen ~ ., conjoint_rhs), clusters = admin_ResponseId, data = conjoint_replication)
)
conjoint_effect <- \(fit) set_names(names(coef(fit)), names(coef(fit)))[-1] |> str_remove("^[^_]+_")
conjoint_v <-
  imap(conjoint_fits, \(fit, sample) {
    terms <- names(coef(fit))[-1]
    sign <- if_else(coef(fit)[terms] < 0, -1, 1)
    v <- vcov(fit)[terms, terms] * outer(sign, sign)
    dimnames(v) <- list(str_remove(terms, "^[^_]+_"), str_remove(terms, "^[^_]+_"))
    tibble(cluster = "Hainmueller & Hopkins (2015)", sample = sample, V = list(v), est = list(sign * coef(fit)[terms] |> set_names(rownames(v))))
  }) |>
  list_rbind()

# Pooling: V = sum over surveys of (g_s g_s') * C_s, with g_as = sign_as * w_as ----
pool_cov <- function(slots) {
  slots |>
    mutate(g = sign * (1 / dep_se^2) / sum(1 / dep_se^2), .by = c(cluster, sample, effect)) |>
    group_split(cluster, sample) |>
    map(\(cs) {
      effects <- sort(unique(cs$effect), method = "radix")
      v <- matrix(0, length(effects), length(effects), dimnames = list(effects, effects))
      for (s in unique(cs$survey)) {
        sub <- filter(cs, survey == s)
        i <- match(sub$effect, effects)
        v[i, i] <- v[i, i] + outer(sub$g, sub$g) * crossprod(do.call(cbind, sub$score))
      }
      est <- cs |> summarize(est = sum(g * est), .by = effect) |> arrange(effect)
      tibble(cluster = cs$cluster[1], sample = cs$sample[1], V = list(v), est = list(set_names(est$est, est$effect)))
    }) |>
    list_rbind()
}
pooled <- bind_rows(pool_cov(nonconjoint_slots), conjoint_v) |> arrange(cluster, sample)

# Gate 1: the diagonal and the point estimates reproduce pairs.csv ----
gate_diagonal <- function(pooled) {
  pooled |>
    mutate(
      effect = map(V, rownames),
      se = map(V, \(v) sqrt(diag(v)))
    ) |>
    select(cluster, sample, effect, se, est) |>
    mutate(est = map(est, unname)) |>
    unnest(c(effect, se, est)) |>
    left_join(
      pairs |> pivot_longer(c(estimate_pre, estimate_ycls, se_pre, se_ycls), names_to = c(".value", "sample"), names_sep = "_") |> select(cluster, sample, effect, pub_est = estimate, pub_se = se),
      by = c("cluster", "sample", "effect")
    ) |>
    summarize(
      effects = n(),
      max_se_relative = max(abs(se / pub_se - 1)),
      max_est_absolute = max(abs(est - pub_est)),
      .by = cluster
    )
}
gate1 <- gate_diagonal(pooled)
print(gate1)
stopifnot(sum(gate1$effects) == 2 * sum(pairs$cluster %in% multi_clusters), all(gate1$max_se_relative < 1e-6), all(gate1$max_est_absolute < 1e-8))

per_survey <- nonconjoint_slots |>
  summarize(effects = n(), max_se_relative = max(abs(se / dep_se - 1)), max_est_absolute = max(abs(est - dep_est)), .by = cluster)
print(per_survey)
stopifnot(all(per_survey$max_se_relative < 1e-8), all(per_survey$max_est_absolute < 1e-8))

# Output rows: upper triangle with the diagonal ----
error_covariance <-
  pooled |>
  mutate(rows = map(V, \(v) {
    idx <- which(upper.tri(v, diag = TRUE), arr.ind = TRUE)
    tibble(effect_a = rownames(v)[idx[, 1]], effect_b = colnames(v)[idx[, 2]], covariance = v[idx], correlation = (v / sqrt(outer(diag(v), diag(v))))[idx])
  })) |>
  select(cluster, sample, rows) |>
  unnest(rows)
write_csv(error_covariance, file.path(output_dir, "error_covariance.csv"))

# Gate 2: every cluster-by-sample correlation matrix is positive definite ----
min_eigen <- pooled |>
  mutate(min_eigenvalue = map_dbl(V, \(v) min(eigen(cov2cor(v), symmetric = TRUE, only.values = TRUE)$values)), effects = map_int(V, nrow)) |>
  select(cluster, sample, effects, min_eigenvalue)
print(min_eigen)
stopifnot(all(min_eigen$min_eigenvalue > 1e-8))

off_diagonal <- error_covariance |> filter(effect_a != effect_b) |> summarize(pairs = n(), min = min(correlation), max = max(correlation), .by = c(cluster, sample))
print(off_diagonal, n = 20)

# Press: do the prospective and retrospective blocks share respondents? ----
press_overlap <- press_frame |>
  ungroup() |>
  summarize(
    prospective = sum(!is.na(psv_Z_prospective)), retrospective = sum(!is.na(psv_Z_retrospective)),
    both = sum(!is.na(psv_Z_prospective) & !is.na(psv_Z_retrospective)), .by = survey
  )
print(press_overlap)
stopifnot(all(press_overlap$both == 0))

# Gate 4: respondent bootstrap of the Press pooled summaries against the analytic correlations ----
# The deposit standardizes Press's four outcomes with one control-group SD computed over all five stacked surveys, so the bootstrap does too
press_sds <- function(d) {
  control_sd <- \(y, z, ref) sd(d[[y]][which(d[[z]] == ref)], na.rm = TRUE)
  c(
    psv_approve_nuke_binary = control_sd("psv_approve_nuke_binary", "psv_Z_prospective", "Nukes 90%; Conventional 90%"),
    psv_prefer_binary = control_sd("psv_prefer_binary", "psv_Z_prospective", "Nukes 90%; Conventional 90%"),
    psv_retrospective_approve_binary = control_sd("psv_retrospective_approve_binary", "psv_Z_retrospective", "Conventional Strike"),
    psv_retrospective_ethical_binary = control_sd("psv_retrospective_ethical_binary", "psv_Z_retrospective", "Conventional Strike")
  )
}
press_delta <- function(d, y, z, ref, arm, sds) {
  d <- d[!is.na(d[[y]]) & !is.na(d[[z]]), ]
  (mean(d[[y]][d[[z]] == arm]) - mean(d[[y]][d[[z]] == ref])) / sds[[y]]
}
press_estimates <- function(d, sds) {
  ref <- "Nukes 90%; Conventional 90%"
  arm <- \(p) str_subset(levels(d$psv_Z_prospective), fixed(p))
  retro_arm <- setdiff(unique(na.omit(d$psv_Z_retrospective)), "Conventional Strike")
  c(
    "Approve Nukes (90/70)" = press_delta(d, "psv_approve_nuke_binary", "psv_Z_prospective", ref, arm("70%"), sds),
    "Approve Nukes (90/45)" = press_delta(d, "psv_approve_nuke_binary", "psv_Z_prospective", ref, arm("45%"), sds),
    "Prefer Nukes (90/70)" = press_delta(d, "psv_prefer_binary", "psv_Z_prospective", ref, arm("70%"), sds),
    "Prefer Nukes (90/45)" = press_delta(d, "psv_prefer_binary", "psv_Z_prospective", ref, arm("45%"), sds),
    "Approve Strike (Nuclear)" = press_delta(d, "psv_retrospective_approve_binary", "psv_Z_retrospective", "Conventional Strike", retro_arm, sds),
    "Ethical Strike (Nuclear)" = press_delta(d, "psv_retrospective_ethical_binary", "psv_Z_retrospective", "Conventional Strike", retro_arm, sds)
  )
}
press_g <- nonconjoint_slots |>
  filter(cluster == "Press et al. (2013)") |>
  mutate(g = sign * (1 / dep_se^2) / sum(1 / dep_se^2), .by = c(sample, effect))
press_frames <- press_frame |> ungroup() |> group_split(survey) |> as.list()
names(press_frames) <- map_chr(press_frames, \(d) as.character(d$survey[1]))
press_pooled <- function(resample, refit_sd = TRUE) {
  frames <- if (resample) map(press_frames, \(d) d[sample.int(nrow(d), replace = TRUE), ]) else press_frames
  sds <- press_sds(list_rbind(unname(if (refit_sd) frames else press_frames)))
  per_survey <- map(frames, press_estimates, sds = sds)
  press_g |>
    mutate(draw_est = map2_dbl(survey, effect, \(s, e) per_survey[[s]][[e]])) |>
    summarize(pooled = sum(g * draw_est), .by = c(sample, effect))
}
point_check <- press_pooled(FALSE) |>
  left_join(pooled |> filter(cluster == "Press et al. (2013)") |> mutate(pub = map(est, enframe, name = "effect", value = "pub")) |> select(sample, pub) |> unnest(pub), by = c("sample", "effect"))
stopifnot(max(abs(point_check$pooled - point_check$pub)) < 1e-8)

# Gate 4 holds the control SD fixed at its full-sample value, which is how the per-survey SE is computed; the comparison with the SD re-estimated in each draw is reported beside it
press_boot <- function(refit_sd) {
  boot_draws <- map(1:500, \(b) press_pooled(TRUE, refit_sd) |> mutate(draw = b)) |> list_rbind()
  boot_cor <-
    boot_draws |>
    group_split(sample) |>
    map(\(d) {
      r <- d |> pivot_wider(names_from = effect, values_from = pooled) |> select(-sample, -draw) |> cor()
      as_tibble(r, rownames = "effect_a") |> pivot_longer(-effect_a, names_to = "effect_b", values_to = "boot_correlation") |> mutate(sample = d$sample[1])
    }) |>
    list_rbind() |>
    filter(effect_a < effect_b)
  compare_cor <- boot_cor |>
    inner_join(error_covariance |> filter(cluster == "Press et al. (2013)", effect_a != effect_b) |> select(sample, effect_a, effect_b, analytic_correlation = correlation), by = c("sample", "effect_a", "effect_b")) |>
    mutate(difference = boot_correlation - analytic_correlation)
  compare_se <- boot_draws |>
    summarize(boot_se = sd(pooled), .by = c(sample, effect)) |>
    inner_join(error_covariance |> filter(cluster == "Press et al. (2013)", effect_a == effect_b) |> transmute(sample, effect = effect_a, analytic_se = sqrt(covariance)), by = c("sample", "effect")) |>
    mutate(ratio = boot_se / analytic_se)
  list(cor = compare_cor, se = compare_se)
}
boot_fixed <- press_boot(refit_sd = FALSE)
print(boot_fixed$cor, n = 40)
print(boot_fixed$se, n = 20)
print(boot_fixed$cor |> summarize(max_abs_difference = max(abs(difference)), mean_abs_difference = mean(abs(difference)), .by = sample))
stopifnot(max(abs(boot_fixed$cor$difference)) < 0.15)
boot_refit <- press_boot(refit_sd = TRUE)
print(boot_refit$cor |> summarize(max_abs_difference = max(abs(difference)), mean_abs_difference = mean(abs(difference)), .by = sample))
print(boot_refit$se |> summarize(min_ratio = min(ratio), max_ratio = max(ratio), .by = sample))

# Gate 3: deliberately broken runs must fail gate 1 ----
broken_drop <- gate_diagonal(pool_cov(filter(nonconjoint_slots, survey != "Aronow et al. (2019)")) |> bind_rows(conjoint_v))
broken_weight <- gate_diagonal(pool_cov(mutate(nonconjoint_slots, dep_se = if_else(survey == "Week 13", dep_se * 1.1, dep_se))) |> bind_rows(conjoint_v))
gate3 <- tibble(
  run = c("drop Aronow et al. (2019)", "perturb Week 13 SEs by 10 percent"),
  max_se_relative = c(max(broken_drop$max_se_relative), max(broken_weight$max_se_relative)),
  max_est_absolute = c(max(broken_drop$max_est_absolute), max(broken_weight$max_est_absolute)),
  gate1_fails = c(any(broken_drop$max_se_relative >= 1e-6 | broken_drop$max_est_absolute >= 1e-8), any(broken_weight$max_se_relative >= 1e-6 | broken_weight$max_est_absolute >= 1e-8))
)
print(gate3)
stopifnot(all(gate3$gate1_fails))

# Gate results ----
checks <- bind_rows(
  gate1 |> transmute(gate = "1 pooled diagonal vs pairs.csv", scope = cluster, statistic = "max relative SE discrepancy", value = max_se_relative, threshold = 1e-6, pass = value < threshold),
  gate1 |> transmute(gate = "1 pooled estimate vs pairs.csv", scope = cluster, statistic = "max absolute estimate discrepancy", value = max_est_absolute, threshold = 1e-8, pass = value < threshold),
  per_survey |> transmute(gate = "1 per-survey fit vs deposit rows", scope = cluster, statistic = "max relative SE discrepancy", value = max_se_relative, threshold = 1e-8, pass = value < threshold),
  min_eigen |> transmute(gate = "2 correlation matrix positive definite", scope = str_c(cluster, " / ", sample), statistic = "min eigenvalue", value = min_eigenvalue, threshold = 1e-8, pass = value > threshold),
  gate3 |> transmute(gate = "3 broken run fails gate 1", scope = run, statistic = "max relative SE discrepancy", value = max_se_relative, threshold = 1e-6, pass = gate1_fails),
  boot_fixed$cor |> summarize(gate = "4 Press bootstrap (SD fixed) vs analytic correlation", scope = "all Press pairs, both samples", statistic = "max absolute difference", value = max(abs(difference)), threshold = 0.15, pass = value < threshold),
  boot_refit$cor |> summarize(gate = "4b Press bootstrap (SD re-estimated), informational", scope = "all Press pairs, both samples", statistic = "max absolute difference", value = max(abs(difference)), threshold = NA_real_, pass = NA)
)
write_csv(checks, file.path(output_dir, "error_cov_checks.csv"))
print(checks, n = 40)
print(Sys.time() - start_time)
