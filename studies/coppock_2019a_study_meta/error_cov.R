# Coppock (2019): how correlated are the sampling errors of one study's estimates within one sample? ----
# Within a study and sample, the estimates share respondents: two outcomes of one treatment (Brader's two immigration
# items), several arms against one control (the nine Patriot Act frames), or two factors of one factorial (McGinty's news
# and policy stories). Their errors are correlated. This script re-runs each study's published regressions (the
# specifications of the maintained analysis_ate_estimates.R) on 1,000 bootstrap resamples of respondents within each
# sample and takes the correlation of the resampled estimates; the bootstrap SDs are compared with the published HC2 SEs.
# Samples are independent of each other. Across studies, the MTurk omnibus surveys put Studies 7 and 9, and Studies 10 to
# 15, on the same respondents, but the IDs in the deposit are study-specific and cannot be linked; with assignments drawn
# independently across studies the cross-study covariance of two difference-in-means estimates is zero to first order, so
# it is left at zero. The MTurk files of mental_illness and system_threat have respondents with an outcome but no weight;
# lm_robust drops them with a warning on every fit, as the published fit does. Run from the repository root.

library(tidyverse)
library(estimatr)

load("~/git_projects/active_maintenance/coppock_2019a/original/coppock_generalizability_studies.RData")
output_dir <- "studies/coppock_2019a_study_meta/output"
pairs <- read_csv(file.path(output_dir, "pairs.csv"), show_col_types = FALSE)

# One study's published regressions on data d (one sample), returned as estimates named "dv:term" ----
coefs <- function(fit, dv) {
  b <- coef(fit)
  b <- b[!names(b) %in% c("(Intercept)", "pid_3Republican")]
  set_names(b, str_c(dv, ":", names(b)))
}
fit_study <- list(
  concealed_carry = \(d) coefs(lm_robust(dv_gun_s ~ Z_gun, weights = weights, data = d, se_type = "none"), "dv_gun_s"),
  immigration = \(d) {
    d <- filter(d, Z_brader_pos_neg != "control")
    c(coefs(lm_robust(brader_num_imm_s ~ Z_brader_pos_neg, weights = weights, data = d, se_type = "none"), "brader_num_imm_s"),
      coefs(lm_robust(brader_neg_impact_s ~ Z_brader_pos_neg, weights = weights, data = d, se_type = "none"), "brader_neg_impact_s"))
  },
  death_penalty = \(d) coefs(lm_robust(CP_dv_s ~ Z_CP_3, weights = weights, data = filter(d, Z_CP_3 != "control"), se_type = "none"), "CP_dv_s"),
  superordinate_id = \(d) coefs(lm_robust(willing_s ~ Z_identity + Z_particularism, data = d, se_type = "none"), "willing_s"),
  patriot_act = \(d) coefs(lm_robust(PA_support_s ~ T1_condition_name, weights = weights, data = d, se_type = "none"), "PA_support_s"),
  elite_endorsements = \(d) {
    d1 <- d |> filter(Z_imm_match != "control") |> mutate(Z_match = Z_imm_match)
    d2 <- d |> filter(Z_fore_match != "control") |> mutate(Z_match = Z_fore_match)
    c(coefs(lm_robust(imm_dv_s ~ Z_match + pid_3, weights = weights, data = d1, se_type = "none"), "imm_dv_s"),
      coefs(lm_robust(fore_dv_s ~ Z_match + pid_3, weights = weights, data = d2, se_type = "none"), "fore_dv_s"))
  },
  mental_illness = \(d) c(
    coefs(lm_robust(mcginty_magazines_s ~ Z_mcginty_news + Z_mcginty_policy, weights = weights, data = d, se_type = "none"), "mcginty_magazines_s"),
    coefs(lm_robust(mcginty_SMI_danger_s ~ Z_mcginty_news + Z_mcginty_policy, weights = weights, data = d, se_type = "none"), "mcginty_SMI_danger_s")),
  system_threat = \(d) c(
    coefs(lm_robust(craig_num_imm_s ~ Z_craig, weights = weights, data = d, se_type = "none"), "craig_num_imm_s"),
    coefs(lm_robust(craig_wol_s ~ Z_craig, weights = weights, data = d, se_type = "none"), "craig_wol_s")),
  expert_economists = \(d) c(
    coefs(lm_robust(agree_1_s ~ Z_expert_1, weights = weights, data = d, se_type = "none"), "agree_1_s"),
    coefs(lm_robust(agree_2_s ~ Z_expert_2, weights = weights, data = d, se_type = "none"), "agree_2_s"),
    coefs(lm_robust(agree_3_s ~ Z_expert_3, weights = weights, data = d, se_type = "none"), "agree_3_s"),
    coefs(lm_robust(agree_4_s ~ Z_expert_4, weights = weights, data = d, se_type = "none"), "agree_4_s"),
    coefs(lm_robust(agree_5_s ~ Z_expert_5, weights = weights, data = d, se_type = "none"), "agree_5_s")),
  free_trade = \(d) coefs(lm_robust(Y_Hiscox_s ~ Z_Hiscox_expert + Z_Hiscox_valence, weights = weights, data = d, se_type = "none"), "Y_Hiscox_s"),
  polarization = \(d) {
    d <- filter(d, Z_Levendusky != "placebo")
    c(coefs(lm_robust(L_ex_s ~ Z_Levendusky, weights = weights, data = d, se_type = "none"), "L_ex_s"),
      coefs(lm_robust(L_dif_s ~ Z_Levendusky, weights = weights, data = d, se_type = "none"), "L_dif_s"))
  },
  frame_breadth = \(d) c(
    coefs(lm_robust(Y_crime_s ~ Z_crime_Y_crime, weights = weights, data = d, se_type = "none"), "Y_crime_s"),
    coefs(lm_robust(Y_health_s ~ Z_health_Y_health, weights = weights, data = d, se_type = "none"), "Y_health_s"),
    coefs(lm_robust(Y_stimulus_s ~ Z_stimulus_Y_stimulus, weights = weights, data = d, se_type = "none"), "Y_stimulus_s"),
    coefs(lm_robust(Y_terror_s ~ Z_terror_Y_terror, weights = weights, data = d, se_type = "none"), "Y_terror_s")))

set.seed(343)
boots <- 1000
cells <- crossing(study = names(fit_study), sample = c("mt", "original"))
draws <-
  pmap(cells, \(study, sample) {
    d <- get(str_c(study, "_stacked"))
    d <- d[d$sample == sample, ]
    point <- fit_study[[study]](d)
    # The point fit must return the published estimates, in the pairs' keys, before it is resampled
    published <- pairs |> filter(study == .env$study) |> select(pair, est = all_of(if (sample == "mt") "estimate_mt" else "estimate_orig"))
    stopifnot(setequal(names(point), published$pair), all(abs(point[published$pair] - published$est) < 1e-9))
    b <- matrix(replicate(boots, fit_study[[study]](d[sample.int(nrow(d), replace = TRUE), ])), nrow = boots, byrow = TRUE)
    colnames(b) <- names(point)
    list(study = study, sample = sample, draws = b)
  })

boot_se <-
  map(draws, \(x) tibble(study = x$study, sample = x$sample, pair = colnames(x$draws), boot_se = apply(x$draws, 2, sd))) |>
  list_rbind() |>
  left_join(pairs |> select(study, pair, se_mt, se_orig) |> pivot_longer(c(se_mt, se_orig), names_to = "sample", values_to = "hc2_se") |> mutate(sample = recode(sample, se_mt = "mt", se_orig = "original")), by = c("study", "sample", "pair")) |>
  mutate(ratio = boot_se / hc2_se)
write_csv(boot_se, file.path(output_dir, "error_boot_se.csv"))

error_cor <-
  map(draws, \(x) {
    if (ncol(x$draws) < 2) return(NULL)
    r <- cor(x$draws)
    as_tibble(r, rownames = "pair_a") |>
      pivot_longer(-pair_a, names_to = "pair_b", values_to = "correlation") |>
      filter(pair_a < pair_b) |>
      mutate(study = x$study, context = if_else(x$sample == "mt", "mt", "orig"), .before = 1)
  }) |>
  list_rbind()
write_csv(error_cor, file.path(output_dir, "error_correlation.csv"))

print(summary(boot_se$ratio))
print(error_cor |> summarize(pairs = n(), mean = mean(correlation), min = min(correlation), max = max(correlation), .by = c(study, context)), n = 40)
