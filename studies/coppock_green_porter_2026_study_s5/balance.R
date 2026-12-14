# Coppock, Green, and Porter (2026), Survey Study 5: balance and response ----
# Run from the repository root. Writes output/balance_check.csv (an F test of each pre-treatment covariate
# on the arm among the assigned respondents), output/enrollment_check.csv (the enrolled, assigned, and
# answering counts, and the response rates by arm at the second and third waves), output/response_by_dose.csv (response by dose with the placebo conditions pooled), output/arm_sizes.csv, and output/pre_party_id_by_arm.csv (mean pre- and post-treatment party identification by arm), and
# output/ad_set_check.csv (the videos a respondent saw within the three-video dose, against equal shares).

source("studies/coppock_green_porter_2026_study_s5/data.R")
source("R/assignment.R")

# Balance: an F test of the arm in a regression of each covariate on the arm ----
balance_check <-
  tibble(covariate = covariates) |>
  mutate(
    fit = map(covariate, \(x) lm(reformulate("Z", x), data = dat)),
    null = map(covariate, \(x) lm(reformulate("1", x), data = dat)),
    test = map2(fit, null, \(a, b) as_tibble(anova(b, a))[2, ]),
    f_statistic = map_dbl(test, "F"),
    df_num = map_dbl(test, "Df"),
    df_den = map_dbl(fit, "df.residual"),
    p_value = map_dbl(test, "Pr(>F)")
  ) |>
  select(covariate, f_statistic, df_num, df_den, p_value)
write_csv(balance_check, file.path(output_dir, "balance_check.csv"))
print(balance_check)

# Enrollment and response by arm ----
enrollment_check <-
  bind_rows(
    tibble(group = "enrolled", n = nrow(survey), answered = sum(!is.na(survey$pid_7_post)), answered_3 = sum(!is.na(survey$pid_7_post_3))),
    dat |> mutate(group = str_c("assigned ", Z)) |> summarize(n = n(), answered = sum(!is.na(Y)), answered_3 = sum(!is.na(Y3)), .by = group),
    tibble(group = "assigned", n = nrow(dat), answered = sum(!is.na(dat$Y)), answered_3 = sum(!is.na(dat$Y3)))
  ) |>
  mutate(share_answered = answered / n, share_answered_3 = answered_3 / n)
write_csv(enrollment_check, file.path(output_dir, "enrollment_check.csv"))
print(enrollment_check)

# Response by arm, with the placebo conditions pooled as the paper does ----
dose_response <-
  dat |>
  mutate(dose = dosage_continuous) |>
  summarize(n = n(), answered = sum(!is.na(Y)), answered_3 = sum(!is.na(Y3)), .by = dose) |>
  mutate(share_answered = answered / n, share_answered_3 = answered_3 / n) |>
  arrange(dose)
write_csv(dose_response, file.path(output_dir, "response_by_dose.csv"))
print(dose_response)

# The arm sizes ----
write_csv(count(dat, Z, name = "n"), file.path(output_dir, "arm_sizes.csv"))


# Pre-treatment party identification by arm ----
# The strongest covariate, which the adjusted estimators use and the unadjusted one does not.
pre_party_id <- dat |> summarize(pre_mean = mean(pid_7_pre), post_mean = mean(Y), .by = Z)
write_csv(pre_party_id, file.path(output_dir, "pre_party_id_by_arm.csv"))
print(pre_party_id)

# The finer randomization: which videos within each dose ----
# The treatment videos are six (`presidents`, `share_america`, `facts`, `guns`, `weare`, `notaparty`). Three
# videos draw three of them (20 sets); the sets seen are tested against equal shares. Six videos is all
# six. The declaration does not model which videos were seen, so the dose arms pool these sets.
videos <- c("presidents", "share_america", "facts", "guns", "weare", "notaparty")
sets <-
  survey |>
  filter(dosage_continuous == 3) |>
  mutate(set = pmap_chr(across(all_of(videos)), \(...) str_c(videos[c(...) == 1], collapse = "+")))
counts <-
  tibble(set = combn(videos, 3, str_c, collapse = "+")) |>
  left_join(count(sets, set, name = "n"), by = "set") |>
  mutate(n = replace_na(n, 0), prob = 1 / n())
ad_set_check <- assignment_procedure(counts) |> mutate(dose = 3, sets = nrow(counts), .before = 1)
write_csv(ad_set_check, file.path(output_dir, "ad_set_check.csv"))
print(ad_set_check, width = Inf)
print(summarize(filter(survey, dosage_continuous == 6), across(all_of(videos), \(v) mean(v == 1))))
