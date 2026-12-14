# Coppock, Green, and Porter (2026), Survey Study 2: balance and response by arm ----
# Run from the repository root. Writes output/balance_check.csv (an F test of each pre-treatment covariate
# on the arm among the assigned respondents, and the share who answered the post-treatment question by
# control and treated) and output/enrollment_check.csv (the enrolled, assigned, and answering counts).

source("studies/coppock_green_porter_2026_study_s2/data.R")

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

# Enrollment and response ----
enrollment_check <-
  bind_rows(
    tibble(group = "enrolled", n = nrow(survey), answered = sum(!is.na(survey$pid_7_post))),
    dat |> mutate(group = if_else(Z == "control", "assigned control", "assigned video")) |>
      summarize(n = n(), answered = sum(!is.na(Y)), .by = group),
    tibble(group = "assigned", n = nrow(dat), answered = sum(!is.na(dat$Y)))
  ) |>
  mutate(share_answered = answered / n)
write_csv(enrollment_check, file.path(output_dir, "enrollment_check.csv"))
print(enrollment_check)

# The arm sizes ----
write_csv(count(dat, Z, name = "n"), file.path(output_dir, "arm_sizes.csv"))
