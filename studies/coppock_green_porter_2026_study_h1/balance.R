# Coppock, Green, and Porter (2026), Hypotheticals Study 1: balance and arm sizes ----
# Run from the repository root. Writes output/balance_check.csv (an F test of each pre-treatment covariate
# on the scenario assignment), output/arm_sizes.csv (the scenario arms by batch), output/batch_check.csv (the labelled batches against pre-treatment party identification), and
# output/response_check.csv (the share answering the post-treatment party identification question by arm).

source("studies/coppock_green_porter_2026_study_h1/data.R")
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

# The arm sizes, overall and by batch ----
arm_sizes <- count(dat, batch, Z, name = "n")
write_csv(arm_sizes, file.path(output_dir, "arm_sizes.csv"))
print(arm_sizes)

# The batch labels against pre-treatment party identification ----
# The share of each labelled batch at 5 to 7 on pre-treatment party identification (Republican side).
batch_check <- survey |> summarize(n = n(), share_5_to_7 = mean(pid_7_pre >= 5), share_1_to_3 = mean(pid_7_pre <= 3), .by = batch_pre)
write_csv(batch_check, file.path(output_dir, "batch_check.csv"))
print(batch_check)

# Response by arm ----
response_check <- dat |> summarize(n = n(), answered = sum(!is.na(Y)), share_answered = mean(!is.na(Y)), .by = Z)
write_csv(response_check, file.path(output_dir, "response_check.csv"))
print(response_check)
