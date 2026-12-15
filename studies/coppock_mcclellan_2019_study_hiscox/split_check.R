# Coppock and McClellan (2019), the Hiscox experiment: how the Lucid sample was routed, and the assignment ----
# Run from the repository root after data.R. Writes output/split_check.csv, output/assignment_check.csv, and
# output/crossing_check.csv. The Lucid respondents answered at most one of two experiments here (this one,
# with the Asian disease, and Kam and Simas).

source("studies/coppock_mcclellan_2019_study_hiscox/data.R")
source("R/assignment.R")

library(estimatr)

flags <- lucid |> mutate(in_hiscox = !is.na(Y_Hiscox), in_ks = !is.na(pfp1))
both <- sum(flags$in_hiscox & flags$in_ks)
expected_both <- sum(flags$in_hiscox) * sum(flags$in_ks) / nrow(flags)

# The Hiscox answered set and the Kam and Simas answered set are disjoint ----
answered <- flags |> filter(in_hiscox | in_ks)
share <- mean(answered$in_hiscox)
share_test <- binom.test(sum(answered$in_hiscox), nrow(answered), 0.5)

# Does the split depend on the demographics or the row order? ----
fit <- glm(in_hiscox ~ female_imp + age01_imp + education01_7_imp + income01_imp + ideology01_imp + I(row / 3504), family = binomial, data = answered)
lr <- fit$null.deviance - fit$deviance

# Does the row alignment hold? Age should predict the answer here (a test the five demographics belong to these respondents) ----
age_fit <- lm_robust(Y_Hiscox ~ age01_imp, data = filter(flags, in_hiscox))

# Does answering depend on the assignment? ----
# Among all 3,504 Lucid rows, the share who answered by each arm of each factor.
response_fit <- glm(in_hiscox ~ Z_Hiscox_expert + Z_Hiscox_valence, family = binomial, data = flags)
response_lr <- response_fit$null.deviance - response_fit$deviance

split_check <- tibble(
  quantity = c("Lucid respondents", "Answered this experiment", "Answered Kam and Simas", "Answered both", "Expected to answer both if the rows were unrelated",
    "Answered neither", "Share of answerers in this experiment", "p, share equals one half (exact binomial)",
    "LR chi-square, split on demographics and row order", "df", "p, demographics and row order", "Age coefficient on the answer", "p, age coefficient",
    "LR chi-square, answering on the assigned arms (all 3,504 rows)", "df, answering on arms", "p, answering on arms"),
  value = c(nrow(flags), sum(flags$in_hiscox), sum(flags$in_ks), both, expected_both, sum(!flags$in_hiscox & !flags$in_ks), share, share_test$p.value,
    lr, length(coef(fit)) - 1, pchisq(lr, length(coef(fit)) - 1, lower.tail = FALSE), age_fit$coefficients[["age01_imp"]], age_fit$p.value[["age01_imp"]],
    response_lr, length(coef(response_fit)) - 1, pchisq(response_lr, length(coef(response_fit)) - 1, lower.tail = FALSE))
)
write_csv(split_check, file.path(output_dir, "split_check.csv"))
print(split_check, n = Inf)

# The assignment procedure, from the realized sizes of the declared sample ----
# Eight cells at one eighth each (the product of the two factors' designed shares), then each factor alone.
assignment_check <-
  bind_rows(
    assignment_procedure(count(dat, Z, name = "n") |> mutate(prob = 1 / 8)) |> mutate(test = "Eight cells, one eighth each"),
    assignment_procedure(count(dat, expert, name = "n") |> mutate(prob = 0.5)) |> mutate(test = "Expert statement, one half"),
    assignment_procedure(count(dat, valence, name = "n") |> mutate(prob = 0.25)) |> mutate(test = "Valence, one quarter each")
  ) |>
  relocate(test)
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)

# Are the two factors independent? ----
crossing <- chisq.test(table(dat$expert, dat$valence))
crossing_check <- bind_cols(
  count(dat, expert, valence) |> pivot_wider(names_from = valence, values_from = n) |> mutate(across(where(is.numeric), as.numeric)),
  tibble(chi2 = unname(crossing$statistic), df = unname(crossing$parameter), p = crossing$p.value)
)
write_csv(crossing_check, file.path(output_dir, "crossing_check.csv"))
print(crossing_check, width = Inf)
