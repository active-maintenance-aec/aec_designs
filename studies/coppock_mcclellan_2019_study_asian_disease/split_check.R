# Coppock and McClellan (2019), the Asian disease experiment: was the Lucid sample split at random? ----
# Run from the repository root after data.R. The Lucid respondents answered at most one of the
# two framing experiments (this one and Kam and Simas). Writes output/split_check.csv.

source("studies/coppock_mcclellan_2019_study_asian_disease/data.R")

library(estimatr)

flags <- lucid |> mutate(in_ad = !is.na(pfp), in_ks = !is.na(pfp1))
both <- sum(flags$in_ad & flags$in_ks)
expected_both <- sum(flags$in_ad) * sum(flags$in_ks) / nrow(flags)

# The two answered sets are disjoint, and the split's share is not one half ----
answered <- flags |> filter(in_ad | in_ks)
share <- mean(answered$in_ad)
share_test <- binom.test(sum(answered$in_ad), nrow(answered), 0.5)

# Does the split depend on the demographics or the row order? ----
# A likelihood-ratio test of the logit on the five demographics and the row's place in the file.
fit <- glm(in_ad ~ female_imp + age01_imp + education01_7_imp + income01_imp + ideology01_imp + I(row / 3504), family = binomial, data = answered)
lr <- fit$null.deviance - fit$deviance

# Does the row alignment hold? Age should predict the answer here ----
age_fit <- lm_robust(pfp ~ mortality_frame + age01_imp, data = filter(flags, in_ad))

split_check <- tibble(
  quantity = c("Lucid respondents", "Answered this experiment", "Answered Kam and Simas", "Answered both", "Expected to answer both if the rows were unrelated",
    "Answered neither", "Share of answerers in this experiment", "p, share equals one half (exact binomial)",
    "LR chi-square, split on demographics and row order", "df", "p, demographics and row order", "Age coefficient on the answer", "p, age coefficient"),
  value = c(nrow(flags), sum(flags$in_ad), sum(flags$in_ks), both, expected_both, sum(!flags$in_ad & !flags$in_ks), share, share_test$p.value,
    lr, length(coef(fit)) - 1, pchisq(lr, length(coef(fit)) - 1, lower.tail = FALSE), age_fit$coefficients[["age01_imp"]], age_fit$p.value[["age01_imp"]])
)
write_csv(split_check, file.path(output_dir, "split_check.csv"))
print(split_check, n = Inf)
