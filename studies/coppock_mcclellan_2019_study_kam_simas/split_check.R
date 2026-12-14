# Coppock and McClellan (2019), the Kam and Simas experiment: was the Lucid sample split at random? ----
# Run from the repository root. The Lucid respondents answered at most one of the two framing
# experiments (this one and the Asian disease experiment). Writes output/split_check.csv.

source("studies/coppock_mcclellan_2019_study_kam_simas/data.R")

flags <- lucid |> mutate(in_ks = !is.na(pfp1), in_ad = !is.na(pfp))
both <- sum(flags$in_ad & flags$in_ks)
expected_both <- sum(flags$in_ad) * sum(flags$in_ks) / nrow(flags)

# The two answered sets are disjoint, and the split's share is not one half ----
answered <- flags |> filter(in_ad | in_ks)
share_test <- binom.test(sum(answered$in_ks), nrow(answered), 0.5)

# Does the split depend on the demographics or the row order? ----
fit <- glm(in_ks ~ female_imp + age01_imp + education01_7_imp + income01_imp + ideology01_imp + I(row / 3504), family = binomial, data = answered)
lr <- fit$null.deviance - fit$deviance

# Arms among the respondents who answered the outcome: all 1,689, and the 1,629 declared ----
arms_all <- count(filter(flags, in_ks), mortalityfirst)
arms_declared <- count(dat, Z)

split_check <- tibble(
  quantity = c("Lucid respondents", "Answered this experiment's outcome", "Answered the Asian disease experiment", "Answered both", "Expected to answer both if the rows were unrelated",
    "Answered neither", "Share of answerers in this experiment", "p, share equals one half (exact binomial)",
    "LR chi-square, split on demographics and row order", "df", "p, demographics and row order",
    "Control arm, all answerers", "Mortality arm, all answerers", "Control arm, declared", "Mortality arm, declared"),
  value = c(nrow(flags), sum(flags$in_ks), sum(flags$in_ad), both, expected_both, sum(!flags$in_ad & !flags$in_ks), mean(answered$in_ks), share_test$p.value,
    lr, length(coef(fit)) - 1, pchisq(lr, length(coef(fit)) - 1, lower.tail = FALSE),
    arms_all$n[arms_all$mortalityfirst == 0], arms_all$n[arms_all$mortalityfirst == 1], arms_declared$n[1], arms_declared$n[2])
)
write_csv(split_check, file.path(output_dir, "split_check.csv"))
print(split_check, n = Inf)
