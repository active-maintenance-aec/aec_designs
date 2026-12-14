# Kirkland and Coppock (2018), Study 2: the weights and the sample, counted ----
# Run from the repository root. Writes output/weights_check.csv, the numbers the page quotes about
# the YouGov weights (Kish design effect, effective sample size, how weighting moves the party
# mix) and about the elections the respondents did not judge.

source("studies/kirkland_coppock_2018_study_2/data.R")

kish <- sum(respondents$weight)^2 / sum(respondents$weight^2)
weights_check <-
  tibble(
    quantity = c(
      "respondents", "mean weight", "minimum weight", "maximum weight", "Kish effective sample size", "Kish design effect",
      "Democratic share, unweighted", "Democratic share, weighted", "Republican share, unweighted", "Republican share, weighted",
      "candidate rows", "elections judged", "elections designed", "respondents judging fewer than five elections", "elections not judged", "Independent respondents"
    ),
    value = c(
      nrow(respondents), mean(respondents$weight), min(respondents$weight), max(respondents$weight), kish, nrow(respondents) / kish,
      mean(respondents$pid == "Democrat"), weighted.mean(respondents$pid == "Democrat", respondents$weight),
      mean(respondents$pid == "Republican"), weighted.mean(respondents$pid == "Republican", respondents$weight),
      nrow(profiles), nrow(first_rows <- filter(elections, slot == 1)), 5 * nrow(respondents), sum(respondents$tasks < 5), 5 * nrow(respondents) - nrow(first_rows), sum(respondents$pid == "Independent")
    )
  )
write_csv(weights_check, file.path(output_dir, "weights_check.csv"))
print(weights_check, n = Inf)
