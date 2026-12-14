# Coppock, Guess, and Ternovski (2016), Study 2: data and assignment checks ----
# Run from the repository root. Writes output/assignment_check.csv (the assignment procedure's
# test on the 100 strata) and output/descriptives.csv (the counts the page quotes).

source("studies/coppock_guess_ternovski_2016_study_2/data.R")
source("R/assignment.R")

# Assignment: arm sizes within stratum against independent draws ----
# The designed shares are not documented, so the realized overall shares stand in for them.
shares <- dat |> count(Z) |> mutate(prob = n / sum(n)) |> select(Z, prob)
counts <-
  dat |>
  count(block = strata, Z, name = "n") |>
  left_join(shares, by = "Z") |>
  mutate(arm = as.character(Z))
assignment_check <- assignment_procedure(counts)
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)

# Worked check that the test can fail: arm labels permuted across subjects (simple assignment) ----
set.seed(343)
simple <- dat |> mutate(Z = sample(Z)) |> count(block = strata, Z, name = "n") |> left_join(shares, by = "Z")
print(assignment_procedure(simple), width = Inf)

# Counts the page quotes ----
strata_size <- dat |> count(strata)
signers <- lcv |> filter(signed == 1)
descriptives <-
  tribble(
    ~quantity, ~value,
    "n", nrow(dat),
    "n_pub", sum(dat$Z == "pub"),
    "n_fol", sum(dat$Z == "fol"),
    "n_org", sum(dat$Z == "org"),
    "n_strata", nrow(strata_size),
    "strata_min", min(strata_size$n),
    "strata_max", max(strata_size$n),
    "signed_pub", sum(dat$signed[dat$Z == "pub"]),
    "signed_total", sum(dat$signed),
    "tweeted_total", sum(dat$tweeted),
    "days_missing", sum(dat$days_missing),
    "signers_button", sum(signers$tweetbutton == 1),
    "signers_no_button", sum(signers$tweetbutton == 0),
    "tweeted_button", sum(signers$tweeted[signers$tweetbutton == 1]),
    "tweeted_no_button", sum(signers$tweeted[signers$tweetbutton == 0]),
    "followers_r2_on_strata", summary(lm(num_followers_centered ~ factor(strata), dat))$r.squared,
    "signed_adj_r2_on_strata", summary(lm(signed ~ factor(strata), dat))$adj.r.squared,
    "signed_adj_r2_on_covariates", summary(lm(reformulate(covariates, "signed"), dat))$adj.r.squared,
    "no_exposure_probability", sum(is.na(lcv$probexposure)),
    "network_n", nrow(dat_network),
    "network_pub", sum(dat_network$arm_fol == 0 & dat_network$arm_org == 0),
    "network_fol", sum(dat_network$arm_fol),
    "network_org", sum(dat_network$arm_org),
    "network_exposed", sum(dat_network$Z == "exposed"),
    "network_unexposed", sum(dat_network$Z == "unexposed"),
    "unexposed_shown", sum(dat_network$Z == "unexposed" & dat_network$actual_exposure == 1),
    "exposed_not_shown", sum(dat_network$Z == "exposed" & dat_network$actual_exposure == 0),
    "network_signed", sum(dat_network$signed),
    "network_tweeted", sum(dat_network$tweeted),
    "prob_min", min(dat_network$prob_1),
    "prob_max", max(dat_network$prob_1),
    "prob_above_99", sum(dat_network$prob_1 > 0.99),
    "ipw_max", max(dat_network$ipw)
  )
write_csv(descriptives, file.path(output_dir, "descriptives.csv"))
print(descriptives, n = Inf)
