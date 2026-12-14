# Coppock (2019), Studies 10 and 11: diagnosis of the randomization-inference tests ----
# Run from the repository root. The paper's Table 2 tests whether a comparison's treatment effect
# is constant (Ding, Feller, and Miratrix's shifted Kolmogorov-Smirnov test, rejecting when
# max p <= 0.05). Each test costs about 0.7 seconds (100 permutations at each of 25 effect values), so the twelve
# per simulation cost 8 seconds, against 0.2 for every other estimator. The tests are diagnosed here under six
# models at 200 simulations: the two in which the effect is constant within a sample (the null
# the test is built for, so its rejection rate is its size), the sharp null, and three in which
# it is not (the copula and forest at rho = 1, and a constant shift on a binary outcome, which
# cannot be constant across units). Writes output/ri_diagnosands.csv.

source("studies/coppock_2019a_study_10/data.R")

library(future)
plan(multisession, workers = 3)

source("studies/coppock_2019a_study_10/schedules.R")

ri_models <- c("Sharp null", "Constant, observed DIM", "Constant, sample-specific DIM", "Copula OLS, rho = 1", "Forest, rho = 1",
  "Ex ante, both factors, same, effect = 0.2")
sims <- as.numeric(Sys.getenv("C19_RI_SIMS", "200"))
diagnosis <- diagnose_each("studies/coppock_2019a_study_10/design.R", schedules[ri_models], sims)
write_rds(diagnosis, file.path(output_dir, "ri_diagnosis.rds"))

ri_diagnosands <-
  as_tibble(diagnosis$diagnosands_df) |>
  filter(str_detect(estimator, "^RI test")) |>
  transmute(design = model, sample = str_remove(estimator, "^RI test, "), comparison = term, n_sims, rejection_rate = power)
write_csv(ri_diagnosands, file.path(output_dir, "ri_diagnosands.csv"))
print(ri_diagnosands, n = Inf)
