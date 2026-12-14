# Aggarwal et al. (2023), Study 1: diagnosis ----
# The model grid crosses the ATE (minus, zero, and plus the paper's equivalence bound of one third of a point) with the
# difference in CATEs (0, -0.35, -0.7, and -1.4 points; the paper's unadjusted estimate is -0.7), plus the ex post model,
# which takes the four observed bucket CATEs as the true effects. Writes output/diagnosands.csv with a sims column.
# Smoke: AGGARWAL_SMOKE=1 runs 5 simulations in parallel and checks every estimator returned in every model. Run from
# the repository root.

suppressMessages({
  library(future)
  library(future.apply)
})
source("studies/aggarwal_etal_2023_study_1/design.R")

smoke <- identical(Sys.getenv("AGGARWAL_SMOKE"), "1")
sims <- if (smoke) 5 else 1000
output_dir <- "studies/aggarwal_etal_2023_study_1/output"
plan(multisession, workers = 4)
set.seed(343)

observed_cates <- read_csv(file.path(output_dir, "real_data_check.csv"), show_col_types = FALSE) |> filter(covariate == "Trump support") |> arrange(level)
stopifnot(identical(observed_cates$level, buckets))

grid_designs <- redesign(design, ate = c(-1, 0, 1) * equivalence_bound, dic = c(0, -0.0035, -0.007, -0.014))
ex_post_design <- redesign(design, bucket_effects = list(observed_cates$estimate))
designs <- c(grid_designs, list(ex_post_design))
names(designs) <- c(str_c("ate ", rep(c(-1, 0, 1) * equivalence_bound, 4), ", dic ", rep(c(0, -0.0035, -0.007, -0.014), each = 3)), "Ex post: observed bucket CATEs")

diagnosis <- diagnose_designs(designs, sims = sims, bootstrap_sims = FALSE)
diagnosands <-
  diagnosis$diagnosands_df |>
  as_tibble() |>
  select(design, any_of(c("ate", "dic")), inquiry, estimator, term, n_sims, mean_estimand, mean_estimate, bias, sd_estimate, rmse, power, coverage) |>
  mutate(sims = sims)
print(diagnosands, n = Inf, width = Inf)

estimator_count <- diagnosands |> filter(!is.na(mean_estimate)) |> count(design)
stopifnot(nrow(estimator_count) == length(designs), all(estimator_count$n == 4))
if (!smoke) write_csv(diagnosands, file.path(output_dir, "diagnosands.csv"))
