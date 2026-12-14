# Coppock (2017), Study 1: the declared estimators on the real data ----
# Run from the repository root. Applies design.R's estimators to the 5,290 respondents as
# fielded and compares them with the maintained reproduction's Figure 1 (entire sample).
# Writes output/real_data_check.csv.
#
# The paper's standard errors are bootstrap SEs (2,000 resamples in the maintained pipeline), so
# only estimates are held to reproduce; the declared analytic SEs are reported beside them. The
# Lin "Adjusted difference" has no published counterpart.

source("studies/coppock_2017a_study_1/data.R")
source("studies/coppock_2017a_study_1/schedules.R")
source("studies/coppock_2017a_study_1/design.R")

published <-
  read_csv("~/Library/CloudStorage/Dropbox/active_maintenance_aec/remasters/coppock_2017a/maintained_output/figure_1_direct_vs_list_estimates.csv",
    show_col_types = FALSE) |>
  filter(group_key == "entire_sample_1") |>
  transmute(paper_estimator = estimator, published_estimate = est, published_se = se)

real <- mutate(dat, ID = row_number())
check <-
  get_estimates(design, data = real) |>
  as_tibble() |>
  mutate(paper_estimator = case_when(
    estimator == "DIM" ~ "List experiment estimate",
    estimator == "Difference" ~ "Difference",
    estimator == "Published adjusted difference" ~ "Adjusted difference"
  )) |>
  select(estimator, inquiry, paper_estimator, declared_estimate = estimate, declared_se = std.error) |>
  left_join(published, by = "paper_estimator") |>
  mutate(
    reproduces = round(declared_estimate, 4) == round(published_estimate, 4),
    abs_difference = abs(declared_estimate - published_estimate)
  )
write_csv(check, file.path(output_dir, "real_data_check.csv"))
print(check, n = Inf, width = Inf)
