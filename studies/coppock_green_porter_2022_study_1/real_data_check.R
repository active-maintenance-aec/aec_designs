# Coppock, Green, and Porter (2022), Study 1: the declared estimators on the real data ----
# Run from the repository root. Applies design.R's estimators to the 853 precincts as fielded
# (the observed arms) and compares them with the maintained reproduction's Table 4.
# Writes output/real_data_check.csv.

source("studies/coppock_green_porter_2022_study_1/data.R")
source("studies/coppock_green_porter_2022_study_1/schedules.R")
source("studies/coppock_green_porter_2022_study_1/design.R")

published <-
  read_csv("~/git_projects/active_maintenance/coppock_green_porter_2022/maintained/output/table_4_vote_share_precinct.csv",
    show_col_types = FALSE) |>
  filter(term %in% c("Z", "treatmentvideo_1", "treatmentvideo_2")) |>
  transmute(table4_model = model, term, published_estimate = estimate, published_se = std.error)

real <- mutate(dat, Z = as.numeric(treatment != "control"))
declared <-
  get_estimates(design, data = real) |>
  as_tibble() |>
  filter(estimator != "Lin any") |>
  mutate(table4_model = case_when(
    str_starts(estimator, "DIM") & term == "Z" ~ "Model 1",
    str_starts(estimator, "OLS") & term == "Z" ~ "Model 2",
    str_starts(estimator, "DIM") ~ "Model 3",
    str_starts(estimator, "OLS") ~ "Model 4"
  )) |>
  select(estimator, inquiry, term, table4_model, declared_estimate = estimate, declared_se = std.error, df)

lin <- get_estimates(design, data = real) |> as_tibble() |> filter(estimator == "Lin any")

check <-
  declared |>
  left_join(published, by = c("table4_model", "term")) |>
  mutate(
    reproduces = round(declared_estimate, 4) == round(published_estimate, 4) & round(declared_se, 4) == round(published_se, 4),
    max_abs_difference = pmax(abs(declared_estimate - published_estimate), abs(declared_se - published_se))
  ) |>
  bind_rows(transmute(lin, estimator, inquiry, term, declared_estimate = estimate, declared_se = std.error, df))
write_csv(check, file.path(output_dir, "real_data_check.csv"))
print(check, n = Inf, width = Inf)
