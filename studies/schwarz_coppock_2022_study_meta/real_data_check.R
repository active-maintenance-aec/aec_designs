# Schwarz and Coppock (2022): the real-data check ----
# Applies the declared answer strategy (the paper's estimator: DerSimonian-Laird with normal quantiles, and for contrasts a
# z test on the difference between two pooled subgroup estimates treated as independent) to the published estimates and
# compares with the maintained reproduction's output files: the pooled estimate and SE of all 67 experiments
# (figure_1_meta_summary.csv), each subgroup's pooled estimate and SE (figure_2 to figure_4_meta_summary.csv), and each
# contrast's difference, SE, and p-value (figure_2 to figure_4_diff_in_cates_*.csv). The deposit's tau is not in an output
# file; it is computed here from `rmeta::meta.summaries(method = "random")` on the same estimates, which is the paper's
# own function. Then the same estimators without `horiuchi_1` (recorded as an estimate of 0 with an SE of 0.0005 on 22,000
# ratings) and with it replaced by its microdata estimate (horiuchi_microdata.R), and a failure test: one estimate moved by one SE must break the reproduction. Run from the repository root.

suppressMessages(source("studies/schwarz_coppock_2022_study_meta/meta_design.R"))

repro <- "~/git_projects/active_maintenance/schwarz_coppock_2022/maintained/output"
output_dir <- "studies/schwarz_coppock_2022_study_meta/output"
estimates_corrected <- estimates
estimates <- read_csv(file.path(output_dir, "estimates_recorded.csv"), show_col_types = FALSE)

# Published values, read from the maintained output files ----
pub_all <- read_csv(file.path(repro, "figure_1_meta_summary.csv"), show_col_types = FALSE) |>
  transmute(cell = "all", group = "All experiments", published_estimate = estimate, published_se = std.error)
pub_groups <-
  map2(c("gender", "party", "race"), c("figure_3", "figure_4", "figure_2"), \(cell, f) {
    read_csv(file.path(repro, str_c(f, "_meta_summary.csv")), show_col_types = FALSE) |>
      rename(group = 1) |>
      transmute(cell = cell, group, published_estimate = estimate, published_se = std.error)
  }) |>
  list_rbind()
pub_contrasts <-
  tribble(
    ~cell, ~inquiry, ~file, ~comparison,
    "gender", "contrast", "figure_3_diff_in_cates_resp_gender.csv", "Female respondents minus male respondents",
    "party", "contrast", "figure_4_diff_in_cates_resp_pid.csv", "Democratic minus Republican",
    "party", "contrast_2", "figure_4_diff_in_cates_resp_pid.csv", "Independent minus Republican",
    "race", "contrast", "figure_2_diff_in_cates_cand_race.csv", "White candidate minus Black candidate") |>
  mutate(published = pmap(list(file, comparison), \(f, comp) read_csv(file.path(repro, f), show_col_types = FALSE) |> filter(comparison == comp))) |>
  mutate(published_estimate = map_dbl(published, "estimate"), published_se = map_dbl(published, "std.error"), published_p = map_dbl(published, "p.value")) |>
  select(cell, inquiry, comparison, published_estimate, published_se, published_p)

# The declared estimators on a set of estimates ----
declared_values <- function(est) {
  pools <-
    est |>
    summarize(k = n(), pool = list(dl_pool(estimate, std.error)), .by = c(cell, group)) |>
    transmute(cell, group, k, declared_estimate = map_dbl(pool, "mean"), declared_se = map_dbl(pool, "se"), declared_tau = map_dbl(pool, "tau"))
  contrasts <-
    unique(est$cell[est$cell != "all"]) |>
    map(\(cell_name) {
      data <- est |> filter(cell == cell_name) |> transmute(paper, experiment, group, estimate, se = std.error)
      pool_meta(data, "paper", cell_name) |> mutate(cell = cell_name)
    }) |>
    list_rbind() |>
    select(cell, inquiry, declared_estimate = estimate, declared_se = std.error, declared_p = p.value)
  list(pools = pools, contrasts = contrasts)
}

check_reproduction <- function(est) {
  declared <- declared_values(est)
  pools <-
    declared$pools |>
    left_join(bind_rows(pub_all, pub_groups), by = c("cell", "group")) |>
    mutate(quantity = "pooled subgroup estimate", cell_label = cell) |>
    transmute(cell, quantity, label = group, k, published_estimate, declared_estimate, published_se, declared_se,
      published_p = NA_real_, declared_p = NA_real_)
  contrasts <-
    declared$contrasts |>
    left_join(pub_contrasts, by = c("cell", "inquiry")) |>
    transmute(cell, quantity = "contrast", label = comparison, k = NA_integer_, published_estimate, declared_estimate, published_se, declared_se, published_p, declared_p)
  bind_rows(pools, contrasts) |>
    mutate(
      estimate_gap = declared_estimate - published_estimate, se_gap = declared_se - published_se, p_gap = declared_p - published_p,
      reproduces = abs(estimate_gap) < 1e-8 & abs(se_gap) < 1e-8 & (is.na(p_gap) | abs(p_gap) < 1e-8))
}

# The tau in the paper: rmeta::meta.summaries (random), on the same 67 estimates ----
all_estimates <- estimates |> filter(cell == "all")
rmeta_fit <- rmeta::meta.summaries(all_estimates$estimate, all_estimates$std.error, method = "random")
published_tau <- sqrt(rmeta_fit$tau2)

real_data_check <- check_reproduction(estimates)
tau_check <-
  tibble(cell = "all", quantity = "tau (rmeta::meta.summaries)", label = "All experiments", k = nrow(all_estimates), published_estimate = published_tau,
    declared_estimate = dl_pool(all_estimates$estimate, all_estimates$std.error)$tau) |>
  mutate(estimate_gap = declared_estimate - published_estimate, reproduces = abs(estimate_gap) < 1e-8)
real_data_check <- bind_rows(real_data_check, tau_check)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, width = Inf, n = Inf)
stopifnot(all(real_data_check$reproduces))

# The check must fail when an estimate is wrong: move one estimate by one SE ----
broken <- estimates
i <- which(broken$cell == "all" & broken$experiment == "aguilar_1")
broken$estimate[i] <- broken$estimate[i] + broken$std.error[i]
failure <- check_reproduction(broken)
write_csv(failure |> filter(!reproduces) |> select(cell, quantity, label, estimate_gap, se_gap), file.path(output_dir, "real_data_check_seeded_failure.csv"))
stopifnot(any(!failure$reproduces))

# The paper's estimator and the alternatives: as recorded, without horiuchi_1, and with horiuchi_1 from its microdata ----
alternatives <-
  map2(list(estimates, filter(estimates, experiment != "horiuchi_1"), estimates_corrected), c("As recorded", "Without horiuchi_1", "horiuchi_1 from microdata"), \(est, sample) {
    data <- est |> filter(cell == "all") |> transmute(paper, experiment, group, estimate, se = std.error)
    map(estimators_for("all"), \(e) pool_meta(data, e[[2]], "all") |> mutate(estimator = e[[1]])) |>
      list_rbind() |>
      mutate(sample = sample, experiments = nrow(data), papers = n_distinct(data$paper))
  }) |>
  list_rbind()
write_csv(alternatives, file.path(output_dir, "real_data_pooled_all.csv"))
print(alternatives |> select(sample, estimator, inquiry, estimate, std.error), n = Inf)

# Contrasts by every declared estimator, as recorded and without horiuchi_1 (it is in the average-effects cell only) ----
contrast_alternatives <-
  c("gender", "party", "race") |>
  map(\(cell_name) {
    data <- estimates |> filter(cell == cell_name) |> transmute(paper, experiment, group, estimate, se = std.error)
    map(estimators_for(cell_name), \(e) pool_meta(data, e[[2]], cell_name) |> mutate(estimator = e[[1]], cell = cell_name, experiments = n_distinct(data$experiment), papers = n_distinct(data$paper))) |>
      list_rbind()
  }) |>
  list_rbind()
write_csv(contrast_alternatives, file.path(output_dir, "real_data_contrasts_all.csv"))
print(contrast_alternatives |> select(cell, estimator, inquiry, estimate, std.error, p.value), n = Inf)

# The correlation of estimates with SEs, by cell and group ----
write_csv(estimates |> summarize(estimates = n(), median_se = median(std.error), cor_estimate_se = cor(estimate, std.error), .by = c(cell, group)), file.path(output_dir, "estimate_se_correlation.csv"))
