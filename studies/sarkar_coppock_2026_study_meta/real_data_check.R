# Sarkar and Coppock (2026): the real-data check ----
# Applies the declared answer strategy (the paper's REML with CR2 on the study) to the published study-level estimates, cell by cell,
# and compares the pooled estimate, its SE, p value, tau, and the Q test's p value with Table 4 as the maintained rerun of
# the deposit's code wrote it (maintained/archive_run/.../output/tables/summary_table_1.tex to _3.tex, read by this script,
# not typed). The maintained repository has no independent rewrite, so the gate compares against a rerun of the deposit's own
# code. Table 4 prints three decimals (p values two), so a gap under half a unit in the last place passes. Then one estimate
# is moved by one SE and the check must fail. Also records the facts the diagnosis needs: the intraclass share of tau^2
# between papers (rma.mv with paper and estimate random effects, and the likelihood-ratio test against the flat model),
# the correlation of estimates with SEs, and the slope of estimates on SEs. Run from the repository root.

suppressMessages(source("studies/sarkar_coppock_2026_study_meta/meta_design.R"))
library(metafor)

output_dir <- "studies/sarkar_coppock_2026_study_meta/output"
tables <- "~/git_projects/active_maintenance/sarkar_coppock_2026/maintained/archive_run/sarkar_coppock_replication_archive/output/tables"

# Published values: Table 4's unstandardized columns, row order SATEs, by religiosity, by affiliation ----
entry <- \(x) str_match(x, "(-?[0-9.]+) \\(([0-9.]+)\\)")[, 2:3] |> apply(2, as.numeric)
published <-
  c(rm = 1, rg = 2, re = 3) |>
  imap(\(i, message) {
    lines <- read_lines(file.path(tables, str_c("summary_table_", i, ".tex"))) |> str_subset("&")
    parts <- str_split(lines, "&") |> map(str_trim)
    tibble(
      cell = cell_labels(message),
      published_k = map_chr(parts, 2) |> as.integer(),
      published_mu = entry(map_chr(parts, 3))[, 1], published_mu_se = entry(map_chr(parts, 3))[, 2], published_p = map_chr(parts, 4) |> as.numeric(),
      published_tau = entry(map_chr(parts, 5))[, 1], published_q_p = map_chr(parts, 6) |> as.numeric())
  }) |>
  list_rbind()

# The real data as the design's data frame ----
real_data <- function(cell_name) {
  cell_data[[cell_name]] |>
    transmute(paper_key = paper, study_key = study_id, estimate, se = std.error)
}

declared <-
  names(cell_data) |>
  map(\(cell_name) {
    data <- real_data(cell_name)
    map(c("paper", "REML", "DL", "mean", "MV"), \(method) pool_meta(data, method) |> mutate(method = method)) |>
      list_rbind() |>
      mutate(cell = cell_name, k = nrow(data), papers = n_distinct(data$paper_key))
  }) |>
  list_rbind()
write_csv(declared, file.path(output_dir, "real_data_pooled_all.csv"))

check_table <- function(declared, published) {
  declared |>
    filter(method == "paper") |>
    select(cell, k, papers, term, estimate, std.error, p.value) |>
    pivot_wider(names_from = term, values_from = c(estimate, std.error, p.value)) |>
    transmute(cell, k, papers, declared_mu = estimate_mu, declared_mu_se = std.error_mu, declared_p = p.value_mu, declared_tau = estimate_tau, declared_q_p = p.value_tau) |>
    left_join(published, by = "cell") |>
    mutate(
      mu_gap = declared_mu - published_mu, mu_se_gap = declared_mu_se - published_mu_se, p_gap = declared_p - published_p, tau_gap = declared_tau - published_tau, q_p_gap = declared_q_p - published_q_p,
      reproduces = k == published_k & abs(mu_gap) <= 0.0005 + 1e-9 & abs(mu_se_gap) <= 0.0005 + 1e-9 & abs(p_gap) <= 0.005 + 1e-9 & abs(tau_gap) <= 0.0005 + 1e-9 & abs(q_p_gap) <= 0.0005 + 1e-9)
}
real_data_check <- check_table(declared, published)
stopifnot(nrow(real_data_check) == 9, !anyNA(real_data_check$published_mu))
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, width = Inf)

# Negative control: move one estimate by one SE in each cell; the check must fail somewhere it should ----
broken <-
  names(cell_data) |>
  map(\(cell_name) {
    data <- real_data(cell_name)
    data$estimate[[1]] <- data$estimate[[1]] + data$se[[1]]
    pool_meta(data, "paper") |> mutate(method = "paper", cell = cell_name, k = nrow(data), papers = n_distinct(data$paper_key))
  }) |>
  list_rbind()
broken_check <- check_table(broken, published) |> select(cell, reproduces, mu_gap, tau_gap, q_p_gap)
write_csv(broken_check, file.path(output_dir, "real_data_check_broken.csv"))
print(broken_check)
stopifnot(!all(broken_check$reproduces), all(real_data_check$reproduces))

# Facts about each cell: nesting, selection into precision, error structure ----
cell_facts <-
  names(cell_data) |>
  map(\(cell_name) {
    data <- real_data(cell_name)
    flat <- rma(data$estimate, sei = data$se, method = "REML")
    nested <- tryCatch(rma.mv(yi = data$estimate, V = data$se^2, random = ~ 1 | paper_key / study_key, data = data, method = "REML"), error = \(e) NULL)
    lrt <- if (is.null(nested)) NA_real_ else tryCatch(anova(rma.mv(yi = data$estimate, V = data$se^2, random = ~ 1 | study_key, data = data, method = "REML"), nested)$pval, error = \(e) NA_real_)
    slope_fit <- tryCatch(rma(data$estimate ~ data$se, sei = data$se, method = "REML"), error = \(e) NULL)
    tibble(
      cell = cell_name, k = nrow(data), papers = n_distinct(data$paper_key), max_per_paper = max(table(data$paper_key)),
      tau_flat = sqrt(flat$tau2), tau_between = if (is.null(nested)) NA_real_ else sqrt(nested$sigma2[[1]]), tau_within = if (is.null(nested)) NA_real_ else sqrt(nested$sigma2[[2]]),
      icc_estimated = if (is.null(nested)) NA_real_ else nested$sigma2[[1]] / sum(nested$sigma2), lrt_p = lrt,
      cor_estimate_se = cor(data$estimate, data$se), se_slope = if (is.null(slope_fit)) NA_real_ else unname(coef(slope_fit)[[2]]), mean_se = mean(data$se),
      mean_estimate = mean(data$estimate), plain_se = sd(data$estimate) / sqrt(nrow(data)))
  }) |>
  list_rbind() |>
  # The share is not identified when every paper has one estimate; where its estimate is zero, 0.5 is used and called hypothesized
  mutate(icc_is_hypothesized = is.na(icc_estimated) | max_per_paper == 1 | icc_estimated < 0.01, icc_used = if_else(icc_is_hypothesized, 0.5, icc_estimated))
write_csv(cell_facts, file.path(output_dir, "cell_facts.csv"))
print(cell_facts, width = Inf)
print(declared |> filter(method != "paper", term == "mu") |> select(cell, method, estimate, std.error), n = Inf)
