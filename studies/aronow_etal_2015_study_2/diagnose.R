# Aronow et al. (2015), Study 2: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/assignment_check.csv, output/support_check.csv, and
# output/fidelity_check.csv. AEC2_SMOKE=<folder> runs three models for a few simulations into
# <folder>/output and stops after the real-data check (which runs first, so a masked column fails
# before the diagnosis, not after it).

source("studies/aronow_etal_2015_study_2/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/aronow_etal_2015_study_2/schedules.R")
source("studies/aronow_etal_2015_study_2/design.R")

sims <- as.numeric(Sys.getenv("AEC2_SIMS", "500"))
smoke <- Sys.getenv("AEC2_SMOKE", "") != ""
if (smoke) {
  output_dir <- file.path(Sys.getenv("AEC2_SMOKE"), "output")
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
}

# Assignment procedure: the arm sizes against the designed shares ----
# The paper, the instrument, and the code are silent on how each list was assigned, so
# assignment_procedure() decides: on the five lists' arm sizes against one half, and on the 32
# joint cells of the five assignments against one thirty-second each (which also tests that the
# five assignments are independent). Question order is tested on its two arm sizes.
source("R/assignment.R")
list_sizes <-
  map(1:5, \(k) dat |> count(arm = .data[[str_glue("Z{k}")]], name = "n") |> mutate(block = str_glue("list {k}"), prob = 0.5)) |>
  list_rbind()
joint_sizes <-
  dat |>
  mutate(cell = str_c(Z1, Z2, Z3, Z4, Z5, sep = "/")) |>
  count(cell, name = "n") |>
  complete(cell = str_c(rep(c("control", "treatment"), each = 16), rep(rep(c("control", "treatment"), each = 8), 2), rep(rep(c("control", "treatment"), each = 4), 4),
    rep(rep(c("control", "treatment"), each = 2), 8), rep(c("control", "treatment"), 16), sep = "/"), fill = list(n = 0)) |>
  mutate(prob = 1 / 32)
order_sizes <- dat |> count(arm = listsfirst, name = "n") |> mutate(prob = 0.5)
assignment_check <-
  bind_rows(
    assignment_procedure(list_sizes) |> mutate(sizes = "five lists, each against one half"),
    assignment_procedure(joint_sizes) |> mutate(sizes = "32 joint cells against one thirty-second"),
    assignment_procedure(order_sizes) |> mutate(sizes = "question order, against one half")
  )
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)
list_sizes_out <- list_sizes |> mutate(arm = as.character(arm)) |> select(list = block, arm, n)
write_csv(list_sizes_out, file.path(output_dir, "list_sizes.csv"))
print(list_sizes_out, n = Inf)

# Real data: the declared estimators on the observed outcomes ----
# The paper publishes each estimator separately for Study A (lists after the direct questions,
# n = 506) and Study B (lists first, n = 506): Tables A2 and A5 (the list difference "Standard
# list" and the combined estimate), Tables A3 and A6 (Placebo Test I), and Tables A4 and A7
# (Placebo Test II). The declared estimators are applied to each order's respondents and compared
# with the maintained replication's output (1e-8) and with the printed table at its three
# decimals. The declaration pools both orders (n = 1,012), which no table reports; its estimates
# are listed beside with no published value. Lin has no published counterpart.
published_dir <- "~/git_projects/active_maintenance/aronow_etal_2015/maintained/output"
item_labels <- c(nuclear_power = "Nuclear Power", public_transportation = "Public Transportation", spanish_speaking = "Spanish-speaking",
  muslim_teachers = "Muslim Teachers", cnn = "CNN")
tables <- tribble(
  ~order, ~kind, ~maintained_file, ~printed_table,
  "Study A", "prevalence", "table_a2_rep_study_a_prevalence.csv", "table_a2",
  "Study B", "prevalence", "table_a5_rep_study_b_prevalence.csv", "table_a5",
  "Study A", "placebo_i", "table_a3_rep_study_a_placebo_i.csv", "table_a3",
  "Study B", "placebo_i", "table_a6_rep_study_b_placebo_i.csv", "table_a6",
  "Study A", "placebo_ii", "table_a4_rep_study_a_placebo_ii.csv", "table_a4",
  "Study B", "placebo_ii", "table_a7_rep_study_b_placebo_ii.csv", "table_a7"
)
published <-
  pmap(tables, \(order, kind, maintained_file, printed_table) {
    read_csv(file.path(published_dir, maintained_file), show_col_types = FALSE) |>
      pivot_longer(-item, names_to = "column", values_to = "published_maintained") |>
      mutate(order = order, kind = kind, printed_table = printed_table)
  }) |>
  list_rbind()
claims <-
  read_csv("~/git_projects/active_maintenance/aronow_etal_2015/ground_truth/aronow_etal_2015_ground_truth.csv", show_col_types = FALSE) |>
  filter(str_detect(claim_id, "^table_a[2-7] ::")) |>
  transmute(printed_table = str_extract(claim_id, "^table_a\\d"), item = str_extract(claim, "^[^:]+"), what = str_remove(claim, "^[^:]+: "),
    printed = as.numeric(value_paper), digits)
printed_columns <- tribble(
  ~what, ~column,
  "Standard list", "conv", "Standard list SE", "conv_se", "Combined", "combined", "Combined SE", "combined_se",
  "beta", "beta", "SE", "se", "p-value", "p_value"
)
published <-
  published |>
  inner_join(printed_columns, by = "column") |>
  left_join(claims, by = c("printed_table", "item", "what")) |>
  select(order, kind, item, column, published_maintained, printed, digits)

estimator_steps <- keep(unclass(design), \(step) identical(attr(step, "step_type"), "estimator"))
real_estimates <-
  map(c("Study A", "Study B", "Pooled, declared sample"), \(order) {
    d <- switch(order, "Study A" = filter(dat, listsfirst == 0), "Study B" = filter(dat, listsfirst == 1), dat)
    draw_estimates(reduce(estimator_steps, `+`, .init = declare_model(data = d))) |>
      as_tibble() |>
      mutate(order = order, n = nrow(d))
  }) |>
  list_rbind() |>
  mutate(
    item = item_labels[str_extract(estimator, "^[a-z_]+?(?= (DIM|Lin|Combined|Placebo))")],
    method = str_remove(estimator, "^[a-z_]+ ")
  ) |>
  select(order, n, item, method, estimate, std.error, p.value)
# Each declared estimator's three published columns.
real_data_check <-
  real_estimates |>
  filter(method != "Lin") |>
  mutate(kind = case_when(method %in% c("DIM", "Combined") ~ "prevalence", method == "Placebo I" ~ "placebo_i", .default = "placebo_ii")) |>
  pivot_longer(c(estimate, std.error, p.value), names_to = "quantity", values_to = "declared") |>
  mutate(column = case_when(
    method == "DIM" & quantity == "estimate" ~ "conv", method == "DIM" & quantity == "std.error" ~ "conv_se",
    method == "Combined" & quantity == "estimate" ~ "combined", method == "Combined" & quantity == "std.error" ~ "combined_se",
    str_starts(method, "Placebo") & quantity == "estimate" ~ "beta", str_starts(method, "Placebo") & quantity == "std.error" ~ "se",
    str_starts(method, "Placebo") & quantity == "p.value" ~ "p_value", .default = NA_character_)) |>
  filter(!is.na(column)) |>
  left_join(published, by = c("order", "kind", "item", "column")) |>
  mutate(
    reproduces = abs(declared - published_maintained) < 1e-8,
    matches_printed = round(declared, digits) == printed
  ) |>
  select(order, item, method, quantity, declared, published_maintained, printed, digits, reproduces, matches_printed)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)
print(real_data_check |> filter(order != "Pooled, declared sample") |> summarize(rows = n(), reproduces = sum(reproduces), matches_printed = sum(matches_printed), .by = method))
write_csv(real_estimates |> filter(method == "Lin"), file.path(output_dir, "real_data_lin.csv"))

# Diagnosis ----
if (smoke) schedules <- schedules[c("Sharp null", "Copula OLS, rho = 0", "Ex ante, withholding = 0")]
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = if (smoke) 4 else sims, po_pattern = "_Z\\d_(control|treatment)$")
print(count(diagnosands, design), n = Inf)
print(count(diagnosands, estimator), n = Inf)
if (smoke) quit(save = "no")

# Support: potential outcomes off their support ----
bounds_check <-
  imap(schedules, \(s, m) {
    map(items, \(k) {
      lo <- 0; hi_control <- control_items[k]; hi_treated <- control_items[k] + 1
      y0 <- s[[str_glue("list{k}N_Z{k}_control")]]; y1 <- s[[str_glue("list{k}N_Z{k}_treatment")]]
      tibble(off_support = sum(y0 < 0 | y0 > hi_control | y0 != round(y0)) + sum(y1 < 0 | y1 > hi_treated | y1 != round(y1)),
        effect_off = sum(!(y1 - y0) %in% c(0, 1)))
    }) |> list_rbind(names_to = "item")
  }) |>
  list_rbind(names_to = "design") |>
  summarize(off_support = sum(off_support), effect_not_zero_or_one = sum(effect_off), .by = design)
write_csv(bounds_check, file.path(output_dir, "support_check.csv"))
print(bounds_check, n = Inf)
