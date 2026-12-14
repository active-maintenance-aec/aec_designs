# Kirkland and Coppock (2018), Study 2: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/assignment_check.csv, and output/support_check.csv.

source("studies/kirkland_coppock_2018_study_2/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/kirkland_coppock_2018_study_2/schedules.R")

# Assignment procedure, from the realized counts ----
# The paper and the archive are silent on how the party label and the attributes were drawn.
# The label is tested within respondent (the 1,044 respondents who judged five elections: complete
# assignment within a respondent would give 2 or 3 nonpartisan elections each); every attribute
# is tested over all candidate rows against equal shares of its levels (party over partisan rows).
label_counts <-
  profiles |>
  filter(row_number() == 1, .by = c(resp, contest_no)) |>
  mutate(nonpartisan = Party == "non-partisan") |>
  summarize(elections = n(), nonpartisan = sum(nonpartisan), .by = resp)
five <- filter(label_counts, elections == 5)
label_test <-
  five |>
  transmute(block = resp, nonpartisan, partisan = elections - nonpartisan) |>
  pivot_longer(c(nonpartisan, partisan), names_to = "arm", values_to = "n") |>
  mutate(prob = 0.5) |>
  assignment_procedure()
level_test <- function(attribute, rows) {
  counts <- rows |> count(arm = .data[[attribute]]) |> mutate(prob = 1 / n())
  assignment_procedure(counts) |> mutate(attribute = attribute)
}
assignment_check <-
  bind_rows(
    label_test |> mutate(attribute = "Party label shown, within respondent"),
    map(c("Gender", "Age", "Race", "Job", "Political"), \(a) level_test(a, profiles)),
    level_test("Party", filter(profiles, Party != "non-partisan"))
  ) |>
  mutate(
    nonpartisan_share = mean(filter(profiles, row_number() == 1, .by = c(resp, contest_no))$Party == "non-partisan"),
    count_variance = var(five$nonpartisan), count_variance_flips = 5 * 0.25,
    respondents = nrow(five)
  ) |>
  select(attribute, everything())
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)

# Diagnosis ----
source("studies/kirkland_coppock_2018_study_2/design.R")
sims <- as.numeric(Sys.getenv("KIRKLAND_SIMS", "500"))
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = sims, po_pattern = "^(b_|amce_)")
# The estimators are one regression per election type, labeled "Published, nonpartisan" and so on;
# the site reads one estimator per method, so the outputs carry the method alone. An inquiry belongs
# to exactly one regression per method, so no row is merged.
for (file in c("diagnosands.csv", "estimate_quantiles.csv")) {
  path <- file.path(output_dir, file)
  read_csv(path, show_col_types = FALSE) |> mutate(estimator = method_of(estimator)) |> write_csv(path)
}
diagnosands <- read_csv(file.path(output_dir, "diagnosands.csv"), show_col_types = FALSE)
print(diagnosands, n = 20, width = Inf)

# Real data: the declared estimators on the deposited elections ----
# Figure 4 plots the weighted Equation 1, Equation 2, and difference coefficients with the archive's
# standard errors (Stata's CR1 clustered on the respondent id). Figure 6 plots the unweighted ones by
# respondent party. The unweighted regressions on all respondents have no published number; their
# estimates sit beside the weighted ones.
published <-
  bind_rows(
    read_csv(path.expand(published_path), show_col_types = FALSE) |>
      filter(!is.na(estimate)) |>
      mutate(source = "Figure 4, weighted", method = "Published", inquiry = str_c(panel, ": ", label), unweighted_inquiry = str_c("Unweighted ", str_to_lower(panel), ": ", label)),
    read_csv(path.expand(published_het_path), show_col_types = FALSE) |>
      filter(!is.na(estimate)) |>
      mutate(source = str_c("Figure 6, ", party), method = party, inquiry = str_c(party, ", ", str_to_lower(panel), ": ", label), unweighted_inquiry = NA_character_)
  ) |>
  select(source, method, inquiry, unweighted_inquiry, published = estimate, published_se = std.error)

estimates <-
  get_estimates(design, data = prepare(profiles)) |>
  as_tibble() |>
  mutate(method = method_of(estimator)) |>
  select(inquiry, method, estimate, std.error)
pick <- function(method_name) filter(estimates, method == method_name) |> select(-method)

real_data_check <-
  published |>
  left_join(estimates |> rename(declared = estimate, declared_se = std.error), by = c("inquiry", "method")) |>
  left_join(pick("Lin") |> rename(lin = estimate, lin_se = std.error), by = "inquiry") |>
  left_join(pick("Unweighted") |> rename(unweighted_inquiry = inquiry, unweighted = estimate, unweighted_se = std.error), by = "unweighted_inquiry") |>
  mutate(reproduces = round(declared, 6) == round(published, 6) & round(declared_se, 6) == round(published_se, 6)) |>
  select(source, inquiry, published, declared, published_se, declared_se, reproduces, unweighted, unweighted_se, lin, lin_se)
stopifnot(nrow(real_data_check) == 168, nrow(filter(real_data_check, source == "Figure 4, weighted")) == 56)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(count(real_data_check, source, reproduces))

# Structure of the schedules, counted ----
# Every AMCE is a difference of two probabilities, so it lies in [-1, 1]; noise SDs are positive;
# the sharp null's AMCEs are exactly zero; each ex ante model's nonpartisan Male AMCE equals its
# effect; and every model differs from every other (no schedule looked up by the wrong key).
schedule_amces <- map(schedules, \(s) select(s, starts_with("amce_")))
support_check <-
  imap(schedules, \(s, m) {
    amces <- unlist(select(s, starts_with("amce_")))
    tibble(
      design = m,
      respondents = nrow(s),
      amce_outside_bounds = sum(abs(amces) > 1, na.rm = TRUE),
      amce_missing = sum(is.na(amces)),
      noise_sd_not_positive = sum(s$sd_e <= 0),
      max_abs_amce = max(abs(amces)),
      mean_nonpartisan_male = mean(s$amce_np_Male),
      weighted_nonpartisan_male = weighted.mean(s$amce_np_Male, s$weight),
      identical_to_another_model = any(map_lgl(setdiff(names(schedules), m), \(o) isTRUE(all.equal(schedule_amces[[m]], schedule_amces[[o]]))))
    )
  }) |>
  list_rbind()
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf, width = Inf)
