# Coppock and Green (2015), twelve lab-field study pairs: the 21 paired standardized effects, one row per effect ----
# Reads the maintained reproduction's standardized_pairs.rds (each row is one treatment effect estimated in a lab study and
# in its field counterpart, both divided by the control group's SD, with their SEs) and labfield_groups.rds (group sizes).
# Within a study and a context, effects that share a control group have correlated sampling errors: the covariance of two
# standardized effects that share a control of size n_c is 1 / n_c (the variance of the control mean in control-SD units).
# Gneezy and Rustichini (2004) compare men with men and women with women, so its two effects share no control. The lab
# and field samples share no subjects. Jerit, Barabas, and Clifford contribute one of 17 candidate questions, the one
# that puts the pooled rank correlation at its median (the reproduction's clean_labfield.R). Run from the repository root.

library(tidyverse)

repro <- "~/git_projects/active_maintenance/coppock_green_2015/maintained"
output_dir <- "studies/coppock_green_2015_study_meta/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

groups <- read_rds(file.path(repro, "data", "labfield_groups.rds"))
standardized <- read_rds(file.path(repro, "data", "standardized_pairs.rds"))

# The control row of each effect, as clean_labfield.R's study_specs set it: row 1 everywhere, except Gneezy and Rustichini
# (2004)'s D2, whose control is row 2 (women without competition)
control_n <- function(s, row, context) groups$n[groups$study == s & groups$context == context][row]
pairs <-
  standardized |>
  mutate(control_row = if_else(point_label == "D2", 2L, 1L)) |>
  rowwise() |>
  mutate(
    n_control_lab = if (study == "Jerit, Barabas, and Clifford (2013)") NA_real_ else control_n(study, control_row, "lab"),
    n_control_field = if (study == "Jerit, Barabas, and Clifford (2013)") NA_real_ else control_n(study, control_row, "field")) |>
  ungroup() |>
  transmute(study, pair = point_label, control = paste(study, control_row), estimate_lab = lab_te, se_lab = lab_se, estimate_field = field_te, se_field = field_se, n_control_lab, n_control_field)
stopifnot(nrow(pairs) == 21, n_distinct(pairs$study) == 12, !anyNA(select(pairs, -n_control_lab, -n_control_field)))
write_csv(pairs, file.path(output_dir, "pairs.csv"))

# Sampling-error correlations among effects that share a control, by study and context ----
error_cor <-
  pairs |>
  filter(!is.na(n_control_lab)) |>
  select(study, control, pair, se_lab, se_field, n_control_lab, n_control_field) |>
  (\(d) inner_join(d, d, by = c("study", "control"), suffix = c("_a", "_b"), relationship = "many-to-many"))() |>
  filter(pair_a < pair_b) |>
  transmute(study, pair_a, pair_b,
    lab = (1 / n_control_lab_a) / (se_lab_a * se_lab_b),
    field = (1 / n_control_field_a) / (se_field_a * se_field_b)) |>
  pivot_longer(c(lab, field), names_to = "context", values_to = "correlation")
write_csv(error_cor, file.path(output_dir, "error_correlation.csv"))

print(pairs |> summarize(pairs = n(), studies = n_distinct(study), median_se_lab = median(se_lab), median_se_field = median(se_field), sd_lab = sd(estimate_lab), sd_field = sd(estimate_field)))
print(pairs |> count(study, name = "effects") |> count(effects, name = "studies"))
print(error_cor, n = 30)
