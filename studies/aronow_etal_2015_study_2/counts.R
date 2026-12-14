# Aronow et al. (2015), Study 2: the sample counts ----
# Run from the repository root. Writes output/sample_check.csv: the deposit's row count, the
# maintained replication's complete-case count, and the declared sample's count by question order.
# The deposit and complete-case counts come from the maintained replication's text_sample_sizes.csv.

source("studies/aronow_etal_2015_study_2/data.R")

maintained_counts <-
  read_csv("~/git_projects/active_maintenance/aronow_etal_2015/maintained/output/text_sample_sizes.csv", show_col_types = FALSE) |>
  filter(experiment == "replication")
sample_check <-
  tibble(
    n_deposited = maintained_counts$n_deposited,
    n_dropped = maintained_counts$n_dropped,
    n_complete = maintained_counts$n_complete,
    n_declared = nrow(dat),
    n_lists_first = sum(dat$listsfirst == 1),
    n_directs_first = sum(dat$listsfirst == 0)
  )
stopifnot(sample_check$n_complete == sample_check$n_declared)
write_csv(sample_check, file.path(output_dir, "sample_check.csv"))
print(sample_check)
