# Kirkland and Coppock (2018), Study 1: recheck of the near-0.8 crossings at 4,000 simulations ----
# Run from the repository root. Sources the declaration in variations.R (everything before its
# "# Diagnosis" section), then diagnoses only the cells that decide the page's claims, under the
# ex ante model with a 5 point nonpartisan AMCE and a 2.5 point partisan one:
#   (n = 1204, tasks = 5): which nonpartisan levels first pass 0.8 at the design as run (six levels were within 0.03 of 0.8);
#   (n = 4800, tasks = 5) and (n = 1204, tasks = 20): the two 24,000-election cells where the 2.5 point
#   difference between election types had power 0.782 and 0.788 for gender.
# CR_SIMS sets the simulations (default 4,000); CR_CELL (1 to 3) runs one cell, so a long run can be split.
# Writes output/crossing_recheck.csv (output/crossing_recheck_cell<k>.csv per cell).

lines <- readLines("studies/kirkland_coppock_2018_study_1/variations.R")
eval(parse(text = lines[seq_len(grep("^# Diagnosis", lines) - 1)]))
plan(multisession, workers = 2)

sims <- as.numeric(Sys.getenv("CR_SIMS", "4000"))
which_cell <- as.numeric(strsplit(Sys.getenv("CR_CELL", "1,2,3"), ",")[[1]])
model <- "Ex ante, effect = 0.05, partisan ratio = 0.5"
cells <- tibble(n = c(1204, 4800, 1204), tasks = c(5, 5, 20))[which_cell, ]
old <- read_csv(file.path(output_dir, "variations.csv"), show_col_types = FALSE)

new <-
  pmap(cells, \(n, tasks) {
    message(Sys.time(), " n = ", n, ", tasks = ", tasks)
    as_tibble(diagnose_design(redesign(variation, model = model, n = n, tasks = tasks), sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
      mutate(n = n, tasks = tasks, sims = sims)
  }) |>
  list_rbind() |>
  mutate(method = method_of(estimator))

recheck <-
  new |>
  select(model, n, tasks, inquiry, method, sims, power_new = power) |>
  left_join(
    mutate(select(old, model, n, tasks, inquiry, method, power_old = power), sims_old = 500),
    by = c("model", "n", "tasks", "inquiry", "method")
  ) |>
  mutate(
    se_new = sqrt(power_new * (1 - power_new) / sims),
    z_old_vs_new = (power_new - power_old) / sqrt(power_old * (1 - power_old) / sims_old + se_new^2)
  )
tag <- if (sims == 4000 && setequal(which_cell, 1:3)) "" else str_c("_", sims, "_cells", str_c(which_cell, collapse = ""))
write_csv(recheck, file.path(output_dir, str_c("crossing_recheck", tag, ".csv")))
print(filter(recheck, str_detect(inquiry, "^(Nonpartisan|Difference)"), abs(power_old - 0.8) < 0.06 | abs(power_new - 0.8) < 0.06), n = Inf, width = Inf)
