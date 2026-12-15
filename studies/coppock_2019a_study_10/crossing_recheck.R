# Coppock (2019), Studies 10 and 11: recheck of the near-0.8 crossing cells at more simulations ----
# Run from the repository root. Sources the study's own declaration (variations.R up to its diagnosis
# section, so nothing in variations.R or output/variations.csv is touched, with the worker count cut
# from 3 to 2) and rediagnoses the three designs whose cells decide a page claim, under the published
# (Additive) estimator at the as-run share of 0.5:
#   differs 0.2 at 12,000: GfK's expert effect of 0.1 (0.814 at 500; page: first passes at 12,000);
#   differs 0.3 at 12,000: original minus MTurk on the expert statement (0.834; page: first passes);
#   differs 0.3 at 20,000: original minus MTurk on the negative argument (0.806; page: first passes)
#     and on the both-sides argument (0.798; page: does not).
# CR_SIMS sets the simulations (default 4000). Writes output/crossing_recheck.csv; CR_OUT overrides
# the file for a timing run.

src <- readLines("studies/coppock_2019a_study_10/variations.R")
src <- sub("workers = 3", "workers = 2", src, fixed = TRUE)
eval(parse(text = src[seq_len(grep("^# Diagnosis ----", src) - 1)]))

sims_new <- as.integer(Sys.getenv("CR_SIMS", "4000"))
cells <- tribble(
  ~model, ~n, ~inquiry,
  "Ex ante, both factors, differs, effect = 0.2", 12000, "gfk_expert",
  "Ex ante, both factors, differs, effect = 0.3", 12000, "diff_original_expert",
  "Ex ante, both factors, differs, effect = 0.3", 20000, "diff_original_negative",
  "Ex ante, both factors, differs, effect = 0.3", 20000, "diff_original_both"
)
designs <- unique(cells[c("model", "n")])
diagnosands <-
  map2(designs$model, designs$n, \(m, size) {
    message(Sys.time(), " ", m, " n = ", size)
    as_tibble(diagnose_design(redesign(variation, model = m, n = size), sims = sims_new, bootstrap_sims = FALSE)$diagnosands_df) |>
      mutate(model = m, n = size)
  }) |>
  list_rbind() |>
  mutate(method = str_remove(estimator, ",.*")) |>
  filter(method == "Additive") |>
  select(model, n, inquiry, method, power_new = power)

old <-
  read_csv(file.path(output_dir, "variations.csv"), show_col_types = FALSE) |>
  filter(share == 0.5, method == "Additive") |>
  select(model, n, inquiry, method, power_old = power)
out <-
  cells |>
  mutate(method = "Additive", share = 0.5) |>
  left_join(diagnosands, by = c("model", "n", "inquiry", "method")) |>
  left_join(old, by = c("model", "n", "inquiry", "method")) |>
  mutate(sims_old = 500, sims_new = sims_new, se_new = sqrt(power_new * (1 - power_new) / sims_new),
    z_vs_old = (power_new - power_old) / sqrt(se_new^2 + power_old * (1 - power_old) / sims_old))
print(out, width = Inf)
write_csv(out, Sys.getenv("CR_OUT", file.path(output_dir, "crossing_recheck.csv")))
