# Coppock, Ekins, and Kirby (2018), MTurk persistence study: recheck of the near-0.8 crossing cells ----
# Run from the repository root. Sources the study's own declaration (variations.R up to its diagnosis
# section, so nothing in variations.R or output/variations.csv is touched, with the worker count cut
# from 4 to 2) and rediagnoses the two designs that decide the page's recommendations, at the as-run
# share of one sixth to control: a wave 1 effect of 0.3 with 7,000 subjects (published estimator,
# wave 3 power averaged over the five issues 0.80 at 500; Lin 0.85) and a wave 1 effect of 0.2 with
# 14,000 subjects (published 0.76; Lin 0.81). Keeps the wave 3 inquiries under both estimators.
# CR_SIMS sets the simulations (default 4000). Writes output/crossing_recheck.csv; CR_OUT overrides
# the file for a timing run.

src <- readLines("studies/coppock_ekins_kirby_2018_study_mturk/variations.R")
src <- sub("workers = 4", "workers = 2", src, fixed = TRUE)
eval(parse(text = src[seq_len(grep("^# Diagnosis ----", src) - 1)]))

sims_new <- as.integer(Sys.getenv("CR_SIMS", "4000"))
cells <- tribble(
  ~model, ~n,
  "Ex ante, effect = 0.3, slope = 0", 7000,
  "Ex ante, effect = 0.2, slope = 0", 14000
)
diagnosands <-
  map2(cells$model, cells$n, \(m, size) {
    message(Sys.time(), " ", m, " n = ", size)
    as_tibble(diagnose_design(redesign(variation, model = m, n = size), sims = sims_new, bootstrap_sims = FALSE)$diagnosands_df) |>
      mutate(model = m, n = size)
  }) |>
  list_rbind() |>
  mutate(method = str_remove(estimator, ",.*")) |>
  filter(str_detect(inquiry, "_w3$")) |>
  select(model, n, inquiry, method, power_new = power)

old <-
  read_csv(file.path(output_dir, "variations.csv"), show_col_types = FALSE) |>
  filter(abs(share - 1 / 6) < 1e-8, str_detect(inquiry, "_w3$")) |>
  select(model, n, inquiry, method, power_old = power)
out <-
  diagnosands |>
  left_join(old, by = c("model", "n", "inquiry", "method")) |>
  mutate(share = 1 / 6, sims_old = 500, sims_new = sims_new, se_new = sqrt(power_new * (1 - power_new) / sims_new),
    z_vs_old = (power_new - power_old) / sqrt(se_new^2 + power_old * (1 - power_old) / sims_old)) |>
  relocate(share, .after = n)
avg <-
  out |>
  summarize(inquiry = "average over issues", power_old = mean(power_old), power_new = mean(power_new), sims_old = 500, sims_new = first(sims_new),
    se_new = sqrt(sum(se_new^2)) / dplyr::n(), .by = c(model, n, method)) |>
  mutate(share = 1 / 6, z_vs_old = NA_real_)
out <- bind_rows(out, avg)
print(out, n = Inf, width = Inf)
write_csv(out, Sys.getenv("CR_OUT", file.path(output_dir, "crossing_recheck.csv")))
