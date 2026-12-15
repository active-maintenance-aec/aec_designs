# Baxter-King et al. (2025), G-3: recheck of the near-0.8 crossing cells at more simulations ----
# Run from the repository root. Sources the study's own declaration (variations.R up to its
# diagnosis section, so nothing in variations.R or output/variations.csv is touched) and
# rediagnoses only the cells that decide a page claim: DIM under the 0.03 ex ante model at 20,000
# (power 0.818 at 500), DIM under the 0.015 ex ante model at 70,000 (0.812), and Lin under Forest at
# 70,000 (0.800). CR_SIMS sets the simulations (default 4000), CR_N_ONLY a comma list of cells to run
# (default all). Writes output/crossing_recheck.csv; CR_OUT overrides the file for a timing run.

src <- readLines("studies/baxter-king_etal_2025_study_g3/variations.R")
eval(parse(text = src[seq_len(grep("^# Diagnosis ----", src) - 1)]))

sims_new <- as.integer(Sys.getenv("CR_SIMS", "4000"))
cells <- tribble(
  ~model, ~n, ~inquiry, ~method,
  "Ex ante, effect = 0.03, slope = 0", 20000, "ate", "DIM",
  "Ex ante, effect = 0.015, slope = 0", 70000, "ate", "DIM",
  "Forest, rho = 0", 70000, "ate", "Lin"
)
designs <- unique(cells[c("model", "n")])
# One diagnose_design() call per design, as variations.R does (a c() of separate redesign() lists fails).
diagnosands <-
  map2(designs$model, designs$n, \(m, size) {
    message(Sys.time(), " ", m, " n = ", size)
    as_tibble(diagnose_design(redesign(variation, model = m, n = size), sims = sims_new, bootstrap_sims = FALSE)$diagnosands_df)
  }) |>
  list_rbind()

old <- read_csv(file.path(output_dir, "variations.csv"), show_col_types = FALSE) |> filter(share == 0.5, inquiry == "ate")
new <-
  diagnosands |>
  filter(inquiry == "ate") |>
  mutate(method = str_remove(estimator, "^ate ")) |>
  select(model, n, inquiry, method, power_new = power)
out <-
  cells |>
  left_join(new, by = c("model", "n", "inquiry", "method")) |>
  left_join(select(old, model, n, inquiry, method, power_old = power, sims_old = sims), by = c("model", "n", "inquiry", "method")) |>
  mutate(sims_new = sims_new, se_new = sqrt(power_new * (1 - power_new) / sims_new), z_vs_old = (power_new - power_old) / sqrt(se_new^2 + power_old * (1 - power_old) / sims_old))
print(out, width = Inf)
write_csv(out, Sys.getenv("CR_OUT", file.path(output_dir, "crossing_recheck.csv")))
