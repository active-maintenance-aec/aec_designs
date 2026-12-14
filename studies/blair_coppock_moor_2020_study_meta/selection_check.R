# Blair, Coppock, and Moor (2020): check of the selection rule ----
# Selection acts on the paper. In a paper with one estimate the paper's acceptance probability is that estimate's entry
# probability, so the distribution of an accepted estimate cannot depend on how tau^2 is split between papers and
# experiments: the mean accepted estimate in single-estimate papers must be the same at icc 0 and at the cell's share.
# Run on "All results, underreporting" at the published mu and tau. Writes output/selection_check.csv. Run from the repository root.

suppressMessages(source("studies/blair_coppock_moor_2020_study_meta/meta_design.R"))
set.seed(343)
cell_name <- "All results, underreporting"
pars <- read_csv("studies/blair_coppock_moor_2020_study_meta/output/meta_cells.csv", show_col_types = FALSE) |> filter(cell == cell_name)
sims <- 3000
one_estimate <- function(icc_value) {
  map(seq_len(sims), \(i) {
    d <- draw_corpus(cell = cell_name, k = NA, se_scale = 1, mu = pars$published_mu, tau = pars$published_tau, icc = icc_value, error_cor = 0, selection = 0.5, se_slope = 0)
    single <- names(which(table(d$paper_key) == 1))
    (d$theta + d$error)[d$paper_key %in% single]
  }) |>
    unlist()
}
check <-
  tibble(icc = c(0, pars$icc_used)) |>
  mutate(accepted = map(icc, one_estimate), mean_accepted_single_estimate_papers = map_dbl(accepted, mean), draws = map_int(accepted, length), se_of_mean = map_dbl(accepted, \(x) sd(x) / sqrt(length(x)))) |>
  select(-accepted) |>
  mutate(sims = sims)
write_csv(check, "studies/blair_coppock_moor_2020_study_meta/output/selection_check.csv")
print(check)
