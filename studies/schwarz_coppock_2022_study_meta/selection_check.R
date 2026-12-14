# Schwarz and Coppock (2022): check of the selection rule ----
# Selection acts on the paper. In a paper with one estimate the paper's acceptance probability is that estimate's entry
# probability, so the distribution of an accepted estimate cannot depend on how tau^2 is split between papers and
# experiments: the mean accepted estimate in single-estimate papers must be the same at icc 0 and at the corpus's share.
# Writes output/selection_check.csv. Run from the repository root.

suppressMessages(source("studies/schwarz_coppock_2022_study_meta/meta_design.R"))
set.seed(343)
single <- estimates |> filter(cell == "all") |> count(paper) |> filter(n == 1) |> pull(paper)
one_estimate <- function(icc_value, sims = 3000) {
  map(seq_len(sims), \(i) {
    d <- draw_cell(cell = "all", k = NA, se_scale = 1, mu = mu, effect_mult = 1, tau_mult = 1, icc = icc_value, rho = 0, error_cor = 0, selection = 0.5, se_slope = 0)
    d <- d[d$paper %in% names(which(table(d$paper) == 1)), ]
    mean(d$theta + d$error)
  }) |>
    unlist() |>
    mean()
}
check <- tibble(icc = c(0, paper_share_published)) |>
  mutate(mean_accepted_single_estimate_papers = map_dbl(icc, one_estimate), single_estimate_papers = length(single), sims = 3000)
write_csv(check, "studies/schwarz_coppock_2022_study_meta/output/selection_check.csv")
print(check)
