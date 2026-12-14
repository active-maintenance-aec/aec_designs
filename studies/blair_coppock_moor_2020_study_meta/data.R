# Blair, Coppock, and Moor (2020), the meta-analysis of 264 list experiments: the published estimates ----
# Reads the deposit's study-level estimates (original_extracted/data/estimates_df.RDS) and the maintained reproduction's
# fitted summaries (output/meta_analysis_summaries.rds), and keeps what the meta-analysis design needs: one row per list
# experiment in each of the paper's ten cells (a domain by predicted polarity, plus "all results" by polarity), with the
# sensitivity bias estimate (direct minus list, `overreporting`), its SE, and the paper it came from. The published
# posterior summaries of each cell (mu, its SD, its 95 percent credible interval, tau) are kept beside them.
# Run from the repository root.

library(tidyverse)

repro <- "~/git_projects/active_maintenance/blair_coppock_moor_2020"
output_dir <- "studies/blair_coppock_moor_2020_study_meta/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

wide_df <- read_rds(file.path(repro, "original_extracted/data/estimates_df.RDS"))

# The ten cells, in the maintained reproduction's own labels (g1 to g11; g3 is absent there too) ----
cell_table <-
  tribble(
    ~subset, ~cell, ~category, ~polarity,
    "g1", "Vote buying, underreporting", "vote_buying", "Prediction: Underreporting",
    "g2", "Turnout, overreporting", "turnout", "Prediction: Overreporting",
    "g4", "Racial prejudice, underreporting", "race", "Prediction: Underreporting",
    "g5", "Religious prejudice, underreporting", "religion", "Prediction: Underreporting",
    "g7", "Sexual orientation, underreporting", "sexual_orientation", "Prediction: Underreporting",
    "g6", "Sexual orientation, overreporting", "sexual_orientation", "Prediction: Overreporting",
    "g9", "Authoritarian regimes, underreporting", "authoritarian", "Prediction: Underreporting",
    "g8", "Authoritarian regimes, overreporting", "authoritarian", "Prediction: Overreporting",
    "g10", "All results, underreporting", NA, "Prediction: Underreporting",
    "g11", "All results, overreporting", NA, "Prediction: Overreporting")

estimates <-
  cell_table |>
  mutate(rows = pmap(list(category, polarity), \(cat, pol) {
    d <- wide_df |> filter(polarity == pol)
    if (!is.na(cat)) d <- d |> filter(final_category == cat)
    d |> transmute(
      paper = paper_id, study_id, final_category, estimate = overreporting, se = difference_se,
      direct_n, list_n, mode, direct_est = direct_question_estimate, list_est)
  })) |>
  select(-category) |>
  unnest(rows)
write_csv(estimates, file.path(output_dir, "estimates.csv"))

# The published posterior summaries: the "Random effects meta-analysis" row carries mu, its SD, and its credible interval; the predictive-interval row carries tau ----
meta_fits <- read_rds(file.path(repro, "maintained/output/meta_analysis_summaries.rds"))
published <-
  imap(meta_fits, \(fit, subset) {
    re <- fit |> filter(str_detect(sensitive_list_item_unique, "Random effects"))
    ppi <- fit |> filter(str_detect(sensitive_list_item_unique, "Predictive"))
    tibble(subset = subset, k_published = nrow(fit) - 2L, published_mu = re$overreporting, published_se = re$difference_se,
      published_low = re$difference_ci_lower, published_high = re$difference_ci_upper, published_tau = ppi$tau_mean)
  }) |>
  list_rbind() |>
  left_join(cell_table |> select(subset, cell), by = "subset")
write_csv(published, file.path(output_dir, "published_summaries.csv"))

# Corpus facts the page quotes: experiments, papers, estimates per paper, and the correlation of estimates with SEs ----
corpus <-
  estimates |>
  summarize(
    experiments = n(), papers = n_distinct(paper), max_per_paper = max(table(paper)), share_in_multi_paper = mean(paper %in% names(which(table(paper) > 1))),
    cor_estimate_se = cor(estimate, se), cor_abs_estimate_se = cor(abs(estimate), se), median_se = median(se), .by = cell)
write_csv(corpus, file.path(output_dir, "corpus_summary.csv"))
print(left_join(corpus, published |> select(cell, k_published), by = "cell"), width = Inf)
