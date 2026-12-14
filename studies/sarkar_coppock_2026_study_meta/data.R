# Sarkar and Coppock (2026), religious messages: the published study-level estimates, one row per estimate ----
# Reads the deposit's pooled estimate files (estimates/all_ate_*.rds, the study-level average effects of a religious
# message against pure control, rm, a secular message, rg, and the message without the endorsement, re; and
# estimates/dic_*.rds, the differences in conditional average effects, D-i-Cs, between higher and lower religiosity, rp,
# and between the religious in-group and the rest, ra). The unstandardized files are declared (outcomes are scaled 0 to 1);
# the files ending _s divide by the control SD and are not used. A cell is a message type by estimand, the unit the
# paper's Table 4 pools. The paper label is the study id without its study number: studies of one paper are the
# nesting the published estimator ignores. Run from the repository root.

library(tidyverse)

archive <- "~/git_projects/active_maintenance/sarkar_coppock_2026/original_extracted/sarkar_coppock_replication_archive"
output_dir <- "studies/sarkar_coppock_2026_study_meta/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

cells <-
  expand_grid(message = c("rm", "rg", "re"), estimand = c("all_ate", "dic_rp", "dic_ra")) |>
  mutate(
    file = str_c(estimand, "_", message),
    cell = str_c(
      c(rm = "Religious message", rg = "Religious gloss", re = "Religious endorsement")[message], " | ",
      c(all_ate = "Average effect", dic_rp = "Difference by religiosity", dic_ra = "Difference by affiliation")[estimand]))

corpus <-
  cells |>
  pmap(\(file, cell, message, estimand) {
    read_rds(file.path(archive, "estimates", str_c(file, ".rds"))) |>
      transmute(cell = cell, message = message, estimand = estimand, study_id, paper = str_remove(study_id, "_stud(y|ies)_.*$"), estimate, std.error, outcome, n = if ("n" %in% names(pick(everything()))) n else NA_integer_)
  }) |>
  list_rbind() |>
  mutate(cell = factor(cell, levels = cells$cell)) |>
  arrange(cell, study_id)
write_csv(corpus, file.path(output_dir, "corpus.csv"))

cell_summary <-
  corpus |>
  summarize(
    estimates = n(), papers = n_distinct(paper), max_per_paper = max(table(paper)), median_se = median(std.error), min_se = min(std.error), max_se = max(std.error),
    cor_estimate_se = cor(estimate, std.error), .by = cell)
write_csv(cell_summary, file.path(output_dir, "cell_summary.csv"))
print(cell_summary, width = Inf)
