# Schwarz and Coppock (2022): horiuchi_1 re-estimated from its microdata ----
# The deposit records horiuchi_1 (Horiuchi, Smith, and Yamamoto; Japan; 2,200 respondents, 22,000 ratings) as an estimate
# of 0 with an SE of 0.0005 and the note "estimated bounds and se from picture": the authors had no data and read a 95
# percent interval of -0.001 to 0.001 off the source paper's figure. The locked meta_conjoint project holds the study's
# cleaned microdata. This script estimates the effect of a female candidate the way the deposit's other estimates are
# defined (choice regressed on the candidate's gender, SEs clustered on respondent), unweighted and with the survey
# weights, and writes both. Run from the repository root.

library(tidyverse)
library(estimatr)

output_dir <- "studies/schwarz_coppock_2022_study_meta/output"

candidates <- read_rds("~/Dropbox/meta_conjoint/clean_data/horiuchi_smith_yamamoto_2020_study_1_cand.rds")
stopifnot(n_distinct(candidates$resp_id) == 2200, n_distinct(candidates$task_id) == 22000)

# The female-candidate effect, unweighted and weighted ----
horiuchi_microdata <-
  bind_rows(
    tidy(lm_robust(cand_selected ~ cand_woman, data = candidates, clusters = resp_id, se_type = "stata")) |> mutate(weights = "Unweighted"),
    tidy(lm_robust(cand_selected ~ cand_woman, data = candidates, clusters = resp_id, se_type = "stata", weights = resp_weights)) |> mutate(weights = "Survey weights")) |>
  filter(term == "cand_woman") |>
  transmute(experiment = "horiuchi_1", weights, estimate, std.error, conf.low, conf.high, respondents = n_distinct(candidates$resp_id), ratings = n_distinct(candidates$task_id))
write_csv(horiuchi_microdata, file.path(output_dir, "horiuchi_microdata.csv"))
print(horiuchi_microdata, width = Inf)
