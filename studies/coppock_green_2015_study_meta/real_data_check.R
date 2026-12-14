# Coppock and Green (2015): the real-data check ----
# Applies the paper's answer strategy to the 21 paired standardized effects (pairs.csv) and compares with the maintained
# reproduction's outputs: the Spearman rank correlation of lab and field estimates (abstract and Figure 2, 0.73), the
# Pearson correlation (Discussion, 0.65 after the reproduction's correction of the D2 standardization), and the
# disattenuated correlation (Discussion). The paper's reliability of each context's estimates is the mean correlation,
# over 10,000 simulations, between two draws of every effect from a normal centred on its estimate with its SE; the
# disattenuated correlation divides the Pearson correlation by the geometric mean of the two reliabilities. The
# reproduction corrects footnote 7's squared correlation to the correlation itself (0.73) and keeps the published
# squared version (0.81 with the indexing corrections) for tracing; both are checked. Then a failure test: one lab
# estimate moved by one SE must break the reproduction. Run from the repository root.

library(tidyverse)

repro <- "~/git_projects/active_maintenance/coppock_green_2015/maintained/output"
output_dir <- "studies/coppock_green_2015_study_meta/output"
pairs <- read_csv(file.path(output_dir, "pairs.csv"), show_col_types = FALSE)

# The paper's reliability: draws in the archive's order (lab, lab, field, field for each pair), seed 343, as the
# reproduction's text_disattenuation.R does, so the Monte Carlo draw is the same one
paper_reliability <- function(d, sims = 10000) {
  means <- as.vector(rbind(d$estimate_lab, d$estimate_lab, d$estimate_field, d$estimate_field))
  ses <- as.vector(rbind(d$se_lab, d$se_lab, d$se_field, d$se_field))
  set.seed(343)
  draws <- array(rnorm(sims * length(means), mean = rep(means, sims), sd = rep(ses, sims)), dim = c(4, nrow(d), sims))
  lab <- apply(draws, 3, \(x) cor(x[1, ], x[2, ]))
  field <- apply(draws, 3, \(x) cor(x[3, ], x[4, ]))
  c(lab = mean(lab), field = mean(field), lab_squared = mean(lab^2), field_squared = mean(field^2))
}

reproduce <- function(d) {
  r <- paper_reliability(d)
  pearson <- cor(d$estimate_lab, d$estimate_field)
  tibble(
    quantity = c("Spearman rank correlation", "Pearson correlation", "Lab reliability", "Field reliability", "Disattenuated correlation", "Disattenuated correlation, squared reliability"),
    value = c(cor(d$estimate_lab, d$estimate_field, method = "spearman"), pearson, r[["lab"]], r[["field"]], pearson / sqrt(r[["lab"]] * r[["field"]]), pearson / sqrt(r[["lab_squared"]] * r[["field_squared"]])))
}

# Published values: the maintained reproduction's ground truth (Figure 2's rank correlation) and the Discussion's
# disattenuation ----
ground_truth <- read_csv("~/git_projects/active_maintenance/coppock_green_2015/ground_truth/coppock_green_2015_ground_truth.csv", show_col_types = FALSE)
disattenuation <- read_csv(file.path(repro, "text_disattenuation.csv"), show_col_types = FALSE)
published <-
  tibble(
    quantity = c("Spearman rank correlation", "Pearson correlation", "Lab reliability", "Field reliability", "Disattenuated correlation", "Disattenuated correlation, squared reliability"),
    published = c(
      ground_truth$value_rewrite[ground_truth$claim_id %in% "fig2_rho"],
      disattenuation$value[disattenuation$quantity == "raw Pearson correlation, 21 pairs"],
      disattenuation$value[disattenuation$quantity == "lab reliability"],
      disattenuation$value[disattenuation$quantity == "field reliability"],
      disattenuation$value[disattenuation$quantity == "disattenuated correlation"],
      disattenuation$value[disattenuation$quantity == "disattenuated correlation, squared definition of footnote 7"]),
    printed = c(0.73, 0.65, 0.88, 0.90, 0.73, 0.81))
stopifnot(all(abs(round(published$published, 2) - published$printed) < 1e-9))

compare <- function(d) {
  published |>
    left_join(reproduce(d), by = "quantity") |>
    mutate(difference = value - published, reproduces = abs(difference) < 1e-9)
}

check <- compare(pairs)
write_csv(check, file.path(output_dir, "real_data_check.csv"))
print(check, width = 200)

# Seeded failure: the first pair's lab estimate moved by one SE ----
seeded <- pairs
seeded$estimate_lab[1] <- seeded$estimate_lab[1] + seeded$se_lab[1]
seeded_check <- compare(seeded)
write_csv(seeded_check, file.path(output_dir, "real_data_check_seeded_failure.csv"))
print(seeded_check |> select(quantity, published, value, reproduces), width = 200)
stopifnot(all(check$reproduces), !all(seeded_check$reproduces))
