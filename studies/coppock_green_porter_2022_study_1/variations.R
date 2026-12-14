# Coppock, Green, and Porter (2022), Study 1: variations for a future design ----
# Run from the repository root. Holds four ex ante models fixed (the ZIP copula's control
# outcomes plus a constant effect of 0, 1, 2, or 3 points of Democratic share for either ad)
# and the ZIP-effects copula, and varies the number of ZIP clusters, as a larger campaign
# would. The ex ante ZIP models carry the power claim; they keep the between-ZIP correlation
# of results that the standard ex ante models drop. Every compared estimator relies only on
# random assignment, so the ZIP-effects copula (heterogeneous effects, clustered residuals)
# checks the cluster-robust standard errors and coverage rather than an estimator's assumption.
# The realized ZIPs are a finite population, so every variation (154, the number of ZIPs
# with precincts in the study, included) resamples whole ZIPs, precincts and all, with
# replacement. The resampling unit is the cluster, never the precinct. The as-run assignment
# (random pairs of ZIPs from the authors' matching, defined only for the 210 realized ZIPs)
# cannot survive resampling, so the nearest assignment defined for any number of clusters
# stands in for it: ZIPs are sorted on their mean 2016 Democratic share, paired with their
# neighbor, and one ZIP of each pair is assigned to either ad. The as-run assignment is an
# untested variation. The pair fixed effects estimator clusters on the pair (two ZIPs), because
# with ZIP clusters nested two to a pair the default CR0 standard errors are far too small.
# Writes output/variations.csv.

source("studies/coppock_green_porter_2022_study_1/data.R")

library(future)
plan(multisession, workers = 3)

source("studies/coppock_green_porter_2022_study_1/schedules.R")
# Gate: the rebuilt schedules equal the saved ones before any variation is diagnosed.
print(check_schedules(schedules, output_dir, "^dem_share_treatment_(control|video_1|video_2)$"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante ZIP, effect = 0", "Ex ante ZIP, effect = 0.01", "Ex ante ZIP, effect = 0.02",
  "Ex ante ZIP, effect = 0.03", "Copula OLS, ZIP effects")
schedules <- map(schedules[variation_models], \(s) select(s, vb_tsmart_zip, all_of(covariates), matches("^dem_share_treatment_(control|video_1|video_2)$")))

# The design, with the number of ZIP clusters as a parameter ----
# resample_zips() draws whole ZIPs with replacement and numbers the draws as new clusters.
# assign_matched_zips() pairs ZIPs on their mean 2016 Democratic share, treats one ZIP per
# pair, and splits the treated ZIPs evenly between the two ads.
resample_zips <- function(data, k_zips) {
  drawn <- sample(unique(data$vb_tsmart_zip), k_zips, replace = TRUE)
  dplyr::tibble(cluster = seq_along(drawn), vb_tsmart_zip = drawn) |>
    dplyr::left_join(data, by = "vb_tsmart_zip", relationship = "many-to-many")
}

assign_matched_zips <- function(data) {
  zip_assignment <-
    data |>
    dplyr::summarize(zip_share_2016 = mean(share_2016), .by = cluster) |>
    dplyr::arrange(zip_share_2016) |>
    dplyr::mutate(
      pair = ceiling(dplyr::row_number() / 2),
      any_ad = randomizr::block_ra(blocks = pair),
      ad = as.character(randomizr::block_ra(blocks = any_ad, conditions = c("video_1", "video_2"))),
      arm = dplyr::if_else(any_ad == 1, ad, "control")
    )
  data |>
    dplyr::left_join(dplyr::select(zip_assignment, cluster, pair, treatment = arm), by = "cluster") |>
    dplyr::mutate(
      treatment = factor(treatment, levels = c("control", "video_1", "video_2")),
      Z = as.numeric(treatment != "control")
    )
}

model <- variation_models[1]
k_zips <- 154

variation <-
  declare_model(data = schedules[[model]], k_zips = k_zips, handler = resample_zips) +
  declare_inquiry(ATE_any = mean((dem_share_treatment_video_1 + dem_share_treatment_video_2) / 2 - dem_share_treatment_control)) +
  declare_assignment(handler = assign_matched_zips) +
  declare_measurement(dem_share = reveal_outcomes(dem_share ~ treatment)) +
  declare_estimator(dem_share ~ Z, .method = lm_robust, clusters = cluster, term = "Z", inquiry = "ATE_any", label = "DIM any") +
  declare_estimator(dem_share ~ Z + share_2016 + missing_2016 + share_2014 + missing_2014 + share_2012 + missing_2012,
    .method = lm_robust, clusters = cluster, term = "Z", inquiry = "ATE_any", label = "OLS any") +
  declare_estimator(dem_share ~ Z, .method = lm_lin, covariates = ~ share_2016 + missing_2016 + share_2014 + missing_2014 + share_2012 + missing_2012,
    clusters = cluster, term = "Z", inquiry = "ATE_any", label = "Lin any") +
  declare_estimator(dem_share ~ Z, .method = lm_robust, fixed_effects = ~pair, clusters = pair, term = "Z", inquiry = "ATE_any", label = "Pair FE any")

# Diagnosis ----
designs <- redesign(variation, model = variation_models, k_zips = c(154, 300, 600, 1000))
diagnosis <- diagnose_design(designs, sims = 500, bootstrap_sims = FALSE)

models_joined <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  as_tibble(diagnosis$diagnosands_df) |>
  mutate(method = str_remove(estimator, " \\w+$")) |>
  left_join(select(models_joined, design, family, effect, zip_effects), by = c("model" = "design")) |>
  select(model, family, effect, k_zips, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)
