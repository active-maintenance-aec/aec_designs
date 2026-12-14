# Coppock, Green, and Porter (2022), Study 1: Facebook and Instagram pre-roll ads, Florida 2018 ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R);
# `model` picks one, and redesign() swaps it. The unit of assignment is the ZIP code and the
# unit of measurement is the precinct. The inquiry is the precinct-level average effect on the
# Democratic two-party share, for either ad (a half-and-half mix of the two) and for each ad.
# Assignment follows the authors' randomization inference script: ZIPs are paired within
# `block_id` and one ZIP of each pair is treated, then the treated ZIPs are split evenly
# between the two ads. It runs over all 210 randomized ZIPs (`zips`), and the 853 precincts
# inherit their ZIP's arm. Every estimator clusters on ZIP with CR2 standard errors, as the
# published ones do.

model <- "Sharp null"

lin_covariates <- ~ share_2016 + missing_2016 + share_2014 + missing_2014 + share_2012 + missing_2012

assign_zips <- function(data) {
  zip_assignment <-
    zips |>
    dplyr::mutate(
      any_ad = randomizr::block_ra(blocks = block_id),
      ad = as.character(randomizr::block_ra(blocks = any_ad, conditions = c("video_1", "video_2"))),
      arm = dplyr::if_else(any_ad == 1, ad, "control")
    )
  data |>
    dplyr::select(-dplyr::any_of(c("treatment", "Z"))) |>
    dplyr::left_join(dplyr::select(zip_assignment, vb_tsmart_zip, treatment = arm), by = "vb_tsmart_zip") |>
    dplyr::mutate(
      treatment = factor(treatment, levels = c("control", "video_1", "video_2")),
      Z = as.numeric(treatment != "control")
    )
}

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    ATE_any = mean((dem_share_treatment_video_1 + dem_share_treatment_video_2) / 2 - dem_share_treatment_control),
    ATE_video_1 = mean(dem_share_treatment_video_1 - dem_share_treatment_control),
    ATE_video_2 = mean(dem_share_treatment_video_2 - dem_share_treatment_control)
  ) +
  declare_assignment(handler = assign_zips) +
  declare_measurement(dem_share = reveal_outcomes(dem_share ~ treatment)) +
  declare_estimator(dem_share ~ Z, .method = lm_robust, clusters = vb_tsmart_zip, term = "Z",
    inquiry = "ATE_any", label = "DIM any") +
  declare_estimator(dem_share ~ Z + share_2016 + missing_2016 + share_2014 + missing_2014 + share_2012 + missing_2012,
    .method = lm_robust, clusters = vb_tsmart_zip, term = "Z", inquiry = "ATE_any", label = "OLS any") +
  declare_estimator(dem_share ~ Z, .method = lm_lin, covariates = lin_covariates, clusters = vb_tsmart_zip, term = "Z",
    inquiry = "ATE_any", label = "Lin any") +
  declare_estimator(dem_share ~ treatment, .method = lm_robust, clusters = vb_tsmart_zip, term = "treatmentvideo_1",
    inquiry = "ATE_video_1", label = "DIM video_1") +
  declare_estimator(dem_share ~ treatment + share_2016 + missing_2016 + share_2014 + missing_2014 + share_2012 + missing_2012,
    .method = lm_robust, clusters = vb_tsmart_zip, term = "treatmentvideo_1", inquiry = "ATE_video_1", label = "OLS video_1") +
  declare_estimator(dem_share ~ treatment, .method = lm_robust, clusters = vb_tsmart_zip, term = "treatmentvideo_2",
    inquiry = "ATE_video_2", label = "DIM video_2") +
  declare_estimator(dem_share ~ treatment + share_2016 + missing_2016 + share_2014 + missing_2014 + share_2012 + missing_2012,
    .method = lm_robust, clusters = vb_tsmart_zip, term = "treatmentvideo_2", inquiry = "ATE_video_2", label = "OLS video_2")
