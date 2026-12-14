# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment G-2: vaccine mandate vignettes ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. Each respondent's potential outcome is whether the
# respondent would get vaccinated (`Y`, 1 for "definitely" or "probably") in a vignette, under each
# of 16 cells: mandate or control, crossed with four activities (a concert, a restaurant, a
# sports team's game, a trip) and two versions of the vignette (a friend's, or "solo", the
# respondent's own). The survey weights (`weights`, raking weights averaging 0.99) say how many
# people in the target population each respondent stands for, so the paper's inquiry is the
# population average effect: the weighted mean of the effects in the realized sample. The
# inquiries are (1) `ate_<activity>_<version>`, the weighted effect of the mandate in one of the
# eight vignettes (Table S3 and Figure 4); (2) `ate_<activity>`, the same effect with the two
# versions weighted equally (Table S4 and Figure 4's pooled estimates); (3) `sate_*`, the
# unweighted effects in the 10,275 respondents; and (4) `sd_activity`, the standard deviation of
# the four activity effects (equal weights), which is zero where the mandate has the same effect
# in every activity and is what the paper's heterogeneity test is about. The published estimators
# fit each vignette (or each activity, both versions pooled) on its own with Lin's weighted
# adjustment and HC1 standard errors ("Lin"), and the paper's joint Wald test of whether the
# mandate's effect and its party ID slope differ across the four activities ("Wald test": the
# weighted regression of Y on mandate, activity, and party ID, with and without the mandate
# interacted with activity and with activity and party ID, compared by a Wald test on HC2
# covariances). Alternatives are the weighted difference in means for each activity ("DIM") and
# the unweighted Lin estimator, which targets the unweighted inquiries ("Lin unweighted"; the
# deposit's `unweighted/` scripts fit it). Each step's label has the method before the first
# comma; diagnose.R relabels the outputs "<inquiry> <method>". Mandate, activity, and version
# are assigned by independent draws (the realized sizes fit them; the procedure is not
# documented), and the indicator column is data preparation.

model <- "Sharp null"

# The paper's heterogeneity test ----
# One self-contained function, so it runs on `multisession` workers: every call is namespaced.
# `p.value` is the Wald test's chi-squared p-value for the six terms the mandate is interacted with
# (the activity dummies, and the activity dummies times party ID).
heterogeneity_test <- function(data) {
  restricted <- estimatr::lm_robust(Y ~ Z + activity + pid_7 + Z * pid_7 + activity * pid_7, data = data, weights = weights)
  unrestricted <- estimatr::lm_robust(Y ~ Z + activity + pid_7 + Z * activity + Z * pid_7 + activity * pid_7 + Z * activity * pid_7,
    data = data, weights = weights)
  wald <- lmtest::waldtest(restricted, unrestricted)
  data.frame(estimate = NA_real_, std.error = NA_real_, statistic = wald$Chisq[2], p.value = wald$`Pr(>Chisq)`[2], df = wald$Df[2])
}

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    ate_concert_friend = weighted.mean(Y_cell_mandate_concert_friend - Y_cell_control_concert_friend, weights),
    ate_concert_solo = weighted.mean(Y_cell_mandate_concert_solo - Y_cell_control_concert_solo, weights),
    ate_restaurant_friend = weighted.mean(Y_cell_mandate_restaurant_friend - Y_cell_control_restaurant_friend, weights),
    ate_restaurant_solo = weighted.mean(Y_cell_mandate_restaurant_solo - Y_cell_control_restaurant_solo, weights),
    ate_team_friend = weighted.mean(Y_cell_mandate_team_friend - Y_cell_control_team_friend, weights),
    ate_team_solo = weighted.mean(Y_cell_mandate_team_solo - Y_cell_control_team_solo, weights),
    ate_trip_friend = weighted.mean(Y_cell_mandate_trip_friend - Y_cell_control_trip_friend, weights),
    ate_trip_solo = weighted.mean(Y_cell_mandate_trip_solo - Y_cell_control_trip_solo, weights),
    ate_concert = weighted.mean((Y_cell_mandate_concert_friend + Y_cell_mandate_concert_solo) / 2 - (Y_cell_control_concert_friend + Y_cell_control_concert_solo) / 2, weights),
    ate_restaurant = weighted.mean((Y_cell_mandate_restaurant_friend + Y_cell_mandate_restaurant_solo) / 2 - (Y_cell_control_restaurant_friend + Y_cell_control_restaurant_solo) / 2, weights),
    ate_team = weighted.mean((Y_cell_mandate_team_friend + Y_cell_mandate_team_solo) / 2 - (Y_cell_control_team_friend + Y_cell_control_team_solo) / 2, weights),
    ate_trip = weighted.mean((Y_cell_mandate_trip_friend + Y_cell_mandate_trip_solo) / 2 - (Y_cell_control_trip_friend + Y_cell_control_trip_solo) / 2, weights),
    sate_concert_friend = mean(Y_cell_mandate_concert_friend - Y_cell_control_concert_friend),
    sate_concert_solo = mean(Y_cell_mandate_concert_solo - Y_cell_control_concert_solo),
    sate_restaurant_friend = mean(Y_cell_mandate_restaurant_friend - Y_cell_control_restaurant_friend),
    sate_restaurant_solo = mean(Y_cell_mandate_restaurant_solo - Y_cell_control_restaurant_solo),
    sate_team_friend = mean(Y_cell_mandate_team_friend - Y_cell_control_team_friend),
    sate_team_solo = mean(Y_cell_mandate_team_solo - Y_cell_control_team_solo),
    sate_trip_friend = mean(Y_cell_mandate_trip_friend - Y_cell_control_trip_friend),
    sate_trip_solo = mean(Y_cell_mandate_trip_solo - Y_cell_control_trip_solo),
    sate_concert = mean((Y_cell_mandate_concert_friend + Y_cell_mandate_concert_solo) / 2 - (Y_cell_control_concert_friend + Y_cell_control_concert_solo) / 2),
    sate_restaurant = mean((Y_cell_mandate_restaurant_friend + Y_cell_mandate_restaurant_solo) / 2 - (Y_cell_control_restaurant_friend + Y_cell_control_restaurant_solo) / 2),
    sate_team = mean((Y_cell_mandate_team_friend + Y_cell_mandate_team_solo) / 2 - (Y_cell_control_team_friend + Y_cell_control_team_solo) / 2),
    sate_trip = mean((Y_cell_mandate_trip_friend + Y_cell_mandate_trip_solo) / 2 - (Y_cell_control_trip_friend + Y_cell_control_trip_solo) / 2),
    sd_activity = {
      effects <- c(
        weighted.mean((Y_cell_mandate_concert_friend + Y_cell_mandate_concert_solo) / 2 - (Y_cell_control_concert_friend + Y_cell_control_concert_solo) / 2, weights),
        weighted.mean((Y_cell_mandate_restaurant_friend + Y_cell_mandate_restaurant_solo) / 2 - (Y_cell_control_restaurant_friend + Y_cell_control_restaurant_solo) / 2, weights),
        weighted.mean((Y_cell_mandate_team_friend + Y_cell_mandate_team_solo) / 2 - (Y_cell_control_team_friend + Y_cell_control_team_solo) / 2, weights),
        weighted.mean((Y_cell_mandate_trip_friend + Y_cell_mandate_trip_solo) / 2 - (Y_cell_control_trip_friend + Y_cell_control_trip_solo) / 2, weights)
      )
      sqrt(mean((effects - mean(effects))^2))
    }
  ) +
  declare_assignment(
    Z = simple_ra(N, conditions = c("control", "mandate")),
    activity = simple_ra(N, conditions = c("concert", "restaurant", "team", "trip")),
    version = simple_ra(N, conditions = c("friend", "solo"))
  ) +
  declare_measurement(
    cell = str_c(Z, "_", activity, "_", version),
    Y = reveal_outcomes(Y ~ cell),
    T_mandate = as.numeric(Z == "mandate")
  ) +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = activity == "concert" & version == "friend",
    term = "T_mandate", inquiry = "ate_concert_friend", label = "Lin, concert, friend") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = activity == "concert" & version == "solo",
    term = "T_mandate", inquiry = "ate_concert_solo", label = "Lin, concert, solo") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = activity == "restaurant" & version == "friend",
    term = "T_mandate", inquiry = "ate_restaurant_friend", label = "Lin, restaurant, friend") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = activity == "restaurant" & version == "solo",
    term = "T_mandate", inquiry = "ate_restaurant_solo", label = "Lin, restaurant, solo") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = activity == "team" & version == "friend",
    term = "T_mandate", inquiry = "ate_team_friend", label = "Lin, team, friend") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = activity == "team" & version == "solo",
    term = "T_mandate", inquiry = "ate_team_solo", label = "Lin, team, solo") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = activity == "trip" & version == "friend",
    term = "T_mandate", inquiry = "ate_trip_friend", label = "Lin, trip, friend") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = activity == "trip" & version == "solo",
    term = "T_mandate", inquiry = "ate_trip_solo", label = "Lin, trip, solo") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = activity == "concert",
    term = "T_mandate", inquiry = "ate_concert", label = "Lin, concert") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = activity == "restaurant",
    term = "T_mandate", inquiry = "ate_restaurant", label = "Lin, restaurant") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = activity == "team",
    term = "T_mandate", inquiry = "ate_team", label = "Lin, team") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = activity == "trip",
    term = "T_mandate", inquiry = "ate_trip", label = "Lin, trip") +
  declare_estimator(Y ~ T_mandate, .method = lm_robust, weights = weights, se_type = "HC1", subset = activity == "concert",
    term = "T_mandate", inquiry = "ate_concert", label = "DIM, concert") +
  declare_estimator(Y ~ T_mandate, .method = lm_robust, weights = weights, se_type = "HC1", subset = activity == "restaurant",
    term = "T_mandate", inquiry = "ate_restaurant", label = "DIM, restaurant") +
  declare_estimator(Y ~ T_mandate, .method = lm_robust, weights = weights, se_type = "HC1", subset = activity == "team",
    term = "T_mandate", inquiry = "ate_team", label = "DIM, team") +
  declare_estimator(Y ~ T_mandate, .method = lm_robust, weights = weights, se_type = "HC1", subset = activity == "trip",
    term = "T_mandate", inquiry = "ate_trip", label = "DIM, trip") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = activity == "concert" & version == "friend",
    term = "T_mandate", inquiry = "sate_concert_friend", label = "Lin unweighted, concert, friend") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = activity == "concert" & version == "solo",
    term = "T_mandate", inquiry = "sate_concert_solo", label = "Lin unweighted, concert, solo") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = activity == "restaurant" & version == "friend",
    term = "T_mandate", inquiry = "sate_restaurant_friend", label = "Lin unweighted, restaurant, friend") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = activity == "restaurant" & version == "solo",
    term = "T_mandate", inquiry = "sate_restaurant_solo", label = "Lin unweighted, restaurant, solo") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = activity == "team" & version == "friend",
    term = "T_mandate", inquiry = "sate_team_friend", label = "Lin unweighted, team, friend") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = activity == "team" & version == "solo",
    term = "T_mandate", inquiry = "sate_team_solo", label = "Lin unweighted, team, solo") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = activity == "trip" & version == "friend",
    term = "T_mandate", inquiry = "sate_trip_friend", label = "Lin unweighted, trip, friend") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = activity == "trip" & version == "solo",
    term = "T_mandate", inquiry = "sate_trip_solo", label = "Lin unweighted, trip, solo") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = activity == "concert",
    term = "T_mandate", inquiry = "sate_concert", label = "Lin unweighted, concert") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = activity == "restaurant",
    term = "T_mandate", inquiry = "sate_restaurant", label = "Lin unweighted, restaurant") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = activity == "team",
    term = "T_mandate", inquiry = "sate_team", label = "Lin unweighted, team") +
  declare_estimator(Y ~ T_mandate, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = activity == "trip",
    term = "T_mandate", inquiry = "sate_trip", label = "Lin unweighted, trip") +
  declare_estimator(handler = label_estimator(heterogeneity_test), inquiry = "sd_activity", label = "Wald test")
