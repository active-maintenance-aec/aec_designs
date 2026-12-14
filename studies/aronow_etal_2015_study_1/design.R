# Aronow et al. (2015), Study 1: five list experiments with direct questions ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R);
# `model` picks one, and redesign() swaps it. Each inquiry is an item's prevalence: the
# average effect of adding the item to its list.

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    nuclear_power = mean(list1N_Z1_treatment - list1N_Z1_control),
    public_transportation = mean(list2N_Z2_treatment - list2N_Z2_control),
    spanish_speaking = mean(list3N_Z3_treatment - list3N_Z3_control),
    muslim_teachers = mean(list4N_Z4_treatment - list4N_Z4_control),
    cnn = mean(list5N_Z5_treatment - list5N_Z5_control)
  ) +
  declare_assignment(
    Z1 = simple_ra(N, prob = 0.5, conditions = c("control", "treatment")),
    Z2 = simple_ra(N, prob = 0.5, conditions = c("control", "treatment")),
    Z3 = simple_ra(N, prob = 0.5, conditions = c("control", "treatment")),
    Z4 = simple_ra(N, prob = 0.5, conditions = c("control", "treatment")),
    Z5 = simple_ra(N, prob = 0.5, conditions = c("control", "treatment"))
  ) +
  declare_measurement(
    list1N = reveal_outcomes(list1N ~ Z1),
    list2N = reveal_outcomes(list2N ~ Z2),
    list3N = reveal_outcomes(list3N ~ Z3),
    list4N = reveal_outcomes(list4N ~ Z4),
    list5N = reveal_outcomes(list5N ~ Z5)
  ) +
  declare_estimator(list1N ~ Z1, inquiry = "nuclear_power", label = "nuclear_power DIM") +
  declare_estimator(list1N ~ Z1, .method = lm_lin, covariates = ~ direct1 + age_n + female + liberal + conservative + educ_n + white + listsfirst,
    inquiry = "nuclear_power", label = "nuclear_power Lin") +
  declare_estimator(handler = label_estimator(tidy_combined), formula = list1N ~ 1, treat = "Z1", direct = "direct1",
    inquiry = "nuclear_power", label = "nuclear_power Combined") +
  declare_estimator(list2N ~ Z2, inquiry = "public_transportation", label = "public_transportation DIM") +
  declare_estimator(list2N ~ Z2, .method = lm_lin, covariates = ~ direct2 + age_n + female + liberal + conservative + educ_n + white + listsfirst,
    inquiry = "public_transportation", label = "public_transportation Lin") +
  declare_estimator(handler = label_estimator(tidy_combined), formula = list2N ~ 1, treat = "Z2", direct = "direct2",
    inquiry = "public_transportation", label = "public_transportation Combined") +
  declare_estimator(list3N ~ Z3, inquiry = "spanish_speaking", label = "spanish_speaking DIM") +
  declare_estimator(list3N ~ Z3, .method = lm_lin, covariates = ~ direct3 + age_n + female + liberal + conservative + educ_n + white + listsfirst,
    inquiry = "spanish_speaking", label = "spanish_speaking Lin") +
  declare_estimator(handler = label_estimator(tidy_combined), formula = list3N ~ 1, treat = "Z3", direct = "direct3",
    inquiry = "spanish_speaking", label = "spanish_speaking Combined") +
  declare_estimator(list4N ~ Z4, inquiry = "muslim_teachers", label = "muslim_teachers DIM") +
  declare_estimator(list4N ~ Z4, .method = lm_lin, covariates = ~ direct4 + age_n + female + liberal + conservative + educ_n + white + listsfirst,
    inquiry = "muslim_teachers", label = "muslim_teachers Lin") +
  declare_estimator(handler = label_estimator(tidy_combined), formula = list4N ~ 1, treat = "Z4", direct = "direct4",
    inquiry = "muslim_teachers", label = "muslim_teachers Combined") +
  declare_estimator(list5N ~ Z5, inquiry = "cnn", label = "cnn DIM") +
  declare_estimator(list5N ~ Z5, .method = lm_lin, covariates = ~ direct5 + age_n + female + liberal + conservative + educ_n + white + listsfirst,
    inquiry = "cnn", label = "cnn Lin") +
  declare_estimator(handler = label_estimator(tidy_combined), formula = list5N ~ 1, treat = "Z5", direct = "direct5",
    inquiry = "cnn", label = "cnn Combined")
