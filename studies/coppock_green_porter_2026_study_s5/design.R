# Coppock, Green, and Porter (2026), Survey Study 5: three or six videos against placebos, as run ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. 2,663 respondents were each assigned three placebo videos, six
# placebo videos, three treatment videos, or six (four conditions, with shares 1/6, 1/6, 1/3, and 1/3),
# and 2,540 answered the post-treatment party identification question (1 = strong Democrat, 7 = strong
# Republican). The paper pools the two placebo conditions as the zero-dose arm and analyses three and
# six videos against it. The inquiries are those two average effects, each the treated arm minus the
# equal-weighted mean of the two placebo arms (their assignment probabilities are equal), and the
# contrast of six against three videos, which the paper does not report (`ATE_dose_6_vs_3`). The
# published regression weights the two placebo conditions by their realized sizes. Which treatment
# videos a respondent saw (six were in the pool) was drawn at random within the dose; the declaration
# does not model it. The published estimators are the dose-by-dose difference in means as a regression of
# the answer on the dose indicators (`Dose OLS`, the form of the paper's Figure A.3 regressions) and as
# the stratified difference in means of Figure A.4 (`Stratified`: a difference within each level of
# pre-treatment party identification, averaged with weights equal to the number of treated respondents
# in the level; one fit per dose, with a Neyman standard error). The Lin estimator adds the
# pre-treatment covariates. Assignment is independent draws with the shares above (the realized arm
# sizes are consistent with independent draws; see the page).

# The stratified difference in means of Figure A.4, for one dose against the pooled placebos ----
# A difference in means among respondents who answered within each level of pre-treatment party
# identification, averaged with weights equal to the number of treated respondents in the level. The
# comparison arm is the zero-dose arm (`D` is "control" for both placebo conditions). Its standard error
# treats each level's difference as independent with variance s1^2 / n1 + s0^2 / n0 (a level with fewer
# than two respondents in an arm contributes no variance). Self-contained, so it runs on `multisession`
# workers.
stratified_dose <- function(data, treated) {
  d <- data[!is.na(data$Y) & data$D %in% c("control", treated), , drop = FALSE]
  in_dose <- d$D == treated
  by_level <- lapply(split(seq_len(nrow(d)), d$pid_7_pre), function(i) {
    y1 <- d$Y[i][in_dose[i]]
    y0 <- d$Y[i][!in_dose[i]]
    c(n1 = length(y1), n0 = length(y0), diff = mean(y1) - mean(y0),
      v = (if (length(y1) > 1) stats::var(y1) / length(y1) else 0) + (if (length(y0) > 1) stats::var(y0) / length(y0) else 0))
  })
  m <- do.call(rbind, by_level)
  m <- m[m[, "n1"] > 0 & m[, "n0"] > 0, , drop = FALSE]
  w <- m[, "n1"]
  estimate <- sum(w * m[, "diff"]) / sum(w)
  std_error <- sqrt(sum(w^2 * m[, "v"])) / sum(w)
  df <- sum(m[, "n1"] + m[, "n0"]) - 2 * nrow(m)
  data.frame(term = treated, estimate = estimate, std.error = std_error, statistic = estimate / std_error,
    p.value = 2 * stats::pt(-abs(estimate / std_error), df), conf.low = estimate - stats::qt(0.975, df) * std_error,
    conf.high = estimate + stats::qt(0.975, df) * std_error, df = df)
}

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    ATE_dose_3 = mean(Y_Z_treat_3 - (Y_Z_placebo_3 + Y_Z_placebo_6) / 2, na.rm = TRUE),
    ATE_dose_6 = mean(Y_Z_treat_6 - (Y_Z_placebo_3 + Y_Z_placebo_6) / 2, na.rm = TRUE),
    ATE_dose_6_vs_3 = mean(Y_Z_treat_6 - Y_Z_treat_3, na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, prob_each = c(1 / 6, 1 / 6, 1 / 3, 1 / 3), conditions = c("placebo_3", "placebo_6", "treat_3", "treat_6"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_measurement(
    D = factor(case_when(Z == "treat_3" ~ "dose_3", Z == "treat_6" ~ "dose_6", .default = "control"), levels = c("control", "dose_3", "dose_6")),
    d3 = as.numeric(Z == "treat_3"),
    d6 = as.numeric(Z == "treat_6")
  ) +
  declare_estimator(Y ~ d3 + d6, .method = lm_robust, se_type = "HC2",
    term = c("d3", "d6"), inquiry = c("ATE_dose_3", "ATE_dose_6"), label = "Dose OLS") +
  declare_estimator(Y ~ d6, .method = lm_robust, se_type = "HC2", subset = Z %in% c("treat_3", "treat_6"),
    term = "d6", inquiry = "ATE_dose_6_vs_3", label = "Dose OLS dose_6_vs_3") +
  declare_estimator(handler = label_estimator(stratified_dose), treated = "dose_3", inquiry = "ATE_dose_3", label = "Stratified dose_3") +
  declare_estimator(handler = label_estimator(stratified_dose), treated = "dose_6", inquiry = "ATE_dose_6", label = "Stratified dose_6") +
  declare_estimator(Y ~ D, .method = lm_lin,
    covariates = ~ pid_7_pre + age_pre + female_pre + educ_5_pre + white_pre + white_missing,
    se_type = "HC2", term = c("Ddose_3", "Ddose_6"), inquiry = c("ATE_dose_3", "ATE_dose_6"), label = "Lin") +
  declare_estimator(Y ~ D, .method = lm_lin, covariates = ~ pid_7_pre + age_pre + female_pre + educ_5_pre + white_pre + white_missing,
    se_type = "HC2", subset = D %in% c("dose_3", "dose_6"), term = "Ddose_6", inquiry = "ATE_dose_6_vs_3", label = "Lin dose_6_vs_3")
