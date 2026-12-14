# Coppock, Green, and Porter (2026), Survey Study 3: zero to three videos, as run ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. 3,426 respondents were each assigned zero, one, two, or three
# treatment videos (four arms, a quarter each), padded to three videos in all with placebo videos, and
# 3,424 answered the post-treatment party identification question (1 = strong Democrat, 7 = strong
# Republican). Which treatment videos a respondent saw (six were in the pool) was drawn at random within
# the dose; the declaration does not model it, and the arms are the doses. The paper's dose-response is
# one effect per dose against the zero-video arm: the inquiries are those three average effects. The
# published estimators are the dose-by-dose difference in means, as a regression of the answer on the
# dose indicators (`Dose OLS`, the form of the paper's Figure A.3 regressions) and as the stratified
# difference in means of Figure A.4 (`Stratified`: a difference within each level of pre-treatment party
# identification, averaged with weights equal to the number of treated respondents in the level; one
# fit per dose, with a Neyman standard error).
# The Lin estimator adds the pre-treatment covariates. Assignment is independent draws with equal
# probabilities (the realized arm sizes are consistent with independent draws; see the page).

# The stratified difference in means of Figure A.4, for one dose against the control ----
# A difference in means among respondents who answered within each level of pre-treatment party
# identification, averaged with weights equal to the number of treated respondents in the level. Its
# standard error treats each level's difference as independent with variance s1^2 / n1 + s0^2 / n0
# (a level with fewer than two respondents in an arm contributes no variance). Self-contained, so it runs
# on `multisession` workers.
stratified_dose <- function(data, treated) {
  d <- data[!is.na(data$Y) & data$Z %in% c("control", treated), , drop = FALSE]
  in_dose <- d$Z == treated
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
    ATE_dose_1 = mean(Y_Z_dose_1 - Y_Z_control, na.rm = TRUE),
    ATE_dose_2 = mean(Y_Z_dose_2 - Y_Z_control, na.rm = TRUE),
    ATE_dose_3 = mean(Y_Z_dose_3 - Y_Z_control, na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, conditions = c("control", "dose_1", "dose_2", "dose_3"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_measurement(
    d1 = as.numeric(Z == "dose_1"),
    d2 = as.numeric(Z == "dose_2"),
    d3 = as.numeric(Z == "dose_3")
  ) +
  declare_estimator(Y ~ d1 + d2 + d3, .method = lm_robust, se_type = "HC2",
    term = c("d1", "d2", "d3"), inquiry = c("ATE_dose_1", "ATE_dose_2", "ATE_dose_3"), label = "Dose OLS") +
  declare_estimator(handler = label_estimator(stratified_dose), treated = "dose_1", inquiry = "ATE_dose_1", label = "Stratified dose_1") +
  declare_estimator(handler = label_estimator(stratified_dose), treated = "dose_2", inquiry = "ATE_dose_2", label = "Stratified dose_2") +
  declare_estimator(handler = label_estimator(stratified_dose), treated = "dose_3", inquiry = "ATE_dose_3", label = "Stratified dose_3") +
  declare_estimator(Y ~ Z, .method = lm_lin,
    covariates = ~ pid_7_pre + follow_pol_pre + age_pre + female_pre + educ_5_pre + white_pre + PK_score_pre,
    se_type = "HC2", term = c("Zdose_1", "Zdose_2", "Zdose_3"), inquiry = c("ATE_dose_1", "ATE_dose_2", "ATE_dose_3"), label = "Lin")
