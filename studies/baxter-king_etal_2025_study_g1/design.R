# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment G-1: CDC mask guidance, June 2021 ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. Each respondent's potential outcome is the answer to "what
# should vaccinated people do about masks inside public places" (`Y`, 1 for the less restrictive
# policy, that vaccinated people need not wear masks, and 0 otherwise) under two conditions: the
# question alone (control) or the question after the CDC's recommendation of that policy
# (treatment). The survey weights (`weights`, raking weights averaging 1) say how many people in
# the target population each respondent stands for, so the paper's inquiry is the population
# average effect: the weighted mean of the effects in the realized sample. The inquiries are
# `ate`, that effect; `cate_dem` and `cate_rep`, the same effect among Democrats and among
# Republicans (the paper's collapse of the seven-point scale, Independents set aside); `dic`,
# the Republican minus the Democratic effect (the paper's difference in conditional effects,
# which its equivalence tests judge against bands of 5 and 10 points); and `sate`, the
# unweighted effect in the 30,751 respondents. The published estimators are the weighted Lin
# estimator with HC1 standard errors for `ate` (Table 2), and, within each party, the same
# estimator without party ID (constant inside the party) for the conditional effects, whose
# difference has the root of the summed squared standard errors and two one-sided tests against
# plus and minus 5 and 10 points (the equivalence tables). `dic_estimator()` returns the five
# quantities in one fit pair. The weighted and unweighted difference in means (the paper's
# Figure 3) and the unweighted Lin estimator are alternatives. Assignment is simple at one half
# (the procedure is not documented; diagnose.R tests the arm sizes).

model <- "Sharp null"

# The conditional effects within party, their difference, and its equivalence tests ----
# One self-contained function, so it runs on `multisession` workers: every call is namespaced and
# the covariate set is written inside it (the deposit's `ols_formula_within_party`).
dic_estimator <- function(data) {
  covariates <- stats::as.formula("~ race + age + gender + income + education + worried + risk_month + risk_comparative + risk_lifetime + flu_shot")
  fit_party <- function(party) {
    fit <- estimatr::lm_lin(Y ~ T, covariates = covariates, data = data[data$party == party, ], weights = weights, se_type = "HC1")
    c(estimate = unname(stats::coef(fit)["T"]), std.error = unname(fit$std.error["T"]))
  }
  dem <- fit_party("Democrat")
  rep <- fit_party("Republican")
  dic <- rep[["estimate"]] - dem[["estimate"]]
  se <- sqrt(dem[["std.error"]]^2 + rep[["std.error"]]^2)
  tost <- function(bound) max(stats::pnorm((dic + bound) / se, lower.tail = FALSE), stats::pnorm((dic - bound) / se))
  estimate <- c(dem[["estimate"]], rep[["estimate"]], dic, dic, dic)
  std.error <- c(dem[["std.error"]], rep[["std.error"]], se, se, se)
  data.frame(
    term = c("cate_dem", "cate_rep", "dic", "dic_eq5", "dic_eq10"),
    estimate = estimate,
    std.error = std.error,
    statistic = estimate / std.error,
    p.value = c(2 * stats::pnorm(-abs(estimate[1:3] / std.error[1:3])), tost(0.05), tost(0.10)),
    conf.low = estimate - 1.96 * std.error,
    conf.high = estimate + 1.96 * std.error,
    df = NA_real_
  )
}

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    ate = weighted.mean(Y_Z_treatment - Y_Z_control, weights),
    cate_dem = weighted.mean(Y_Z_treatment - Y_Z_control, weights * (party == "Democrat")),
    cate_rep = weighted.mean(Y_Z_treatment - Y_Z_control, weights * (party == "Republican")),
    dic = weighted.mean(Y_Z_treatment - Y_Z_control, weights * (party == "Republican")) - weighted.mean(Y_Z_treatment - Y_Z_control, weights * (party == "Democrat")),
    sate = mean(Y_Z_treatment - Y_Z_control)
  ) +
  declare_assignment(Z = simple_ra(N, conditions = c("control", "treatment"))) +
  declare_measurement(
    Y = reveal_outcomes(Y ~ Z),
    T = as.numeric(Z == "treatment")
  ) +
  declare_estimator(Y ~ T, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1",
    term = "T", inquiry = "ate", label = "Lin") +
  declare_estimator(Y ~ T, .method = lm_robust, weights = weights, se_type = "HC1",
    term = "T", inquiry = "ate", label = "DIM") +
  declare_estimator(handler = label_estimator(dic_estimator),
    inquiry = c("cate_dem", "cate_rep", "dic", "dic", "dic"), label = "Lin, conditional effects") +
  declare_estimator(Y ~ T, .method = lm_lin, covariates = lin_covariates, se_type = "HC1",
    term = "T", inquiry = "sate", label = "Lin unweighted") +
  declare_estimator(Y ~ T, .method = lm_robust, se_type = "HC1",
    term = "T", inquiry = "sate", label = "DIM unweighted")
