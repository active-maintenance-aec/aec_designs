# Kirkland and Coppock (2018), Study 2: the YouGov candidate conjoint ----
# `schedules` holds one response function per model, one row per respondent (schedules.R);
# `model` picks one, and redesign() swaps it. 1,200 respondents each judge five elections between
# two candidates. Each election is partisan (the party label is shown, a coin flip) or
# nonpartisan. Every candidate attribute is drawn independently and uniformly for each
# candidate; in a nonpartisan election the candidates have no party. The unit of analysis is
# the candidate, and standard errors cluster on the respondent. The sample is weighted: `weight`
# is a fixed attribute of each respondent.
#
# The inquiries are the average marginal component effects (AMCEs) on the probability a
# candidate is chosen: each non-reference level of each attribute against its reference level
# (female, 35, white, educator, no political experience, independent), averaged over the
# randomization distribution of the other attributes, in nonpartisan elections and in partisan
# elections, and the difference between the two (nonpartisan minus partisan; party is shown only
# in partisan elections, so it has no difference): 56 per population. Four populations are
# declared. The weighted AMCE of all respondents (the paper's Figure 4, which the archive
# estimates with the YouGov weights); the unweighted AMCE of all respondents (the target of the
# unweighted regressions, which the paper does not report); and the unweighted AMCE among
# Democratic respondents and among Republican respondents (the paper's Figure 6, which the
# archive estimates without weights). 224 inquiries.
#
# The answer strategy is the paper's, run as stock estimatr regressions on regressors built in
# measurement. Weighted: three linear probability regressions of the choice on the attribute
# dummies with the YouGov weights (Equation 1 among nonpartisan elections, Equation 2 among
# partisan elections, and one interacted model on all elections whose ":nonpartisan"
# coefficients are the differences), and the same regressions with every attribute interacted
# with the respondent's party identification (Lin's adjustment, the indicators centered at their
# weighted means). Unweighted: the same three regressions without weights, for the unweighted
# inquiry. By respondent party: the same three regressions without weights among Democratic and
# among Republican respondents. Standard errors cluster on the respondent (Stata's CR1
# adjustment). Tests use the 0.05 level on the t distribution with the cluster-adjusted degrees
# of freedom.

model <- "Sharp null"
tasks <- 5

# The attributes, their levels (the first is the reference), and the coefficient each level gets ----
attribute_levels <- list(
  Gender = c("Female", "Male"), Age = c("35", "45", "55", "65"), Race = c("White", "Asian", "Black", "Hispanic"),
  Job = c("Educator", "Attorney", "Business Executive", "Police Officer", "Small Business Owner", "Electrician", "Stay-at-Home Dad/Mom"),
  Political = c("None", "School Board President", "City Council Member", "State Legislator", "Mayor", "Representative in Congress"),
  Party = c("Independent", "Democrat", "Republican")
)
# Each regression returns one coefficient per non-reference level; `coefficient` is its name in the
# regression (the attribute name pasted to the level) and `level` is the label the inquiry uses.
coefficients <- function(attributes) {
  tibble::tibble(attribute = attributes, level = lapply(attribute_levels[attributes], \(l) l[-1])) |>
    tidyr::unnest(level) |>
    dplyr::mutate(coefficient = paste0(attribute, level))
}
nonpartisan_terms <- coefficients(c("Gender", "Age", "Race", "Job", "Political"))
partisan_terms <- coefficients(c("Gender", "Age", "Race", "Job", "Political", "Party"))
# A method's three estimators share a label stem; the stem names the method in the outputs.
method_of <- function(estimator) sub(", (nonpartisan|partisan|difference)$", "", estimator)

# The regressors the estimators read. The respondent's party indicators are centered at their
# weighted means (Lin 2013): within election type for the by-type regressions, over all elections
# for the difference regression, so each coefficient is the weighted average over the estimation
# sample's respondents.
prepare <- declare_measurement(
  nonpartisan = as.integer(Party == "non-partisan"),
  label_dem = as.integer(Party == "Democrat"),
  label_rep = as.integer(Party == "Republican"),
  pid_dem = (pid == "Democrat") - stats::ave(weight * (pid == "Democrat"), nonpartisan, FUN = sum) / stats::ave(weight, nonpartisan, FUN = sum),
  pid_rep = (pid == "Republican") - stats::ave(weight * (pid == "Republican"), nonpartisan, FUN = sum) / stats::ave(weight, nonpartisan, FUN = sum),
  pid_dem_all = (pid == "Democrat") - stats::weighted.mean(pid == "Democrat", weight),
  pid_rep_all = (pid == "Republican") - stats::weighted.mean(pid == "Republican", weight)
)

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(handler = function(data) {
    amce_names <- names(data)[grepl("^amce_", names(data))]
    level <- function(x) gsub("_", " ", sub("^amce_(np|p)_", "", x))
    shared <- sub("^amce_np_", "amce_p_", amce_names[grepl("^amce_np_", amce_names)])
    # One population's 56 AMCEs: the respondents' exact AMCEs averaged with the given weights.
    # `kinds` are the three inquiry stems (the weighted population keeps the capitalized stems).
    population <- function(kinds, rows, w) {
      amce <- vapply(data[rows, amce_names], stats::weighted.mean, numeric(1), w = w)
      nonpartisan <- amce[grepl("^amce_np_", names(amce))]
      partisan <- amce[grepl("^amce_p_", names(amce))]
      data.frame(
        inquiry = c(paste0(kinds[1], ": ", level(names(nonpartisan))), paste0(kinds[2], ": ", level(names(partisan))), paste0(kinds[3], ": ", level(names(nonpartisan)))),
        estimand = c(unname(nonpartisan), unname(partisan), unname(nonpartisan) - unname(partisan[shared]))
      )
    }
    everyone <- rep(TRUE, nrow(data))
    rbind(
      population(c("Nonpartisan", "Partisan", "Difference"), everyone, data$weight),
      population(paste("Unweighted", c("nonpartisan", "partisan", "difference")), everyone, rep(1, nrow(data))),
      population(paste("Democrats,", c("nonpartisan", "partisan", "difference")), data$pid == "Democrat", rep(1, sum(data$pid == "Democrat"))),
      population(paste("Republicans,", c("nonpartisan", "partisan", "difference")), data$pid == "Republican", rep(1, sum(data$pid == "Republican")))
    )
  }) +
  declare_step(handler = function(data, tasks) data[rep(seq_len(nrow(data)), each = tasks), ], tasks = tasks) +
  declare_assignment(partisan = simple_ra(N, prob = 0.5)) +
  declare_step(handler = fabricate,
    Gender_A = sample(c("Female", "Male"), N, replace = TRUE), Gender_B = sample(c("Female", "Male"), N, replace = TRUE),
    Age_A = sample(c("35", "45", "55", "65"), N, replace = TRUE), Age_B = sample(c("35", "45", "55", "65"), N, replace = TRUE),
    Race_A = sample(c("White", "Asian", "Black", "Hispanic"), N, replace = TRUE), Race_B = sample(c("White", "Asian", "Black", "Hispanic"), N, replace = TRUE),
    Job_A = sample(c("Educator", "Attorney", "Business Executive", "Police Officer", "Small Business Owner", "Electrician", "Stay-at-Home Dad/Mom"), N, replace = TRUE),
    Job_B = sample(c("Educator", "Attorney", "Business Executive", "Police Officer", "Small Business Owner", "Electrician", "Stay-at-Home Dad/Mom"), N, replace = TRUE),
    Political_A = sample(c("None", "School Board President", "City Council Member", "State Legislator", "Mayor", "Representative in Congress"), N, replace = TRUE),
    Political_B = sample(c("None", "School Board President", "City Council Member", "State Legislator", "Mayor", "Representative in Congress"), N, replace = TRUE),
    Party_A = if_else(partisan == 1, sample(c("Independent", "Democrat", "Republican"), N, replace = TRUE), "non-partisan"),
    Party_B = if_else(partisan == 1, sample(c("Independent", "Democrat", "Republican"), N, replace = TRUE), "non-partisan")
  ) +
  declare_measurement(handler = function(data) {
    dummies <- function(slot) {
      do.call(cbind, lapply(names(attribute_levels), function(a) vapply(attribute_levels[[a]][-1], function(l) as.numeric(data[[paste0(a, "_", slot)]] == l), numeric(nrow(data)))))
    }
    b <- data$partisan * as.matrix(data[grepl("^b_p_", names(data))]) + (1 - data$partisan) * as.matrix(data[grepl("^b_np_", names(data))])
    latent <- rowSums((dummies("A") - dummies("B")) * b) + data$bias + data$sd_e * stats::rnorm(nrow(data))
    data$win_A <- as.numeric(latent > 0)
    data
  }) +
  # One row per candidate: candidate A with its win, then candidate B with the complement.
  declare_measurement(handler = function(data) {
    candidate <- function(slot, win) {
      out <- data.frame(resp = data$resp, pid = data$pid, weight = data$weight, win = win)
      for (a in names(attribute_levels)) {
        levels <- if (a == "Party") c("non-partisan", attribute_levels[[a]]) else attribute_levels[[a]]
        out[[a]] <- factor(data[[paste0(a, "_", slot)]], levels = levels)
      }
      out
    }
    rbind(candidate("A", data$win_A), candidate("B", 1 - data$win_A))
  }) +
  prepare +
  # The paper's weighted regressions (Figure 4): among nonpartisan elections, among partisan
  # elections, and on all elections with the election type interacted.
  declare_estimator(win ~ Gender + Age + Race + Job + Political, .method = lm_robust, subset = nonpartisan == 1, weights = weight, clusters = resp, se_type = "stata",
    term = nonpartisan_terms$coefficient, inquiry = paste0("Nonpartisan: ", nonpartisan_terms$level), label = "Published, nonpartisan") +
  declare_estimator(win ~ Gender + Age + Race + Job + Political + Party, .method = lm_robust, subset = nonpartisan == 0, weights = weight, clusters = resp, se_type = "stata",
    term = partisan_terms$coefficient, inquiry = paste0("Partisan: ", partisan_terms$level), label = "Published, partisan") +
  declare_estimator(win ~ (Gender + Age + Race + Job + Political) * nonpartisan + label_dem + label_rep, .method = lm_robust, weights = weight, clusters = resp, se_type = "stata",
    term = paste0(nonpartisan_terms$coefficient, ":nonpartisan"), inquiry = paste0("Difference: ", nonpartisan_terms$level), label = "Published, difference") +
  # Lin's adjustment: every attribute interacted with the respondent's party, weighted.
  declare_estimator(win ~ (Gender + Age + Race + Job + Political) * (pid_dem + pid_rep), .method = lm_robust, subset = nonpartisan == 1, weights = weight, clusters = resp, se_type = "stata",
    term = nonpartisan_terms$coefficient, inquiry = paste0("Nonpartisan: ", nonpartisan_terms$level), label = "Lin, nonpartisan") +
  declare_estimator(win ~ (Gender + Age + Race + Job + Political + Party) * (pid_dem + pid_rep), .method = lm_robust, subset = nonpartisan == 0, weights = weight, clusters = resp, se_type = "stata",
    term = partisan_terms$coefficient, inquiry = paste0("Partisan: ", partisan_terms$level), label = "Lin, partisan") +
  declare_estimator(win ~ ((Gender + Age + Race + Job + Political) * nonpartisan + label_dem + label_rep) * (pid_dem_all + pid_rep_all), .method = lm_robust, weights = weight, clusters = resp, se_type = "stata",
    term = paste0(nonpartisan_terms$coefficient, ":nonpartisan"), inquiry = paste0("Difference: ", nonpartisan_terms$level), label = "Lin, difference") +
  # The same regressions without weights: the target is the unweighted AMCE.
  declare_estimator(win ~ Gender + Age + Race + Job + Political, .method = lm_robust, subset = nonpartisan == 1, clusters = resp, se_type = "stata",
    term = nonpartisan_terms$coefficient, inquiry = paste0("Unweighted nonpartisan: ", nonpartisan_terms$level), label = "Unweighted, nonpartisan") +
  declare_estimator(win ~ Gender + Age + Race + Job + Political + Party, .method = lm_robust, subset = nonpartisan == 0, clusters = resp, se_type = "stata",
    term = partisan_terms$coefficient, inquiry = paste0("Unweighted partisan: ", partisan_terms$level), label = "Unweighted, partisan") +
  declare_estimator(win ~ (Gender + Age + Race + Job + Political) * nonpartisan + label_dem + label_rep, .method = lm_robust, clusters = resp, se_type = "stata",
    term = paste0(nonpartisan_terms$coefficient, ":nonpartisan"), inquiry = paste0("Unweighted difference: ", nonpartisan_terms$level), label = "Unweighted, difference") +
  # The paper's regressions by respondent party (Figure 6), unweighted as in the archive.
  declare_estimator(win ~ Gender + Age + Race + Job + Political, .method = lm_robust, subset = nonpartisan == 1 & pid == "Democrat", clusters = resp, se_type = "stata",
    term = nonpartisan_terms$coefficient, inquiry = paste0("Democrats, nonpartisan: ", nonpartisan_terms$level), label = "Democrats, nonpartisan") +
  declare_estimator(win ~ Gender + Age + Race + Job + Political + Party, .method = lm_robust, subset = nonpartisan == 0 & pid == "Democrat", clusters = resp, se_type = "stata",
    term = partisan_terms$coefficient, inquiry = paste0("Democrats, partisan: ", partisan_terms$level), label = "Democrats, partisan") +
  declare_estimator(win ~ (Gender + Age + Race + Job + Political) * nonpartisan + label_dem + label_rep, .method = lm_robust, subset = pid == "Democrat", clusters = resp, se_type = "stata",
    term = paste0(nonpartisan_terms$coefficient, ":nonpartisan"), inquiry = paste0("Democrats, difference: ", nonpartisan_terms$level), label = "Democrats, difference") +
  declare_estimator(win ~ Gender + Age + Race + Job + Political, .method = lm_robust, subset = nonpartisan == 1 & pid == "Republican", clusters = resp, se_type = "stata",
    term = nonpartisan_terms$coefficient, inquiry = paste0("Republicans, nonpartisan: ", nonpartisan_terms$level), label = "Republicans, nonpartisan") +
  declare_estimator(win ~ Gender + Age + Race + Job + Political + Party, .method = lm_robust, subset = nonpartisan == 0 & pid == "Republican", clusters = resp, se_type = "stata",
    term = partisan_terms$coefficient, inquiry = paste0("Republicans, partisan: ", partisan_terms$level), label = "Republicans, partisan") +
  declare_estimator(win ~ (Gender + Age + Race + Job + Political) * nonpartisan + label_dem + label_rep, .method = lm_robust, subset = pid == "Republican", clusters = resp, se_type = "stata",
    term = paste0(nonpartisan_terms$coefficient, ":nonpartisan"), inquiry = paste0("Republicans, difference: ", nonpartisan_terms$level), label = "Republicans, difference")
