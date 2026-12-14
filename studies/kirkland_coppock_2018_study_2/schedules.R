# Kirkland and Coppock (2018), Study 2: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed. model_set() does not fit a conjoint (see the Study 1 review): a model here is
# a response function, one row per respondent:
#
#   P(candidate A is chosen) = Phi((x_A' b - x_B' b + bias) / sd_e)
#
# where x is the candidate's dummy-coded attributes, b is the respondent's vector of utilities
# (one vector for nonpartisan elections, one for partisan elections, in which the party label
# adds two dummies), bias is a respondent's pull toward the candidate shown first, and sd_e is
# the standard deviation of the noise in a single election. Each election's noise is drawn fresh
# when the design is run. The schedule also holds each respondent's average marginal component
# effects (AMCEs), exactly: the change in the probability of choosing a candidate when one
# attribute moves from its reference level to another, averaged over the randomization
# distribution of every other attribute (both candidates, a 1,500-draw reference set shared by
# all respondents), with the election noise integrated out. The inquiries average these columns
# over respondents: weighted by `weight` (the paper's Figure 4), unweighted, and unweighted
# within respondent party (the paper's Figure 6). The schedule carries `weight` and `pid` as fixed
# unit attributes. Standard errors cluster on the respondent, so the models give respondents
# different response functions in the ways below.
#
#   Sharp null              b = 0 for every respondent: no attribute moves anyone's choice
#   Observed, pooled        b from a probit fit to the real elections, one vector per election type
#   Observed, by party      b fit separately within Democratic, Independent, and Republican respondents
#   Observed, random scale  the by-party b times a gamma scale (mean 1, variance 0.5) per respondent, with a
#                           position bias (SD 0.3) and noise SD sqrt(1 - 0.09), so the latent noise has unit variance
#   Observed, weight-related the by-party b times a scale that rises with the weight (0.5 plus the weight's rank
#                           percentile, mean 1): hypothesized, so that the weighted and unweighted AMCEs differ
#                           by more than the party mix moves them
#   Ex ante                 every attribute level has the same utility, calibrated so each nonpartisan AMCE
#                           is `effect`; the partisan utilities are `partisan_ratio` times the nonpartisan ones

set.seed(343)

# Attributes and levels, reference level first ----
attribute_levels <- list(
  Gender = c("Female", "Male"),
  Age = c("35", "45", "55", "65"),
  Race = c("White", "Asian", "Black", "Hispanic"),
  Job = c("Educator", "Attorney", "Business Executive", "Police Officer", "Small Business Owner", "Electrician", "Stay-at-Home Dad/Mom"),
  Political = c("None", "School Board President", "City Council Member", "State Legislator", "Mayor", "Representative in Congress"),
  Party = c("Independent", "Democrat", "Republican")
)
stopifnot(all(map_lgl(names(attribute_levels), \(a) identical(setdiff(levels(profiles[[a]]), "non-partisan"), attribute_levels[[a]]))))
level_names <- map(attribute_levels, \(l) str_replace_all(l[-1], " ", "_"))
terms <- unlist(level_names, use.names = FALSE)
attribute_of <- rep(names(level_names), lengths(level_names))
nonparty <- which(attribute_of != "Party")

# Dummy-code a set of candidates (the party dummies are zero for a candidate with no label) ----
dummy_matrix <- function(d) {
  columns <- imap(attribute_levels, \(l, a) map(l[-1], \(x) as.numeric(d[[a]] == x))) |> list_flatten()
  set_names(columns, terms) |> as_tibble() |> as.matrix()
}

# Probit fit of the first candidate's win on the difference in attributes, no intercept ----
elections_ab <- arrange(elections, resp, contest_no, slot)
first <- filter(elections_ab, slot == 1)
second <- filter(elections_ab, slot == 2)
stopifnot(all(first$resp == second$resp), all(first$contest_no == second$contest_no), all(first$win + second$win == 1))
x_diff <- dummy_matrix(first) - dummy_matrix(second)
partisan_election <- first$Party != "non-partisan"
fit_probit <- function(rows, columns) {
  fit <- glm(first$win[rows] ~ 0 + x_diff[rows, columns], family = binomial(link = "probit"))
  set_names(replace(numeric(length(terms)), columns, coef(fit)), terms)
}
all_columns <- seq_along(terms)
coefficients <- expand_grid(pid = c("pooled", levels(respondents$pid)), partisan = c(FALSE, TRUE)) |>
  mutate(b = pmap(list(pid, partisan), \(g, p) {
    rows <- partisan_election == p & (g == "pooled" | first$pid == g)
    fit_probit(rows, if (p) all_columns else nonparty)
  }))
b_for <- function(pid, partisan) {
  lookup <- function(g) coefficients$b[[which(coefficients$pid == g & coefficients$partisan == partisan)]]
  if (length(pid) == 1 && pid == "pooled") return(lookup("pooled"))
  matrix(unlist(map(as.character(pid), lookup)), nrow = length(pid), byrow = TRUE, dimnames = list(NULL, terms))
}

# Respondent-level draws, made once so every model shares them ----
n_respondents <- nrow(respondents)
respondent_scale <- rgamma(n_respondents, shape = 2, rate = 2)
respondent_bias <- rnorm(n_respondents, sd = 0.3)
weight_scale <- 0.5 + rank(respondents$weight, ties.method = "average") / (n_respondents + 1)

# Reference profiles for the exact AMCEs: 1,500 draws of two candidates per election type ----
reference_draws <- 1500
draw_candidates <- function(partisan, n) {
  tibble(
    Gender = sample(attribute_levels$Gender, n, TRUE), Age = sample(attribute_levels$Age, n, TRUE),
    Race = sample(attribute_levels$Race, n, TRUE), Job = sample(attribute_levels$Job, n, TRUE),
    Political = sample(attribute_levels$Political, n, TRUE),
    Party = if (partisan) sample(attribute_levels$Party, n, TRUE) else "non-partisan"
  )
}
reference <- map(set_names(c(FALSE, TRUE), c("np", "p")), \(p) list(a = dummy_matrix(draw_candidates(p, reference_draws)), b = dummy_matrix(draw_candidates(p, reference_draws))))

# Exact AMCEs of every level for every respondent, noise integrated out ----
# `b` is respondents x terms. Candidate A's attribute moves from its reference level to a level
# while everything else keeps its reference draw; the position bias enters with both signs
# (the second candidate's slot), and the two slots are averaged.
amce_columns <- function(b, ref, bias, sd_e, columns) {
  index_a <- b %*% t(ref$a)
  index_b <- b %*% t(ref$b)
  slots <- if (any(bias != 0)) list(bias, -bias) else list(bias)
  amces <- map(columns, \(j) {
    own <- b[, attribute_of == attribute_of[j], drop = FALSE] %*% t(ref$a[, attribute_of == attribute_of[j], drop = FALSE])
    rest <- index_a - own - index_b
    map(slots, \(s) rowMeans(pnorm((rest + (b[, j] + s)) / sd_e) - pnorm((rest + s) / sd_e))) |> reduce(`+`) / length(slots)
  })
  set_names(amces, terms[columns])
}

build_schedule <- function(b_np, b_p, bias, sd_e) {
  np <- amce_columns(b_np, reference$np, bias, sd_e, nonparty) |> set_names(\(x) str_c("amce_np_", x))
  p <- amce_columns(b_p, reference$p, bias, sd_e, all_columns) |> set_names(\(x) str_c("amce_p_", x))
  bind_cols(
    tibble(resp = respondents$resp, pid = respondents$pid, weight = respondents$weight, bias = bias, sd_e = sd_e),
    as_tibble(b_np) |> set_names(\(x) str_c("b_np_", x)),
    as_tibble(b_p) |> set_names(\(x) str_c("b_p_", x)),
    as_tibble(np), as_tibble(p)
  )
}
by_respondent <- function(partisan) b_for(respondents$pid, partisan)
repeat_respondents <- function(b) matrix(b, nrow = n_respondents, ncol = length(terms), byrow = TRUE, dimnames = list(NULL, terms))

# Ex ante grid, calibrated so the nonpartisan AMCE of a level (here, Male) equals `effect` ----
ex_ante_grid <- bind_rows(
  tibble(effect = c(0.01, 0.02, 0.03, 0.05, 0.10), partisan_ratio = 1),
  tibble(effect = c(0.05, 0.10, 0.20), partisan_ratio = 0.5)
)
calibrate <- function(effect) {
  amce_of <- function(theta) {
    b <- matrix(replace(rep(theta, length(terms)), attribute_of == "Party", 0), nrow = 1, dimnames = list(NULL, terms))
    amce_columns(b, reference$np, 0, 1, 1)[[1]]
  }
  uniroot(\(theta) amce_of(theta) - effect, c(0, 2), tol = 1e-8)$root
}
theta <- map_dbl(unique(ex_ante_grid$effect), calibrate) |> set_names(unique(ex_ante_grid$effect))

# The schedules, in the order of models ----
b_pooled_np <- repeat_respondents(b_for("pooled", FALSE))
b_pooled_p <- repeat_respondents(b_for("pooled", TRUE))
b_party_np <- by_respondent(FALSE)
b_party_p <- by_respondent(TRUE)
zero <- repeat_respondents(numeric(length(terms)))

schedules <- c(
  list(
    "Sharp null" = build_schedule(zero, zero, 0, 1),
    "Observed, pooled" = build_schedule(b_pooled_np, b_pooled_p, 0, 1),
    "Observed, by party" = build_schedule(b_party_np, b_party_p, 0, 1),
    "Observed, random scale" = build_schedule(b_party_np * respondent_scale, b_party_p * respondent_scale, respondent_bias, sqrt(1 - 0.3^2)),
    "Observed, weight-related" = build_schedule(b_party_np * weight_scale, b_party_p * weight_scale, 0, 1)
  ),
  pmap(ex_ante_grid, \(effect, partisan_ratio) {
    b_np <- repeat_respondents(replace(rep(theta[[as.character(effect)]], length(terms)), attribute_of == "Party", 0))
    b_p <- repeat_respondents(rep(theta[[as.character(effect)]] * partisan_ratio, length(terms)))
    build_schedule(b_np, b_p, 0, 1)
  }) |> set_names(str_glue("Ex ante, effect = {ex_ante_grid$effect}, partisan ratio = {ex_ante_grid$partisan_ratio}"))
)

models <- bind_rows(
  tibble(design = c("Sharp null", "Observed, pooled", "Observed, by party", "Observed, random scale", "Observed, weight-related"),
    family = c("Sharp null", rep("Observed", 4)), rho = NA_real_, effect = NA_real_, partisan_ratio = NA_real_),
  mutate(ex_ante_grid, design = str_glue("Ex ante, effect = {effect}, partisan ratio = {partisan_ratio}"), family = "Ex ante", rho = 0)
) |>
  mutate(design = as.character(design), slope = if_else(family == "Ex ante", 0, NA_real_))
stopifnot(identical(names(schedules), models$design))
