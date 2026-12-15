# Graham and Coppock (2021), Study 2b: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# What each format measures, and what the model has to complete ----
# A respondent is in one of four formats, and each format measures different things, so the
# schedule has three blocks, each built on the respondents who measured it:
#   level block   the level `Y` (0 or 1) and the counterfactual-format effect `tau` (-1, 0, 1), per
#                 topic, under information (treatment) and no information (control). Measured in the
#                 two counterfactual formats (530 respondents): cf_treatment reveals Y(treatment) and
#                 a guess at the no-information level, cf_control the reverse. `model_set()` fills
#                 the arm each respondent did not reveal, with the information indicator `info` as
#                 the assignment.
#   change block  the change answer `YC` (-1, 0, 1), per topic, under the change format, measured
#                 in 298 respondents, and the simultaneous format's effect estimate `tau_sim`
#                 (-1, 0, 1), measured in 282. Nobody reveals a second format's answer, so there is
#                 nothing to contrast and each is the observed answers.
#   derived       in the counterfactual and simultaneous formats the change answer is the sign of
#                 `tau` (or `tau_sim`), so it has no schedule of its own.
# A respondent outside a block never measured it, but a re-randomized respondent can land in any
# format, so the block's columns are defined for everyone: a respondent outside the block takes the
# whole row of a donor drawn at random from the block's respondents of the same party (hot deck;
# the donor is fixed once, so every model shares it). A donor's potential outcomes across the
# topics travel together. Item nonresponse (a topic left blank) is held fixed across arms. The
# change and simultaneous answers do not vary by model: no model here says how a respondent's
# answer under those formats relates to the effect on the level, so the comparison is the data's.
topic_keys <- topics$key
level_outcomes <- c(str_c("Y_", topic_keys), str_c("tau_", topic_keys))
change_outcomes <- str_c("YC_", topic_keys)
sim_outcomes <- str_c("tau_sim_", topic_keys)

# The ex ante grid ----
# An effect of the information on the share answering 1 on the level (a probability), applied to Y
# and to tau (the counterfactual-format estimate of the same effect). Every topic carries the same
# positive effect, because power depends on its size, not its sign.
ex_ante_grid <- bind_rows(
  tibble(effect = c(0, 0.025, 0.05, 0.1), slope = 0),
  tibble(effect = 0.05, slope = 0.05)
)

# Level block ----
level_data <-
  dat |>
  filter(arm %in% c("cf_treatment", "cf_control")) |>
  mutate(info = factor(as.character(cf_info), levels = c("control", "treatment")))
level_sets <-
  model_set(level_data,
    outcomes = level_outcomes, assignment = "info", control = "control", covariates = covariates,
    ex_ante_grid = ex_ante_grid, targets = list(treatment = level_outcomes),
    scale = set_names(rep(1, length(level_outcomes)), level_outcomes),
    bounds = c(set_names(rep(list(c(0, 1)), length(topic_keys)), str_c("Y_", topic_keys)),
      set_names(rep(list(c(-1, 1)), length(topic_keys)), str_c("tau_", topic_keys))),
    type = "discrete", draw_within_bounds = TRUE, cells = "pid_3")
support <- c(
  attr(level_sets, "support"),
  set_names(rep(list(list(values = c(-1, 0, 1))), length(change_outcomes)), str_c(change_outcomes, "_fmt_change")),
  set_names(rep(list(list(values = c(-1, 0, 1))), length(sim_outcomes)), str_c(sim_outcomes, "_fmt_simultaneous"))
)

# Change and simultaneous blocks: the observed answers ----
change_data <- filter(dat, arm == "change")
change_set <-
  change_data |>
  select(id, all_of(change_outcomes)) |>
  rename_with(\(x) str_c(x, "_fmt_change"), all_of(change_outcomes))
sim_data <- filter(dat, arm == "simultaneous")
sim_set <-
  sim_data |>
  select(id, all_of(sim_outcomes)) |>
  rename_with(\(x) str_c(x, "_fmt_simultaneous"), all_of(sim_outcomes))

# Donors ----
# One donor per respondent outside each block, drawn once from the block's respondents of the same party.
draw_donors <- function(block_ids) {
  outside <- dat |> filter(!id %in% block_ids)
  pool <- dat |> filter(id %in% block_ids)
  donor <- map_dbl(seq_len(nrow(outside)), \(i) sample(pool$id[pool$pid_3 == outside$pid_3[i]], 1))
  set_names(donor, outside$id)
}
level_donors <- draw_donors(level_data$id)
change_donors <- draw_donors(change_data$id)
sim_donors <- draw_donors(sim_data$id)
extend <- function(block_schedule, donors, pattern) {
  own <- select(block_schedule, id, matches(pattern))
  borrowed <- own[match(donors, own$id), ] |> mutate(id = as.numeric(names(donors)))
  bind_rows(own, borrowed)
}
change_all <- extend(change_set, change_donors, "^YC_")
sim_all <- extend(sim_set, sim_donors, "^tau_sim_")

model_names <- names(level_sets)
schedules <- map(set_names(model_names), \(m) {
  dat |>
    select(id, pid_3, all_of(covariates)) |>
    left_join(extend(level_sets[[m]], level_donors, "^(Y|tau)_[a-z_]+_info_"), by = "id") |>
    left_join(change_all, by = "id") |>
    left_join(sim_all, by = "id")
})
models <- model_table(ex_ante_grid)
stopifnot(identical(model_names, models$design))
