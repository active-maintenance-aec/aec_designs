# Graham and Coppock (2021), Study 1: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from
# the same seed.

set.seed(343)

# What each format measures, and what the model has to complete ----
# A respondent is in one of four formats, and each format measures different things, so the
# schedule has three blocks, each built on the respondents who measured it:
#   level block   the level `Y` (1 to 7) and the counterfactual-format effect `tau` (-6 to 6), per topic,
#                 under information (treatment) and no information (control). Measured in the two
#                 counterfactual formats (208 respondents): cf_treatment reveals Y(treatment) and a guess
#                 at the no-information level, cf_control the reverse. `model_set()` fills the arm each
#                 respondent did not reveal, with the information indicator `info` as the assignment.
#   format block  the change answer `YC` (-1, 0, 1), per topic, under the change format and the
#                 change-plus-level format. Measured in those two formats (209 respondents).
#   derived       in the counterfactual formats the change answer is the sign of `tau`, so it has no
#                 schedule of its own.
# A respondent outside a block never measured it, but a re-randomized respondent can land in any
# format, so the block's columns are defined for everyone: a respondent outside the block takes the
# whole row of a donor drawn at random from the block's respondents of the same party (hot deck;
# the donor is fixed once, so every model shares it). A donor's potential outcomes across the eight
# topics travel together. Independent topics within a respondent are not modeled beyond that.
# Item nonresponse (a topic left blank) is held fixed across arms.
topic_keys <- topics$key
level_outcomes <- c(str_c("Y_", topic_keys), str_c("tau_", topic_keys))
format_outcomes <- str_c("YC_", topic_keys)

# The ex ante grid ----
# One grid row sets both hypotheses at once: an effect of the information on the level (in points
# of the 1 to 7 scale, applied to Y and to tau, the counterfactual-format estimate of the same
# effect) and an effect of asking the level question first on the mean change answer (in [-1, 1]
# units). The change formats' effects have no bearing on the level, so the two columns are paired by
# row only to keep one model table: `effect` is the level effect, `yc_effect` the change effect.
# Every topic carries the same positive level effect, because power depends on its size, not its sign.
ex_ante_grid <- bind_rows(
  tibble(effect = c(0, 0.1, 0.25, 0.5), slope = 0, yc_effect = c(0, -0.025, -0.05, -0.1), yc_slope = 0),
  tibble(effect = 0.25, slope = 0.1, yc_effect = -0.05, yc_slope = 0.025)
)

# Level block ----
level_data <-
  dat |>
  filter(arm %in% c("cf_treatment", "cf_control")) |>
  mutate(info = factor(as.character(cf_info), levels = c("control", "treatment")))
level_sets <-
  model_set(level_data,
    outcomes = level_outcomes, assignment = "info", control = "control", covariates = covariates,
    ex_ante_grid = select(ex_ante_grid, effect, slope), targets = list(treatment = level_outcomes),
    scale = set_names(rep(1, length(level_outcomes)), level_outcomes),
    bounds = c(list(), set_names(rep(list(c(1, 7)), length(topic_keys)), str_c("Y_", topic_keys)),
      set_names(rep(list(c(-6, 6)), length(topic_keys)), str_c("tau_", topic_keys))),
    type = "discrete", draw_within_bounds = TRUE, cells = "pid_3")

# Format block ----
format_data <-
  dat |>
  filter(arm %in% c("change", "change_level")) |>
  mutate(fmt = factor(as.character(arm), levels = c("change", "change_level")))
format_sets <-
  model_set(format_data,
    outcomes = format_outcomes, assignment = "fmt", control = "change", covariates = covariates,
    ex_ante_grid = transmute(ex_ante_grid, effect = yc_effect, slope = yc_slope), targets = list(change_level = format_outcomes),
    scale = set_names(rep(1, length(format_outcomes)), format_outcomes), bounds = c(-1, 1),
    type = "discrete", draw_within_bounds = TRUE, cells = "pid_3")
support <- c(attr(level_sets, "support"), attr(format_sets, "support"))

# Donors ----
# One donor per respondent outside each block, drawn once from the block's respondents of the same party.
draw_donors <- function(block_ids) {
  outside <- dat |> filter(!id %in% block_ids)
  pool <- dat |> filter(id %in% block_ids)
  donor <- map_dbl(seq_len(nrow(outside)), \(i) sample(pool$id[pool$pid_3 == outside$pid_3[i]], 1))
  set_names(donor, outside$id)
}
level_donors <- draw_donors(level_data$id)
format_donors <- draw_donors(format_data$id)
extend <- function(block_schedule, donors, pattern) {
  own <- select(block_schedule, id, matches(pattern))
  borrowed <- own[match(donors, own$id), ] |> mutate(id = as.numeric(names(donors)))
  bind_rows(own, borrowed)
}

# Pair each level model with its format model: row k of the ex ante grid sets both ----
model_names <- names(level_sets)
format_names <- names(format_sets)
stopifnot(length(model_names) == length(format_names))
schedules <- map(set_names(seq_along(model_names), model_names), \(k) {
  dat |>
    select(id, pid_3, all_of(covariates)) |>
    left_join(extend(level_sets[[k]], level_donors, "^(Y|tau)_[a-z]+_info_"), by = "id") |>
    left_join(extend(format_sets[[k]], format_donors, "^YC_[a-z]+_fmt_"), by = "id")
})
models <-
  model_table(select(ex_ante_grid, effect, slope)) |>
  left_join(
    ex_ante_grid |> transmute(design = str_c("Ex ante, effect = ", effect, ", slope = ", slope), yc_effect, yc_slope),
    by = "design"
  )
stopifnot(identical(model_names, models$design))
