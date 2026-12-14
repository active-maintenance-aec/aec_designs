# Coppock, Green, and Porter (2026), Survey Study 5: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from the
# same seed.

set.seed(343)

# What the models condition on ----
# Every model conditions on the six pre-treatment covariates in data.R (the white indicator and its
# missingness flag among them). The outcome is a seven-point answer, so every model draws a category:
# the copula and forest draws from an ordered logit (or a probability forest) fitted arm by arm, the
# constant and ex ante shifts by rounding onto 1 to 7 at random with the rounding balanced so the
# average effect lands on the hypothesis. The 123 assigned respondents with no post-treatment answer
# are held fixed across arms (NA in every schedule column). The models therefore cannot represent an
# effect of the videos on who answers, which the paper's own Figure A.3 finds (see the page). The
# first placebo condition is the model's reference arm; the second placebo condition is a treated
# arm in the model set whose ex ante effect is zero (`arm_multiplier` 0). Effects are in scale points,
# negative toward the Democrats. The ex ante effect is the effect of six videos, and three videos get
# half of it (a dose-response that is linear in the number of videos). The observed effects of three and
# six videos against the pooled placebos are -0.11 and -0.16 points (SEs near 0.11), so a grid out to
# -0.75 brackets what a follow-up could hope to detect.
ex_ante_grid <- tibble(effect = c(0, -0.1, -0.25, -0.5, -0.75), slope = 0)

treated <- setdiff(levels(dat$Z), "placebo_3")
cell_sets <- model_set(dat,
  outcomes = "Y", assignment = "Z", control = "placebo_3", covariates = covariates,
  ex_ante_grid = ex_ante_grid, targets = map(set_names(treated), \(z) "Y"), scale = c(Y = 1),
  arm_multiplier = c(placebo_6 = 0, treat_3 = 1 / 2, treat_6 = 1),
  bounds = c(1, 7), type = "discrete", draw_within_bounds = TRUE)
support <- attr(cell_sets, "support")
schedules <- map(cell_sets, \(s) select(s, unit, all_of(covariates), matches("^Y_Z_")))
models <- model_table(ex_ante_grid)
stopifnot(identical(names(schedules), models$design))
