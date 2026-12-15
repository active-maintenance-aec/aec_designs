# Coppock and Green (2022), Study 1, Lucid op-ed replication: the model set ----
# Sourced by diagnose.R and variations.R after data.R, so both build the same schedules from the
# same seed.

set.seed(343)

# What the models fill in ----
# Each respondent has six potential outcomes per outcome, one under each article (a control article
# and op-eds on Amtrak, climate, the flat tax, veterans, and Wall Street). The climate arm's
# potential outcomes on the 16 declared outcomes are filled in like any other arm's: the arm was
# assigned, so it is part of the design, although the paper drops it from its estimates. Ten outcomes
# are items with seven or eight scaled values and are drawn as discrete (ordered logit within arm);
# six (the Wall Street thermometer and bankers items, the Amtrak waste item, the two Veterans
# Affairs items on the thermometer and waste, and the flat-tax rate) are percentages with about 100
# values and are drawn as continuous within their observed range. An item a respondent did not
# answer is NA in every schedule column of that outcome, so each inquiry is the effect among the
# respondents who answered it, held fixed across arms.
#
# The ex ante effects move each op-ed's own four items, in control standard deviations of the item,
# and no other outcome (the paper's claim of dynamic constraint is that an op-ed moves the other
# issues; the family sets those effects to zero, so power on the 48 across-domain inquiries under it
# is their size).
control_sd <- map_dbl(set_names(outcomes), \(y) sd(dat[[y]][dat$Z == "control"], na.rm = TRUE))
n_values <- map_int(set_names(outcomes), \(y) n_distinct(na.omit(dat[[y]])))
item_type <- as.list(if_else(n_values <= 8, "discrete", "continuous") |> set_names(outcomes))
bounds <- map(set_names(outcomes), \(y) range(dat[[y]], na.rm = TRUE))
targets <- map(arm_of[issues] |> set_names(arm_of[issues]), \(arm) outcomes[str_starts(outcomes, names(arm_of)[arm_of == arm])])
ex_ante_grid <- tibble(effect = c(0, 0.1, 0.2, 0.3, 0.5), slope = 0)

sets <- model_set(dat, outcomes = outcomes, assignment = "Z", control = "control", covariates = covariates,
  ex_ante_grid = ex_ante_grid, targets = targets, scale = control_sd, bounds = bounds, type = item_type)
models <- model_table(ex_ante_grid)
model_names <- models$design
stopifnot(identical(names(sets), model_names))
support <- attr(sets, "support")

# One schedule per model: every respondent, the potential outcomes, and the covariates ----
schedules <- map(sets, \(s) select(s, unit, all_of(covariates), matches("_Z_")))
