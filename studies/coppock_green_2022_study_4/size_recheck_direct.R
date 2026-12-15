# Coppock and Green (2022), Study 4: size of the large-government tests in 100,000 draws ----
# size_recheck.R (2,000 simulations of the declared design) put the three tests that use the original sample's
# 27 large-government respondents at 0.06 to 0.066 under the sharp null. Those three share draws, so they move
# together. This script draws simple assignment at one half 100,000 times on the sharp-null schedule and refits
# the three tests directly. Writes output/size_recheck_direct.csv. Run from the repository root.

library(tidyverse)
library(estimatr)

source("studies/coppock_green_2022_study_4/data.R")
source("studies/coppock_green_2022_study_4/schedules.R")

# Draws ----
large <-
  schedules[["Sharp null"]] |>
  filter(screened == 1, gov == "large") |>
  mutate(y = spend_Z_control)

set.seed(343)
p_values <- map(1:100000, function(i) {
  large$z <- rbinom(nrow(large), 1, 0.5)
  original <- filter(large, sample == "original")
  tibble(
    draw = i,
    `DIM, original large` = lm_robust(y ~ z, data = original)$p.value["z"],
    `Lin, original large` = lm_lin(y ~ z, covariates = ~ pid_7 + educ_5, data = original)$p.value["z"],
    `DIM, difference large` = lm_robust(y ~ z * sample, data = large)$p.value["z:samplereplication"]
  )
}) |>
  list_rbind()

# Rejection rates ----
size_recheck_direct <-
  p_values |>
  pivot_longer(-draw, names_to = "estimator", values_to = "p_value") |>
  summarise(
    sims = sum(!is.na(p_value)),
    power = mean(p_value < 0.05, na.rm = TRUE),
    se = sqrt(power * (1 - power) / sims),
    .by = estimator
  ) |>
  mutate(n_original_large = sum(large$sample == "original"))
write_csv(size_recheck_direct, file.path(output_dir, "size_recheck_direct.csv"))
print(size_recheck_direct)
