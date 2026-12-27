# Offer-Westort, Coppock, and Green (2021), Study 1: the adaptive variations at 3,000 simulations ----
# Run from the repository root after variations.R. Under Thompson sampling the SD of an estimate is
# set by a tail of runs in which a few early draws starve a wording, so 500 simulations move it by
# a factor of three (the best minimum wage wording at a 0.1 advantage, N = 1,000, 10 batches).
# Reruns every adaptive cell of variations.R and writes output/variations_recheck.csv, whose rows
# replace the 500-simulation rows on the page. The static cells keep their 500-simulation values.
Sys.setenv(OWG1_RECHECK = "true", OWG1_SIMS = Sys.getenv("OWG1_SIMS", "3000"))
source("studies/offer-westort_coppock_green_2021_study_1/variations.R")
