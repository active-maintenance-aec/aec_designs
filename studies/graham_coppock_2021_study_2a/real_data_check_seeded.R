# Graham and Coppock (2021), Study 2a: the real-data check made to fail on a seeded defect ----
# Runs the check in diagnose.R (from the published values to the `reproduces` flag) on the data as built, which must
# reproduce every published row, and again on a copy of the data with the change answer `YC` reverse-coded, which must
# not. Writes the failing run to output/real_data_check_seeded_failure.csv. Nothing else is rewritten. Run from the
# repository root.

source("studies/graham_coppock_2021_study_2a/data.R")
schedules <- list("Sharp null" = tibble())
source("studies/graham_coppock_2021_study_2a/design.R")

diagnose_lines <- read_lines("studies/graham_coppock_2021_study_2a/diagnose.R")
first <- str_which(diagnose_lines, "^maintained <-")[1]
last <- str_which(diagnose_lines, "^write_csv\\(real_data_check")[1]
check_lines <- diagnose_lines[first:last][!str_detect(diagnose_lines[first:last], "^write_csv\\(real_data_check")]

run_check <- function(data) {
  scope <- new.env(parent = globalenv())
  scope$dat <- data
  eval(parse(text = check_lines), scope)
  scope$real_data_check
}

real_check <- run_check(dat)
seeded <- dat |> mutate(across(starts_with("YC"), \(x) -x))
seeded_check <- run_check(seeded)
write_csv(seeded_check, "studies/graham_coppock_2021_study_2a/output/real_data_check_seeded_failure.csv")

print(tibble(run = c("as built", "seeded"), published_rows = c(sum(!is.na(real_check$published_estimate)), sum(!is.na(seeded_check$published_estimate))),
  failing_rows = c(sum(!real_check$reproduces, na.rm = TRUE), sum(!seeded_check$reproduces, na.rm = TRUE))))
stopifnot(all(real_check$reproduces[!is.na(real_check$published_estimate)]), !all(seeded_check$reproduces[!is.na(seeded_check$published_estimate)]))
