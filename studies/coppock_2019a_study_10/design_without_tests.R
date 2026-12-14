# The design of design.R without the three randomization-inference tests ----
# The tests cost 8 seconds per simulation against 0.2 for everything else, so the diagnosis of the
# estimators (diagnose.R) runs this file, via diagnose_each(), and the diagnosis of the tests
# (diagnose_ri.R) runs design.R. The tests are the last three steps.
source("studies/coppock_2019a_study_10/design.R", local = TRUE)
design <- reduce(unclass(design)[1:15], `+`)
