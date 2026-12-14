# Assignment procedure for the main experiment, decided by assignment_procedure() as in study 2:
# the five lists' arm sizes against one half, the 32 joint cells against one thirty-second each
# (which also tests that the five assignments are independent), and question order against one half.
# Writes output/assignment_check.csv.

library(tidyverse)

source("studies/aronow_etal_2015_study_1/data.R")
source("R/assignment.R")
output_dir <- "studies/aronow_etal_2015_study_1/output"

# Arm sizes ----
list_sizes <-
  map(1:5, \(k) dat |> count(arm = .data[[str_glue("Z{k}")]], name = "n") |> mutate(block = str_glue("list {k}"), prob = 0.5)) |>
  list_rbind()
joint_sizes <-
  dat |>
  mutate(cell = str_c(Z1, Z2, Z3, Z4, Z5, sep = "/")) |>
  count(cell, name = "n") |>
  complete(cell = str_c(rep(c("control", "treatment"), each = 16), rep(rep(c("control", "treatment"), each = 8), 2), rep(rep(c("control", "treatment"), each = 4), 4),
    rep(rep(c("control", "treatment"), each = 2), 8), rep(c("control", "treatment"), 16), sep = "/"), fill = list(n = 0)) |>
  mutate(prob = 1 / 32)
order_sizes <- dat |> count(arm = listsfirst, name = "n") |> mutate(prob = 0.5)

# Decision ----
assignment_check <-
  bind_rows(
    assignment_procedure(list_sizes) |> mutate(sizes = "five lists, each against one half"),
    assignment_procedure(joint_sizes) |> mutate(sizes = "32 joint cells against one thirty-second"),
    assignment_procedure(order_sizes) |> mutate(sizes = "question order, against one half")
  )
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)
