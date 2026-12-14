# Site helpers: every page reads only a study's committed output/ files ----
# diagnosands.csv (one row per model, inquiry, and estimator) and models.csv (one row per
# model, from model_table()), so rendering never reruns a diagnosis or touches data.

library(tidyverse)
library(gt)
library(ggrepel)

method_colors <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#999999")

# The method is the estimator label less the inquiry's name (without "ATE_"), removed only as a whole
# word at the start or end of the label ("ATE Lin", "Stratified dose_1"); an unanchored removal turned
# "group bootstrap" into "group ootstrap" for inquiry "b".
read_study <- function(study, file = "diagnosands.csv") {
  output <- file.path("studies", study, "output")
  models <- read_csv(file.path(output, "models.csv"), show_col_types = FALSE)
  read_csv(file.path(output, file), show_col_types = FALSE) |>
    left_join(models, by = "design") |>
    mutate(
      design = factor(design, levels = models$design),
      inquiry_name = str_escape(str_remove(inquiry, "^ATE_")),
      method = str_trim(str_remove(estimator, str_c("^", inquiry_name, "(\\s+|$)|\\s+", inquiry_name, "$"))),
      method = if_else(method == "", estimator, method)
    ) |>
    select(-inquiry_name)
}

# One row of a diagnosands table ----
# The model whose label starts with `model_prefix`, one estimator and inquiry, and any further columns
# matched to a value given in `...` (a NULL value is skipped; numbers match to 1e-9). Stops unless
# exactly one row matches, so a page's inline number can never silently come from the wrong row.
diagnosand_row <- function(diagnosands, model_prefix, estimator, inquiry, ...) {
  at <- compact(list(...))
  out <- filter(diagnosands, str_starts(model, fixed(model_prefix)), .data$estimator == .env$estimator, .data$inquiry == .env$inquiry)
  for (col in names(at)) {
    value <- at[[col]]
    out <- if (is.numeric(value)) filter(out, !is.na(.data[[col]]), abs(.data[[col]] - value) < 1e-9) else filter(out, .data[[col]] == value)
  }
  if (nrow(out) != 1) stop(nrow(out), " rows for model ", model_prefix, ", estimator ", estimator, ", inquiry ", inquiry)
  out
}

# The models a study is diagnosed under ----
model_set_table <- function(study) {
  read_csv(file.path("studies", study, "output", "models.csv"), show_col_types = FALSE) |>
    select(Model = design, Family = family) |>
    gt() |>
    tab_options(table.font.size = "small")
}

# Power across the ex ante effect grid, one panel per inquiry ----
# `keep` selects the ex ante rows that form the curve (by default, no heterogeneity).
# Methods are labeled where their curves sit furthest apart.
power_plot <- function(study, x = "effect", x_label = "Ex ante average effect", keep = slope == 0, inquiries = NULL, file = "diagnosands.csv") {
  gg_df <-
    read_study(study, file) |>
    filter(family == "Ex ante", {{ keep }}, is.null(inquiries) | inquiry %in% inquiries) |>
    mutate(x = .data[[x]], inquiry = str_replace_all(str_remove(inquiry, "^ATE_"), "_", " "))
  label_x <-
    gg_df |>
    summarize(spread = max(power) - min(power), .by = c(inquiry, x)) |>
    slice_max(spread, n = 1, with_ties = FALSE, by = inquiry) |>
    select(inquiry, x)
  label_df <- semi_join(gg_df, label_x, by = c("inquiry", "x"))

  ggplot(gg_df, aes(x, power, color = method)) +
    geom_hline(yintercept = c(0.05, 0.8), linetype = "dotted", color = "grey60") +
    geom_line(linewidth = 0.6) +
    geom_point(size = 2) +
    geom_text_repel(data = label_df, aes(label = method), nudge_x = 0.04 * diff(range(gg_df$x)),
      hjust = 0, size = 3.2, segment.color = NA, seed = 343) +
    scale_y_continuous(limits = c(0, 1), breaks = c(0.05, 0.25, 0.5, 0.8, 1)) +
    scale_color_manual(values = method_colors) +
    facet_wrap(~inquiry) +
    labs(x = x_label, y = "Power") +
    theme_minimal(base_size = 12) +
    theme(legend.position = "none", panel.grid.minor = element_blank())
}

# Diagnosands for a set of model families (and optionally inquiries), one row per inquiry, model, and estimator ----
diagnosand_table <- function(study, families, inquiries = NULL) {
  read_study(study) |>
    filter(family %in% families, is.null(inquiries) | inquiry %in% inquiries) |>
    arrange(inquiry, design, method) |>
    mutate(inquiry = str_replace_all(str_remove(inquiry, "^ATE_"), "_", " ")) |>
    select(Inquiry = inquiry, Model = design, Estimator = method, Estimand = mean_estimand, Bias = bias,
      `SD of estimates` = sd_estimate, RMSE = rmse, Power = power, Coverage = coverage) |>
    mutate(Model = as.character(Model)) |>
    gt() |>
    fmt_number(c(Estimand, Bias, `SD of estimates`, RMSE), n_sigfig = 3) |>
    fmt_number(c(Power, Coverage), decimals = 2) |>
    tab_options(table.font.size = "small")
}

# A file of a study's code (design.R by default), as a code block ----
design_source <- function(study, file = "design.R") {
  code <- read_lines(file.path("studies", study, file))
  knitr::asis_output(str_c("```r\n", str_flatten(code, "\n"), "\n```\n"))
}

# What each model assumes, keyed by family ----
model_descriptions <- c(
  "Sharp null" = "Every unit's treated outcome equals its control outcome: treatment does nothing to anyone. Every point sits on the 45-degree line.",
  "Constant" = "Every unit's effect equals the observed difference in means. Points sit on one line parallel to the 45-degree line, except where the outcome is bounded: units the line would carry out of range are held at the bound, and the shift for the rest is solved so the average effect is still the observed difference.",
  "Copula OLS" = "Each missing potential outcome is an OLS prediction from the pre-treatment covariates plus a residual drawn from the units observed in that condition. rho sets how a unit's residuals are tied across conditions: at rho = 1 a unit keeps its rank (points hug a rising curve); at rho = 0 its residuals are independent, the most heterogeneous effects the covariates allow (points form a cloud).",
  "Forest" = "The same as the copula, with cross-fitted generalized random forest predictions in place of OLS, so nonlinearities and interactions in the covariates can enter.",
  "Ex ante" = "Control outcomes from the rho = 0 copula with a hypothesized effect added, so no treated outcome enters. These models trace out power."
)

# Y(0) against Y(1) for a sample of units under each ex post model ----
po_plot <- function(study, control, treated, axis_label, jitter = 0, ncol = 4) {
  models <- read_csv(file.path("studies", study, "output", "models.csv"), show_col_types = FALSE)
  gg_df <-
    read_csv(file.path("studies", study, "output", "potential_outcomes.csv"), show_col_types = FALSE) |>
    filter(column %in% c(control, treated)) |>
    mutate(column = if_else(column == control, "y0", "y1")) |>
    pivot_wider(names_from = column, values_from = value) |>
    semi_join(filter(models, family != "Ex ante"), by = "design") |>
    mutate(design = factor(design, levels = models$design))

  ggplot(gg_df, aes(y0, y1)) +
    geom_abline(linetype = "dashed", color = "grey60") +
    geom_point(alpha = 0.35, size = 0.9, color = "#0072B2",
      position = position_jitter(width = jitter, height = jitter, seed = 343)) +
    facet_wrap(~design, ncol = ncol) +
    scale_x_continuous(breaks = scales::breaks_pretty(n = 4), labels = scales::label_comma()) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 4), labels = scales::label_comma()) +
    coord_equal() +
    labs(x = str_glue("{axis_label}, control"), y = str_glue("{axis_label}, treated")) +
    theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(), panel.spacing = unit(1.5, "lines"))
}

# The sampling distribution against the estimand under each ex post model ----
# Bars span the middle 95 percent of the simulated estimates, dots mark their mean, and
# black ticks mark the estimand.
ex_post_plot <- function(study, inquiries = NULL, fig_width = 9) {
  models <- read_csv(file.path("studies", study, "output", "models.csv"), show_col_types = FALSE)
  gg_df <-
    read_csv(file.path("studies", study, "output", "estimate_quantiles.csv"), show_col_types = FALSE) |>
    semi_join(filter(models, family != "Ex ante"), by = "design") |>
    filter(is.null(inquiries) | inquiry %in% inquiries) |>
    mutate(
      design = factor(design, levels = rev(models$design)),
      method = str_trim(str_remove(estimator, fixed(str_remove(inquiry, "^ATE_")))),
      method = if_else(method == "", estimator, method),
      inquiry = str_replace_all(str_remove(inquiry, "^ATE_"), "_", " ")
    )
  # Reserve room right of each panel's widest bar for the longest label in that panel:
  # a label of n characters takes about n * 0.065 inches of a panel `panel_in` wide.
  panel_in <- (fig_width - 2) / wrap_dims(n_distinct(gg_df$inquiry))[2]
  label_df <-
    filter(gg_df, design == levels(design)[length(levels(design))]) |>
    mutate(
      lo = min(gg_df$q025[gg_df$inquiry == first(inquiry)]),
      hi = max(gg_df$q975[gg_df$inquiry == first(inquiry)]),
      share = (max(str_length(method)) + 2) * 0.065 / panel_in,
      label_end = lo + (hi - lo) / (1 - share),
      .by = inquiry
    )
  dodge <- position_dodge(width = 0.6)

  ggplot(gg_df, aes(y = design, color = method, group = method)) +
    geom_linerange(aes(xmin = q025, xmax = q975), linewidth = 1.2, alpha = 0.6, position = dodge) +
    geom_point(aes(x = mean_estimate), size = 1.8, position = dodge) +
    geom_point(aes(x = estimand), shape = 124, size = 5, color = "black") +
    geom_text(data = label_df, aes(x = q975, label = method), hjust = -0.15, size = 3, position = dodge) +
    geom_blank(data = label_df, aes(x = label_end)) +
    scale_color_manual(values = method_colors) +
    scale_x_continuous(expand = expansion(mult = 0.04)) +
    facet_wrap(~inquiry, scales = "free_x") +
    labs(x = "Estimate", y = NULL) +
    theme_minimal(base_size = 11) +
    theme(legend.position = "none", panel.grid.minor = element_blank(), panel.spacing.x = unit(1.5, "lines"))
}

# Diagnosands across the variations for a future design, by sample size (log scale) ----
# `gg_df` is a study's variations.csv with a `method` column and whatever panel columns the
# page builds. `cols` and `rows` name the facet columns; `linetype` names an optional column
# for a second design choice (its first level is solid and carries the labels). The panel
# where the methods sit furthest apart is labeled, then any panel with a method not yet labeled, so
# panels that share their methods are labeled once. Labels sit at the size where the panel's methods
# are furthest apart, or at the size nearest `label_x` when it is given.
variations_plot <- function(gg_df, y = "power", y_label = "Power", cols, rows = NULL, linetype = NULL,
  x_label = "Respondents", base_size = 11, label_x = NULL) {
  gg_df <- mutate(gg_df, y = .data[[y]], line = if (is.null(linetype)) "one" else .data[[linetype]])
  facets <- c(cols, rows)
  first_line <- filter(gg_df, line == first(sort(line)), .by = all_of(facets))
  label_at <-
    first_line |>
    summarize(spread = max(y) - min(y), .by = all_of(c(facets, "n"))) |>
    mutate(priority = if (is.null(label_x)) spread else -abs(log(n / label_x))) |>
    slice_max(priority, n = 1, with_ties = FALSE, by = all_of(facets)) |>
    arrange(desc(spread))
  panel_methods <- map(seq_len(nrow(label_at)), \(i) unique(semi_join(first_line, label_at[i, ], by = facets)$method))
  adds_method <- map_lgl(seq_along(panel_methods), \(i) !all(panel_methods[[i]] %in% unlist(panel_methods[seq_len(i - 1)])))
  label_df <- semi_join(first_line, label_at[adds_method, ], by = c(facets, "n"))

  plot <-
    ggplot(gg_df, aes(n, y, color = method, linetype = line, group = interaction(method, line))) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 1.6) +
    geom_text_repel(data = label_df, aes(label = method), direction = "y", nudge_x = 0.12, hjust = 0,
      size = 3, segment.color = "grey70", min.segment.length = 0.3, seed = 343) +
    scale_x_log10(breaks = sort(unique(gg_df$n)), labels = scales::label_comma(), expand = expansion(mult = 0.12)) +
    scale_color_manual(values = method_colors) +
    facet_grid(rows = if (is.null(rows)) NULL else vars(.data[[rows]]), cols = vars(.data[[cols]])) +
    labs(x = x_label, y = y_label) +
    theme_minimal(base_size = base_size) +
    theme(legend.position = "none", panel.grid.minor = element_blank(), panel.spacing = unit(1.2, "lines"),
      axis.text.x = element_text(angle = 45, hjust = 1))
  if (y == "power") {
    plot <- plot +
      geom_hline(yintercept = c(0.05, 0.8), linetype = "dotted", color = "grey60") +
      scale_y_continuous(limits = c(0, 1), breaks = c(0.05, 0.25, 0.5, 0.8, 1))
  } else if (y == "bias") {
    plot <- plot + geom_hline(yintercept = 0, linetype = "dotted", color = "grey60")
  } else {
    plot <- plot + scale_y_continuous(limits = c(0, NA))
  }
  plot
}

# The smallest effect a design detects with power 0.8, by sample size (log scale) ----
# `gg_df` has one row per inquiry and size: `n`, `mde` (2.8 times the SD of the estimates, the
# normal approximation for a two-sided 0.05 test, on whatever scale the page puts it), `inquiry`
# (one line each), and `estimand` (the kind of inquiry: one color and one label each). The
# dotted vertical line marks the design as run. `facet` names a column whose values get their
# own panel and y scale, for inquiries measured in different units.
mde_plot <- function(gg_df, as_run, x_label = "Respondents", y_label = "Minimum detectable effect", base_size = 11,
                     facet = NULL) {
  label_df <-
    gg_df |>
    filter(n == max(n)) |>
    summarize(mde = mean(mde), .by = all_of(c("estimand", "n", facet)))

  ggplot(gg_df, aes(n, mde, color = estimand)) +
    geom_vline(xintercept = as_run, linetype = "dotted", color = "grey60") +
    geom_line(aes(group = inquiry), linewidth = 0.5, alpha = 0.7) +
    geom_point(size = 1.4, alpha = 0.7) +
    geom_text_repel(data = label_df, aes(label = estimand), direction = "y", hjust = 0, nudge_x = 0.04, size = 3.4,
      segment.color = NA, box.padding = 0.15, seed = 343) +
    scale_x_log10(breaks = sort(unique(gg_df$n)), labels = scales::label_comma(), expand = expansion(mult = c(0.05, 0.3))) +
    scale_y_continuous(limits = c(0, NA), breaks = scales::breaks_pretty(n = 6)) +
    scale_color_manual(values = method_colors) +
    labs(x = x_label, y = y_label) +
    theme_minimal(base_size = base_size) +
    theme(legend.position = "none", panel.grid.minor = element_blank()) +
    if (is.null(facet)) NULL else facet_wrap(vars(.data[[facet]]), scales = "free_y")
}
