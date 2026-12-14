# Kirkland and Coppock (2018), paired comparison: the 32 estimates the Discussion correlates, with their error covariance ----
# The Discussion reports that the MTurk and YouGov effect estimates correlate at 0.95. The maintained reproduction
# (text_mturk_yougov_correlation.R) shows how: four unweighted linear probability regressions of the choice on the
# candidate's attributes (Gender, Age, Race, Job, Political experience, and for partisan elections Party), nonpartisan and
# partisan elections separately, in each sample, clustered on the respondent (Stata's CR1); the coefficients present in both
# samples (the YouGov-only levels have no MTurk counterpart) are paired. This script rebuilds those 32 pairs from the
# deposit and adds what the paper does not report: the covariance among a sample's estimates. Within a sample the nonpartisan
# and partisan regressions use different elections of the same respondents, so every estimate in a sample is correlated with
# every other through the respondents' clusters (and, within a regression, through the shared reference category). The
# covariance of two estimates from two fits is the cluster-robust one: (X'X)^-1 [sum over clusters of s_a s_b'] (X'X)^-1 with
# s = X'e and the CR1 factor, which gives the printed SE on the diagonal. The two samples share no respondents. Also writes
# the weighted-YouGov estimates (the specification the main figure uses) for comparison. Run from the repository root.

library(tidyverse)
library(estimatr)

repro <- path.expand("~/git_projects/active_maintenance/kirkland_coppock_2018")
output_dir <- "studies/kirkland_coppock_2018_study_paired/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
load(file.path(repro, "original", "mturk_replication.RData"))
load(file.path(repro, "original", "yougov_replication.xlsx"))

main_rhs <- "Gender + Age + Race + Job + Political"

# One sample: the two regressions, their coefficients, and the full cross-fit cluster-robust covariance ----
sample_fits <- function(data, cluster_col, weighted = FALSE) {
  d <- data |> mutate(cluster_id = .data[[cluster_col]], w = if (weighted) weight else 1)
  fits <-
    list(nonpartisan = list(rhs = main_rhs, d = filter(d, Party == "non-partisan")),
         partisan = list(rhs = paste(main_rhs, "+ Party"), d = filter(d, Party != "non-partisan"))) |>
    imap(\(f, type) {
      fml <- as.formula(paste("win ~", f$rhs))
      dd <- f$d |> select(win, Gender, Age, Race, Job, Political, Party, w, cluster_id) |> drop_na() |> droplevels()
      mf <- model.frame(fml, dd)
      x <- model.matrix(fml, mf)
      y <- model.response(mf)
      w <- dd$w
      xtx_inv <- solve(crossprod(x * sqrt(w)))
      beta <- xtx_inv %*% crossprod(x * w, y)
      e <- as.numeric(y - x %*% beta)
      g <- dd$cluster_id
      score <- rowsum(x * w * e, g)
      correction <- nrow(score) / (nrow(score) - 1) * (nrow(x) - 1) / (nrow(x) - ncol(x))
      list(type = type, x = x, beta = beta[, 1], xtx_inv = xtx_inv, score = score, correction = correction, clusters = rownames(score))
    })
  terms <- imap(fits, \(f, type) tibble(type = type, term = colnames(f$x), estimate = f$beta)) |> list_rbind() |> filter(term != "(Intercept)")
  index <- terms |> mutate(key = str_c(type, "|", term))
  cov_block <- function(a, b) {
    clusters <- union(rownames(a$score), rownames(b$score))
    sa <- matrix(0, length(clusters), ncol(a$score), dimnames = list(clusters, NULL)); sa[rownames(a$score), ] <- a$score
    sb <- matrix(0, length(clusters), ncol(b$score), dimnames = list(clusters, NULL)); sb[rownames(b$score), ] <- b$score
    sqrt(a$correction * b$correction) * a$xtx_inv %*% crossprod(sa, sb) %*% t(b$xtx_inv)
  }
  full <- matrix(0, nrow(index), nrow(index), dimnames = list(index$key, index$key))
  for (ta in names(fits)) for (tb in names(fits)) {
    block <- cov_block(fits[[ta]], fits[[tb]])
    ra <- paste0(ta, "|", colnames(fits[[ta]]$x)); rb <- paste0(tb, "|", colnames(fits[[tb]]$x))
    keep_a <- ra %in% index$key; keep_b <- rb %in% index$key
    full[ra[keep_a], rb[keep_b]] <- block[keep_a, keep_b, drop = FALSE]
  }
  list(terms = index |> mutate(std.error = sqrt(diag(full))), covariance = full)
}

# The published estimates through lm_robust, to check the hand-built covariance's diagonal ----
published_fit <- function(data, cluster_col, weighted = FALSE) {
  d <- data |> mutate(cluster_id = .data[[cluster_col]])
  fit <- function(rhs, model_data) {
    fml <- as.formula(paste("win ~", rhs))
    if (weighted) lm_robust(fml, data = model_data, weights = weight, clusters = cluster_id, se_type = "stata") else lm_robust(fml, data = model_data, clusters = cluster_id, se_type = "stata")
  }
  bind_rows(
    fit(main_rhs, filter(d, Party == "non-partisan")) |> tidy() |> mutate(type = "nonpartisan"),
    fit(paste(main_rhs, "+ Party"), filter(d, Party != "non-partisan")) |> tidy() |> mutate(type = "partisan")) |>
    filter(term != "(Intercept)") |> select(type, term, estimate_lm = estimate, se_lm = std.error)
}

mturk <- sample_fits(mturk_clean, "resp_mturkid")
yougov <- sample_fits(yougov_clean, "caseid")
yougov_w <- sample_fits(yougov_clean, "caseid", weighted = TRUE)

# Gate: hand-built estimates and SEs equal lm_robust's ----
agree <- function(fits, data, cluster_col, weighted = FALSE) {
  x <- fits$terms |> left_join(published_fit(data, cluster_col, weighted), by = c("type", "term"))
  stopifnot(!anyNA(x$estimate_lm))
  max(abs(x$estimate - x$estimate_lm), abs(x$std.error - x$se_lm))
}
agreement <- tibble(
  sample = c("MTurk", "YouGov", "YouGov weighted"),
  max_abs_difference = c(agree(mturk, mturk_clean, "resp_mturkid"), agree(yougov, yougov_clean, "caseid"), agree(yougov_w, yougov_clean, "caseid", TRUE)))
print(agreement)
stopifnot(all(agreement$max_abs_difference < 1e-8))

# The pairs: terms in both samples ----
pairs <-
  inner_join(mturk$terms, yougov$terms, by = c("type", "term", "key"), suffix = c("_mturk", "_yougov")) |>
  left_join(yougov_w$terms |> select(key, estimate_yougov_w = estimate, se_yougov_w = std.error), by = "key") |>
  mutate(attribute = str_extract(term, "^(Gender|Age|Race|Job|Political|Party)"), group = str_c(attribute, ", ", type), label = str_remove(term, "^(Gender|Age|Race|Job|Political|Party)")) |>
  select(key, type, attribute, group, label, estimate_mturk, se_mturk = std.error_mturk, estimate_yougov, se_yougov = std.error_yougov, estimate_yougov_w, se_yougov_w)
stopifnot(nrow(pairs) == 32)

submatrix <- \(m) m[pairs$key, pairs$key]
error_covariance <- bind_rows(
  as_tibble(submatrix(mturk$covariance), rownames = "a") |> pivot_longer(-a, names_to = "b", values_to = "covariance") |> mutate(sample = "mturk"),
  as_tibble(submatrix(yougov$covariance), rownames = "a") |> pivot_longer(-a, names_to = "b", values_to = "covariance") |> mutate(sample = "yougov")) |>
  mutate(se_a = pairs$se_mturk[match(a, pairs$key)], se_b = pairs$se_mturk[match(b, pairs$key)])
write_csv(pairs, file.path(output_dir, "pairs.csv"))
write_csv(error_covariance |> select(sample, a, b, covariance), file.path(output_dir, "error_covariance.csv"))
write_csv(agreement, file.path(output_dir, "data_gate.csv"))

# Summary of the error correlations among the 32 estimates in each sample ----
corr_summary <- map(c(mturk = "mturk", yougov = "yougov"), \(s) {
  cv <- submatrix(if (s == "mturk") mturk$covariance else yougov$covariance)
  r <- cov2cor(cv)
  tibble(sample = s, min_eigenvalue = min(eigen(r, symmetric = TRUE, only.values = TRUE)$values), mean_abs_offdiag = mean(abs(r[lower.tri(r)])), max_abs_offdiag = max(abs(r[lower.tri(r)])),
         mean_cross_type = mean(r[outer(pairs$type, pairs$type, "!=")]), mean_same_attribute = mean(r[outer(pairs$group, pairs$group, "==") & lower.tri(r)]))
}) |> list_rbind()
write_csv(corr_summary, file.path(output_dir, "error_correlation_summary.csv"))
print(corr_summary, width = 200)
print(pairs |> summarize(pairs = n(), groups = n_distinct(group), median_se_mturk = median(se_mturk), median_se_yougov = median(se_yougov), sd_mturk = sd(estimate_mturk), sd_yougov = sd(estimate_yougov), pearson = cor(estimate_mturk, estimate_yougov)), width = 200)
