# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment E-1: endorsements of a COVID-19 vaccine ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. Each respondent's potential outcome is vaccine intention
# (Y, 1 for "very" or "somewhat likely") under each of 16 cells: eight arms (control and seven
# endorsers: Trump, Trump and Fauci, Fauci, a spiritual leader, a health insurer, a pharmacy, and the
# respondent's personal physician) crossed with two framings of the question (Personal and Social).
# The survey weights (`weights`, raking weights averaging 1) say how many people in the target
# population each respondent stands for, so the paper's inquiry is the population average effect:
# the weighted mean of the effects in the realized sample. The three families of inquiries are
# (1) `ate_<endorser>`, the weighted effect of the endorser against control with the two
# framings weighted equally; (2) `ate_<endorser>_<framing>`, the same within one framing; and
# (3) `sate_<endorser>`, the unweighted effect in the 14,906 respondents. The published
# estimators fit each endorser against control on its own (the two arms only) with Lin's
# weighted adjustment and HC1 standard errors ("Lin", pooled over the framings; Table S1, and
# within each framing for Figure 2). Two estimators are not the paper's headline: the weighted
# difference in means over all eight arms ("DIM"), and the same two estimators without the
# weights ("Lin unweighted" and "DIM unweighted"), which the deposit also fits (its `unweighted/` scripts) and
# which target the unweighted inquiry. Each step's label has the method before the first comma;
# diagnose.R relabels the outputs "<inquiry> <method>". Arm and framing are assigned by
# independent draws (the realized sizes fit them; the procedure is not documented), and the
# indicator columns are data preparation.

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    ate_trump = weighted.mean((Y_cell_trump_personal + Y_cell_trump_social) / 2 - (Y_cell_control_personal + Y_cell_control_social) / 2, weights),
    ate_trumpfauci = weighted.mean((Y_cell_trumpfauci_personal + Y_cell_trumpfauci_social) / 2 - (Y_cell_control_personal + Y_cell_control_social) / 2, weights),
    ate_fauci = weighted.mean((Y_cell_fauci_personal + Y_cell_fauci_social) / 2 - (Y_cell_control_personal + Y_cell_control_social) / 2, weights),
    ate_spiritual = weighted.mean((Y_cell_spiritual_personal + Y_cell_spiritual_social) / 2 - (Y_cell_control_personal + Y_cell_control_social) / 2, weights),
    ate_insurance = weighted.mean((Y_cell_insurance_personal + Y_cell_insurance_social) / 2 - (Y_cell_control_personal + Y_cell_control_social) / 2, weights),
    ate_pharmacy = weighted.mean((Y_cell_pharmacy_personal + Y_cell_pharmacy_social) / 2 - (Y_cell_control_personal + Y_cell_control_social) / 2, weights),
    ate_physician = weighted.mean((Y_cell_physician_personal + Y_cell_physician_social) / 2 - (Y_cell_control_personal + Y_cell_control_social) / 2, weights),
    ate_trump_personal = weighted.mean(Y_cell_trump_personal - Y_cell_control_personal, weights),
    ate_trump_social = weighted.mean(Y_cell_trump_social - Y_cell_control_social, weights),
    ate_trumpfauci_personal = weighted.mean(Y_cell_trumpfauci_personal - Y_cell_control_personal, weights),
    ate_trumpfauci_social = weighted.mean(Y_cell_trumpfauci_social - Y_cell_control_social, weights),
    ate_fauci_personal = weighted.mean(Y_cell_fauci_personal - Y_cell_control_personal, weights),
    ate_fauci_social = weighted.mean(Y_cell_fauci_social - Y_cell_control_social, weights),
    ate_spiritual_personal = weighted.mean(Y_cell_spiritual_personal - Y_cell_control_personal, weights),
    ate_spiritual_social = weighted.mean(Y_cell_spiritual_social - Y_cell_control_social, weights),
    ate_insurance_personal = weighted.mean(Y_cell_insurance_personal - Y_cell_control_personal, weights),
    ate_insurance_social = weighted.mean(Y_cell_insurance_social - Y_cell_control_social, weights),
    ate_pharmacy_personal = weighted.mean(Y_cell_pharmacy_personal - Y_cell_control_personal, weights),
    ate_pharmacy_social = weighted.mean(Y_cell_pharmacy_social - Y_cell_control_social, weights),
    ate_physician_personal = weighted.mean(Y_cell_physician_personal - Y_cell_control_personal, weights),
    ate_physician_social = weighted.mean(Y_cell_physician_social - Y_cell_control_social, weights),
    sate_trump = mean((Y_cell_trump_personal + Y_cell_trump_social) / 2 - (Y_cell_control_personal + Y_cell_control_social) / 2),
    sate_trumpfauci = mean((Y_cell_trumpfauci_personal + Y_cell_trumpfauci_social) / 2 - (Y_cell_control_personal + Y_cell_control_social) / 2),
    sate_fauci = mean((Y_cell_fauci_personal + Y_cell_fauci_social) / 2 - (Y_cell_control_personal + Y_cell_control_social) / 2),
    sate_spiritual = mean((Y_cell_spiritual_personal + Y_cell_spiritual_social) / 2 - (Y_cell_control_personal + Y_cell_control_social) / 2),
    sate_insurance = mean((Y_cell_insurance_personal + Y_cell_insurance_social) / 2 - (Y_cell_control_personal + Y_cell_control_social) / 2),
    sate_pharmacy = mean((Y_cell_pharmacy_personal + Y_cell_pharmacy_social) / 2 - (Y_cell_control_personal + Y_cell_control_social) / 2),
    sate_physician = mean((Y_cell_physician_personal + Y_cell_physician_social) / 2 - (Y_cell_control_personal + Y_cell_control_social) / 2)
  ) +
  declare_assignment(
    Z = simple_ra(N, conditions = c("control", "trump", "trumpfauci", "fauci", "spiritual", "insurance", "pharmacy", "physician")),
    framing = simple_ra(N, conditions = c("personal", "social"))
  ) +
  declare_measurement(
    cell = str_c(Z, "_", framing),
    Y = reveal_outcomes(Y ~ cell),
    T_trump = as.numeric(Z == "trump"),
    T_trumpfauci = as.numeric(Z == "trumpfauci"),
    T_fauci = as.numeric(Z == "fauci"),
    T_spiritual = as.numeric(Z == "spiritual"),
    T_insurance = as.numeric(Z == "insurance"),
    T_pharmacy = as.numeric(Z == "pharmacy"),
    T_physician = as.numeric(Z == "physician")
  ) +
  declare_estimator(Y ~ T_trump, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "trump"),
    term = "T_trump", inquiry = "ate_trump", label = "Lin, trump") +
  declare_estimator(Y ~ T_trumpfauci, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "trumpfauci"),
    term = "T_trumpfauci", inquiry = "ate_trumpfauci", label = "Lin, trumpfauci") +
  declare_estimator(Y ~ T_fauci, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "fauci"),
    term = "T_fauci", inquiry = "ate_fauci", label = "Lin, fauci") +
  declare_estimator(Y ~ T_spiritual, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "spiritual"),
    term = "T_spiritual", inquiry = "ate_spiritual", label = "Lin, spiritual") +
  declare_estimator(Y ~ T_insurance, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "insurance"),
    term = "T_insurance", inquiry = "ate_insurance", label = "Lin, insurance") +
  declare_estimator(Y ~ T_pharmacy, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "pharmacy"),
    term = "T_pharmacy", inquiry = "ate_pharmacy", label = "Lin, pharmacy") +
  declare_estimator(Y ~ T_physician, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "physician"),
    term = "T_physician", inquiry = "ate_physician", label = "Lin, physician") +
  declare_estimator(Y ~ T_trump, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "trump") & framing == "personal",
    term = "T_trump", inquiry = "ate_trump_personal", label = "Lin, trump, personal") +
  declare_estimator(Y ~ T_trump, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "trump") & framing == "social",
    term = "T_trump", inquiry = "ate_trump_social", label = "Lin, trump, social") +
  declare_estimator(Y ~ T_trumpfauci, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "trumpfauci") & framing == "personal",
    term = "T_trumpfauci", inquiry = "ate_trumpfauci_personal", label = "Lin, trumpfauci, personal") +
  declare_estimator(Y ~ T_trumpfauci, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "trumpfauci") & framing == "social",
    term = "T_trumpfauci", inquiry = "ate_trumpfauci_social", label = "Lin, trumpfauci, social") +
  declare_estimator(Y ~ T_fauci, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "fauci") & framing == "personal",
    term = "T_fauci", inquiry = "ate_fauci_personal", label = "Lin, fauci, personal") +
  declare_estimator(Y ~ T_fauci, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "fauci") & framing == "social",
    term = "T_fauci", inquiry = "ate_fauci_social", label = "Lin, fauci, social") +
  declare_estimator(Y ~ T_spiritual, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "spiritual") & framing == "personal",
    term = "T_spiritual", inquiry = "ate_spiritual_personal", label = "Lin, spiritual, personal") +
  declare_estimator(Y ~ T_spiritual, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "spiritual") & framing == "social",
    term = "T_spiritual", inquiry = "ate_spiritual_social", label = "Lin, spiritual, social") +
  declare_estimator(Y ~ T_insurance, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "insurance") & framing == "personal",
    term = "T_insurance", inquiry = "ate_insurance_personal", label = "Lin, insurance, personal") +
  declare_estimator(Y ~ T_insurance, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "insurance") & framing == "social",
    term = "T_insurance", inquiry = "ate_insurance_social", label = "Lin, insurance, social") +
  declare_estimator(Y ~ T_pharmacy, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "pharmacy") & framing == "personal",
    term = "T_pharmacy", inquiry = "ate_pharmacy_personal", label = "Lin, pharmacy, personal") +
  declare_estimator(Y ~ T_pharmacy, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "pharmacy") & framing == "social",
    term = "T_pharmacy", inquiry = "ate_pharmacy_social", label = "Lin, pharmacy, social") +
  declare_estimator(Y ~ T_physician, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "physician") & framing == "personal",
    term = "T_physician", inquiry = "ate_physician_personal", label = "Lin, physician, personal") +
  declare_estimator(Y ~ T_physician, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "physician") & framing == "social",
    term = "T_physician", inquiry = "ate_physician_social", label = "Lin, physician, social") +
  declare_estimator(Y ~ Z, .method = lm_robust, weights = weights, se_type = "HC1",
    term = c("Ztrump", "Ztrumpfauci", "Zfauci", "Zspiritual", "Zinsurance", "Zpharmacy", "Zphysician"),
    inquiry = c("ate_trump", "ate_trumpfauci", "ate_fauci", "ate_spiritual", "ate_insurance", "ate_pharmacy", "ate_physician"), label = "DIM") +
  declare_estimator(Y ~ T_trump, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = Z %in% c("control", "trump"),
    term = "T_trump", inquiry = "sate_trump", label = "Lin unweighted, trump") +
  declare_estimator(Y ~ T_trumpfauci, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = Z %in% c("control", "trumpfauci"),
    term = "T_trumpfauci", inquiry = "sate_trumpfauci", label = "Lin unweighted, trumpfauci") +
  declare_estimator(Y ~ T_fauci, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = Z %in% c("control", "fauci"),
    term = "T_fauci", inquiry = "sate_fauci", label = "Lin unweighted, fauci") +
  declare_estimator(Y ~ T_spiritual, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = Z %in% c("control", "spiritual"),
    term = "T_spiritual", inquiry = "sate_spiritual", label = "Lin unweighted, spiritual") +
  declare_estimator(Y ~ T_insurance, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = Z %in% c("control", "insurance"),
    term = "T_insurance", inquiry = "sate_insurance", label = "Lin unweighted, insurance") +
  declare_estimator(Y ~ T_pharmacy, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = Z %in% c("control", "pharmacy"),
    term = "T_pharmacy", inquiry = "sate_pharmacy", label = "Lin unweighted, pharmacy") +
  declare_estimator(Y ~ T_physician, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = Z %in% c("control", "physician"),
    term = "T_physician", inquiry = "sate_physician", label = "Lin unweighted, physician") +
  declare_estimator(Y ~ Z, .method = lm_robust, se_type = "HC1",
    term = c("Ztrump", "Ztrumpfauci", "Zfauci", "Zspiritual", "Zinsurance", "Zpharmacy", "Zphysician"),
    inquiry = c("sate_trump", "sate_trumpfauci", "sate_fauci", "sate_spiritual", "sate_insurance", "sate_pharmacy", "sate_physician"), label = "DIM unweighted")
