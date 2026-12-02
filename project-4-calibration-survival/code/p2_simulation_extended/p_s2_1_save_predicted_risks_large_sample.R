###
### Save predicted risks and true calibration for the extended large sample
###

rm(list = ls())
setwd("PATH/TO/ROOT")
options(scipen = 999)

### Load functions
source("R/functions.R")
source("R/functions_iterative_bisection.R")
library(survival)

###
### Define all simulation scenario inputs
###

crossing <- tidyr::expand_grid(
  "pred_p" = c(20),
  "corr_devel" = c(2, 3),
  "corr_valid" = c(2, 3),
  "model" = c(1, 2, 3, 4),
  "dgp_form" = c(1, 2, 3, 4),
  "target_ep" = c(1, 2),
  "target_cens" = c(1, 2),
  "cens_multiplier" = c(1, 2),
  "m_valid" = c(1000000)
)

### Extract scenario from command line
row <- as.numeric(commandArgs(trailingOnly = TRUE)[1])
stopifnot(length(row) == 1L, !is.na(row), row >= 1L, row <= nrow(crossing))
print(crossing[row, ])

###
### Define variables that change from scenario to scenario
###

### Extract number of predictors
pred_p <- as.numeric(crossing[row, "pred_p"])
print(paste("pred_p =", pred_p))

### Extract DGP form
### 1: linear; 2: nonlinear; 3: interactions; 4: nonlinear and interactions.
dgp_form <- as.numeric(crossing[row, "dgp_form"])
dgp_form_label <- c(
  "linear",
  "nonlinear",
  "interactions",
  "nonlinear_interactions"
)[dgp_form]
print(paste("dgp_form =", dgp_form_label))

### Extract predictor correlation in the development dataset
rho_devel <- c(0, 0.1, 0.25)[as.numeric(crossing[row, "corr_devel"])]
print(paste("rho_devel =", rho_devel))

### Extract predictor correlation in the validation dataset
rho_valid <- c(0, 0.1, 0.25)[as.numeric(crossing[row, "corr_valid"])]
print(paste("rho_valid =", rho_valid))

### Extract target event proportion
target_ep <- c(0.05, 0.25)[as.numeric(crossing[row, "target_ep"])]
print(paste("target_ep =", target_ep))

### Extract target latent censoring proportion
target_cens <- c(0.1, 0.5)[as.numeric(crossing[row, "target_cens"])]
print(paste("target_cens =", target_cens))

### Extract the multiplier applied to the event coefficients
### when constructing the censoring mechanism
cens_multiplier <- c(0.5, 1)[as.numeric(crossing[row, "cens_multiplier"])]
print(paste("cens_multiplier =", cens_multiplier))

### Extract fitted prediction model
model <- as.numeric(crossing[row, "model"])
print(paste("model =", model))

### Extract validation sample size
m_valid <- as.numeric(crossing[row, "m_valid"])
print(paste("m_valid =", m_valid))

###
### 1. Specify the desired data-generating process
###

gamma_shape <- 1.2
t_eval <- 10
target_c <- 0.8

### Define relative effects for the 20 original linear predictors.
beta_rel_linear <- c(
  rep(1.2, 7),
  rep(0.7, 7),
  rep(0.2, 6)
)

### Initialise empty definitions for derived DGP terms.
nonlinear_predictors <- integer(0)
interaction_pairs <- matrix(integer(0), ncol = 2L)
beta_rel_nonlinear <- numeric(0)
beta_rel_interaction <- numeric(0)

### Add centred quadratic effects for x1 to x4 under DGP forms 2 and 4.
if (dgp_form %in% c(2, 4)) {
  nonlinear_predictors <- c(
    1L,
    2L,
    3L,
    4L
  )
}

### Add interactions between x1 and odd-numbered predictors x3 to x19
### under DGP forms 3 and 4.
if (dgp_form %in% c(3, 4)) {
  interaction_pairs <- matrix(
    c(
      1L, 3L,
      1L, 5L,
      1L, 7L,
      1L, 9L,
      1L, 11L,
      1L, 13L,
      1L, 15L,
      1L, 17L,
      1L, 19L
    ),
    ncol = 2L,
    byrow = TRUE
  )
}

### Assign relative effect sizes to the derived terms.
beta_rel_nonlinear <- rep(
  0.5,
  length(nonlinear_predictors)
)

beta_rel_interaction <- rep(
  0.7,
  nrow(interaction_pairs)
)

### Combine coefficients in the order used by .make_dgp_design().
beta_rel <- c(
  beta_rel_linear,
  beta_rel_nonlinear,
  beta_rel_interaction
)

### Confirm one coefficient is supplied for every DGP design column.
stopifnot(
  length(beta_rel_linear) == pred_p,
  length(beta_rel) ==
    pred_p +
    length(nonlinear_predictors) +
    nrow(interaction_pairs)
)

###
### 2. Tune the development event DGP
###

bisection_tuned_devel <- solve_weibull_cox_dgp_params(
  p = pred_p,
  beta_rel = beta_rel,
  nonlinear_predictors = nonlinear_predictors,
  interaction_pairs = interaction_pairs,
  rho = rho_devel,
  gamma_shape = gamma_shape,
  t_eval = t_eval,
  target_c = target_c,
  target_event_prop = target_ep,
  N_search = 1000000,
  seed = 2026
)

cat("Tuned coefficients (beta = sigma * beta_rel):\n")
print(round(bisection_tuned_devel$beta, 4))
cat("\nsigma   :", bisection_tuned_devel$sigma, "\n")
cat("lambda0 :", bisection_tuned_devel$lambda0, "\n")
cat(
  "Population-level achieved C-index      :",
  round(bisection_tuned_devel$achieved_c, 4),
  "(target", target_c, ")\n"
)
cat(
  "Population-level achieved event prop   :",
  round(bisection_tuned_devel$achieved_event_prop, 4),
  "(target", target_ep, ")\n\n"
)

###
### 3. Add censoring to the development DGP
###

bisection_tuned_devel_cens <- add_shared_censoring_mechanism(
  dgp = bisection_tuned_devel,
  cens_multiplier = cens_multiplier,
  target_censoring_prop = target_cens,
  gamma_shape_cens = 1,
  N_search = 1000000,
  seed = 2027
)

### Print development censoring diagnostics
cat("Censoring multiplier:", cens_multiplier, "\n")
cat("Development score correlation:", bisection_tuned_devel_cens$achieved_dep, "\n")
cat("Development censoring-score SD:", bisection_tuned_devel_cens$sd_lp_cens, "\n")
cat("Development target censoring prop:", bisection_tuned_devel_cens$target_censoring_prop, "\n")
cat("Development achieved censoring prop:", bisection_tuned_devel_cens$achieved_censoring_prop, "\n\n")

###
### 4. Simulate development data and fit the prediction model
###

dat.devel <- simulate_from_dgp_params(
  n = 1000000,
  dgp = bisection_tuned_devel_cens,
  keep_latent = TRUE
)

cat(
  "Simulated development dataset: n =",
  nrow(dat.devel),
  "with columns:",
  paste(names(dat.devel), collapse = ", "),
  "\n"
)
cat("Empirical event proportion after censoring:", mean(dat.devel$status), "\n")

### Keep the four fitted models as linear main-effects models.
if (model == 1) {
  formula.rhs <- paste0("x", 8:20, collapse = "+")
} else if (model == 2) {
  formula.rhs <- paste0("x", c(1:7, 15:20), collapse = "+")
} else if (model == 3) {
  formula.rhs <- paste0("x", 1:14, collapse = "+")
} else if (model == 4) {
  formula.rhs <- paste0("x", 1:20, collapse = "+")
} else {
  stop("model must be 1, 2, 3 or 4")
}

fit1 <- survival::coxph(
  stats::as.formula(
    paste0(
      "Surv(time, status) ~ ",
      formula.rhs
    )
  ),
  data = dat.devel
)

bhaz1 <- survival::basehaz(
  fit1,
  centered = TRUE
)

###
### 5. Construct the validation event DGP
###

### Retain the solved development event mechanism but change the distribution
### of the original predictors to the validation correlation structure.
bisection_tuned_valid <- bisection_tuned_devel
bisection_tuned_valid$rho <- rho_valid
bisection_tuned_valid$corr_matrix <- make_compound_symmetry_corr(
  pred_p,
  rho_valid
)

### Recalculate the covariance of the complete validation DGP design.
set.seed(2028)

X_valid_search <- .simulate_covariates(
  N = 1000000,
  p = pred_p,
  corr_matrix = bisection_tuned_valid$corr_matrix
)

Z_valid_search <- .make_dgp_design(
  X = X_valid_search,
  nonlinear_predictors = bisection_tuned_valid$nonlinear_predictors,
  interaction_pairs = bisection_tuned_valid$interaction_pairs,
  interaction_centres = bisection_tuned_valid$interaction_centres
)

bisection_tuned_valid$Sigma_design <- stats::cov(Z_valid_search)

rm(
  X_valid_search,
  Z_valid_search
)

###
### 6. Tune validation censoring under the validation predictor distribution
###

bisection_tuned_valid_cens <- add_shared_censoring_mechanism(
  dgp = bisection_tuned_valid,
  cens_multiplier = cens_multiplier,
  target_censoring_prop = target_cens,
  gamma_shape_cens = 1,
  N_search = 1000000,
  seed = 2029
)

### Print validation censoring diagnostics
cat("Censoring multiplier:", cens_multiplier, "\n")
cat("Validation score correlation:", bisection_tuned_valid_cens$achieved_dep, "\n")
cat("Validation censoring-score SD:", bisection_tuned_valid_cens$sd_lp_cens, "\n")
cat("Validation target censoring prop:", bisection_tuned_valid_cens$target_censoring_prop, "\n")
cat("Validation achieved censoring prop:", bisection_tuned_valid_cens$achieved_censoring_prop, "\n\n")

###
### 7. Simulate the large validation dataset and estimate predicted risks
###

set.seed(1)

dat.valid <- simulate_from_dgp_params(
  n = m_valid,
  dgp = bisection_tuned_valid_cens,
  keep_latent = TRUE
)

surv_valid <- as.numeric(
  est_surv(
    newdata = dat.valid,
    fit = fit1,
    bhaz = bhaz1,
    t = t_eval
  )
)

### Fix boundaries issues
surv_valid <- pmin(pmax(surv_valid, 0.00001), 0.99999)

### Save the predicted survival probabilities using the full scenario ID.
saveRDS(
  surv_valid,
  paste0(
    "data/simulation_extended_large_sample_surv_valid",
    "_p", as.numeric(crossing[row, "pred_p"]),
    "_corrd", as.numeric(crossing[row, "corr_devel"]),
    "_corrv", as.numeric(crossing[row, "corr_valid"]),
    "_model", as.numeric(crossing[row, "model"]),
    "_dgp_form", as.numeric(crossing[row, "dgp_form"]),
    "_target_ep", as.numeric(crossing[row, "target_ep"]),
    "_target_cens", as.numeric(crossing[row, "target_cens"]),
    "_censmult", as.numeric(crossing[row, "cens_multiplier"]),
    "_m", as.numeric(crossing[row, "m_valid"]),
    ".rds"
  )
)

###
### 8. Estimate the DGP-based true calibration curve and metrics
###

### Use the true event linear predictor generated from the complete DGP design.
true.lp <- dat.valid$true.lp

### Confirm that the returned true linear predictor uses the expanded design.
X_valid_check <- as.matrix(
  dat.valid[
    ,
    paste0("x", seq_len(pred_p)),
    drop = FALSE
  ]
)

Z_valid_check <- .make_dgp_design(
  X = X_valid_check,
  nonlinear_predictors = bisection_tuned_valid_cens$nonlinear_predictors,
  interaction_pairs = bisection_tuned_valid_cens$interaction_pairs,
  interaction_centres = bisection_tuned_valid_cens$interaction_centres
)

true.lp.check <- as.numeric(
  Z_valid_check %*%
    bisection_tuned_valid_cens$beta
)

stopifnot(
  isTRUE(
    all.equal(
      true.lp,
      true.lp.check,
      tolerance = 1e-12
    )
  )
)

rm(
  X_valid_check,
  Z_valid_check,
  true.lp.check
)

### Calculate the cumulative baseline event hazard at the evaluation time.
cumhaz.t <-
  bisection_tuned_valid_cens$lambda0 *
  t_eval^bisection_tuned_valid_cens$gamma_shape

### Estimate the DGP-based reference calibration curve.
calib.true.object <- est_calib_true(
  data = dat.valid,
  fit = NULL,
  bhaz = NULL,
  t = t_eval,
  surv = surv_valid,
  true.lp = true.lp,
  cumhaz.t = cumhaz.t,
  nk = 5
)

### Extract the model and the data
calib.true <- calib.true.object[["true.dat"]]
calib.model.true <- calib.true.object[["calib.model.true"]]

### Calculate absolute miscalibration using the reference curve.
abs.diff.true <- abs(
  calib.true$pred.obs -
    calib.true$pred
)

### Calculate reference metrics over all validation individuals.
metrics.true <- c(
  "ICI" = mean(abs.diff.true),
  "E50" = stats::median(abs.diff.true),
  "E90" = as.numeric(
    stats::quantile(
      abs.diff.true,
      probs = 0.9
    )
  )
)

### Order the reference curve by the fitted model's predicted risk.
calib.true <- calib.true[
  order(calib.true$pred),
]

### Retain 1,000 evenly spaced rows for plotting.
plot.rows <- unique(
  round(
    seq(
      from = 1,
      to = nrow(calib.true),
      length.out = 1000
    )
  )
)

### Retain the plotting curve without individual IDs.
plot.data.true <- calib.true[
  plot.rows,
  c(
    "pred",
    "pred.obs",
    "Calibration"
  )
]

### Save the true curve, metrics and DGP diagnostics together.
output.true <- list(
  "plotdata" = plot.data.true,
  "ICI" = unname(metrics.true["ICI"]),
  "E50" = unname(metrics.true["E50"]),
  "E90" = unname(metrics.true["E90"]),
  "nk" = 5,
  "dgp_form" = dgp_form,
  "dgp_form_label" = dgp_form_label,
  "nonlinear_predictors" = nonlinear_predictors,
  "interaction_pairs" = interaction_pairs,
  "formula_rhs" = formula.rhs,
  "dgp_diagnostics" = list(
    target_c = target_c,
    achieved_c_devel = bisection_tuned_devel$achieved_c,
    target_event_prop = target_ep,
    achieved_event_prop_devel = bisection_tuned_devel$achieved_event_prop,
    cens_multiplier = cens_multiplier,
    achieved_dep_devel = bisection_tuned_devel_cens$achieved_dep,
    achieved_dep_valid = bisection_tuned_valid_cens$achieved_dep,
    sd_lp_event_devel = bisection_tuned_devel_cens$sd_lp_event,
    sd_lp_event_valid = bisection_tuned_valid_cens$sd_lp_event,
    sd_lp_cens_devel = bisection_tuned_devel_cens$sd_lp_cens,
    sd_lp_cens_valid = bisection_tuned_valid_cens$sd_lp_cens,
    target_censoring_prop = target_cens,
    achieved_censoring_prop_devel = bisection_tuned_devel_cens$achieved_censoring_prop,
    achieved_censoring_prop_valid = bisection_tuned_valid_cens$achieved_censoring_prop,
    rho_devel = rho_devel,
    rho_valid = rho_valid
  )
)

### Save the true calibration output using the full scenario ID.
saveRDS(
  output.true,
  paste0(
    "data/simulation_extended_true_calibration",
    "_p", as.numeric(crossing[row, "pred_p"]),
    "_corrd", as.numeric(crossing[row, "corr_devel"]),
    "_corrv", as.numeric(crossing[row, "corr_valid"]),
    "_model", as.numeric(crossing[row, "model"]),
    "_dgp_form", as.numeric(crossing[row, "dgp_form"]),
    "_target_ep", as.numeric(crossing[row, "target_ep"]),
    "_target_cens", as.numeric(crossing[row, "target_cens"]),
    "_censmult", as.numeric(crossing[row, "cens_multiplier"]),
    "_m", as.numeric(crossing[row, "m_valid"]),
    ".rds"
  )
)


### Save the calibration model, in order to calculate ICBI, CB50 and CB90 in simulation runs
saveRDS(calib.model.true,
        paste0("data/simulation_extended_true_calibration_model",
               "_p", as.numeric(crossing[row, "pred_p"]),
               "_corrd", as.numeric(crossing[row, "corr_devel"]),
               "_corrv", as.numeric(crossing[row, "corr_valid"]),
               "_model", as.numeric(crossing[row, "model"]),
               "_dgp_form", as.numeric(crossing[row, "dgp_form"]),
               "_target_ep", as.numeric(crossing[row, "target_ep"]),
               "_target_cens", as.numeric(crossing[row, "target_cens"]),
               "_censmult", as.numeric(crossing[row, "cens_multiplier"]),
               "_m", as.numeric(crossing[row, "m_valid"]),
               ".rds"))
print("FINISHED")

