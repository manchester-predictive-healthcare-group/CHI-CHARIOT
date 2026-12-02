## ---------------------------------------------------------------------------
##
## This program contains functions to solve the parameters of a Weibull proportional-hazards data-generating
## process (DGP) so that simulated survival data has:
##   - a specified number of predictors (p)
##   - specified *relative* effect sizes for those predictors
##   - a specified correlation among predictors: either a single scalar rho
##     (compound symmetry) or a full user-supplied p x p correlation matrix
##   - a target population Harrell's C-index (discrimination)
##   - a target cumulative event proportion by a chosen evaluation time t_eval
##   - (optionally) a covariate-dependent censoring mechanism with a target
##     correlation to the outcome and a target censoring prevalence (see
##     Section 7, add_censoring_mechanism())
##
## As well as functions to simulate the data based on these input parameters.
##
## Approach: nested bisection, extending the logic of Austin (2023, BMC Med
## Res Methodol 23:45) "The iterative bisection procedure..." to Cox models
## with a Weibull baseline hazard, using Bender, Augustin & Blettner's (2005,
## Stat Med 24:1713-1723) inversion formula to generate event times.
##
##   Outer parameter   sigma    - single scalar multiplying a fixed vector of
##                                 *relative* log-hazard-ratios (beta_rel).
##                                 Scaling this way preserves the relative
##                                 importance of predictors while changing
##                                 overall discrimination (Austin 2023, eq 3,
##                                 adapted here to the Cox/Weibull setting).
##   Inner parameter   lambda0  - Weibull scale parameter of the baseline
##                                 hazard, solved to hit the target event
##                                 proportion at t_eval for a *given* sigma.
##
## Two targets (C-index and event proportion) need to be matched at once,
## which Austin (2023, Discussion) notes requires some form of joint search
## when two characteristics both depend on the same parameters. Here this is
## done with a *nested* bisection rather than alternating between two
## separate bisections: the outer bisection searches over sigma, and for
## every candidate sigma it tried, the inner bisection immediately re-solves
## lambda0 (in closed form, from the Weibull survival function) so the event
## proportion is already on target before that sigma's C-index is evaluated.
## This keeps every candidate sigma on a level playing field and avoids
## degenerate candidates (e.g. sigma values that would leave far too few
## events to even compute a concordance).
## ---------------------------------------------------------------------------

suppressPackageStartupMessages(library(survival))

## -----------------------------------------------------------------------
## 1. Correlation-matrix builders + covariate simulation
##
##    You can specify predictor correlation in any of three ways, in order
##    of priority:
##      (a) corr_matrix   - supply your own full p x p correlation matrix
##      (b) rho           - a single scalar -> compound symmetry (equal
##                           pairwise correlation for every pair), as before
##      (c) neither        -> independent predictors (rho = 0)
##
##    Three small helpers are provided to *build* a corr_matrix for common
##    structures, so you don't have to type out a p x p matrix by hand:
##      make_compound_symmetry_corr(p, rho)   - equal correlation rho for
##                                               every pair (same as the
##                                               old 'rho' shortcut)
##      make_ar1_corr(p, rho)                 - AR(1): corr(X_i,X_j)=rho^|i-j|,
##                                               e.g. for predictors that are
##                                               naturally "ordered" (repeated
##                                               measures, adjacent time points)
##      make_block_corr(blocks)               - block-diagonal, for groups of
##                                               correlated predictors that are
##                                               independent of other groups
##                                               (e.g. a panel of correlated
##                                               lab tests, unrelated to a
##                                               panel of correlated symptom
##                                               scores)
##    Any matrix you build (or write out yourself) can be passed as
##    corr_matrix; it just needs to be symmetric, positive semi-definite,
##    with 1's on the diagonal.
## -----------------------------------------------------------------------

#' Compound-symmetry (equicorrelated) correlation matrix: every pair of
#' predictors has the same correlation rho.
make_compound_symmetry_corr <- function(p, rho) {
  stopifnot(rho > -1 / (p - 1), rho < 1)
  Sigma <- matrix(rho, p, p)
  diag(Sigma) <- 1
  Sigma
}

#' AR(1) correlation matrix: corr(X_i, X_j) = rho^|i-j|. Useful when
#' predictors have a natural ordering and correlation should decay with
#' "distance" (e.g. lagged/repeated measurements).
make_ar1_corr <- function(p, rho) {
  stopifnot(rho > -1, rho < 1)
  exponent <- abs(outer(seq_len(p), seq_len(p), "-"))
  rho ^ exponent
}

#' Block-diagonal correlation matrix built from a list of smaller
#' correlation matrices ("blocks"). Predictors within a block are
#' correlated as specified; predictors in different blocks are independent.
#' Each element of `blocks` must itself be a valid square correlation matrix
#' (e.g. built with make_compound_symmetry_corr() or make_ar1_corr()); their
#' dimensions sum to the total number of predictors p.
make_block_corr <- function(blocks) {
  dims <- vapply(blocks, nrow, integer(1))
  ### Allocate a matrix large enough for all correlation blocks.
  p <- sum(dims)
  Sigma <- diag(p)
  idx <- 0
  ### Insert each correlation block into the diagonal.
  for (B in blocks) {
    k <- nrow(B)
    Sigma[(idx + 1):(idx + k), (idx + 1):(idx + k)] <- B
    idx <- idx + k
  }
  Sigma
}

#' Check the dimensions, symmetry, diagonal and eigenvalues of the correlation matrix.
.validate_corr_matrix <- function(Sigma, p) {
  if (!is.matrix(Sigma) || nrow(Sigma) != p || ncol(Sigma) != p) {
    stop(sprintf("corr_matrix must be a %d x %d matrix (got %d x %d)",
                  p, p, nrow(Sigma), ncol(Sigma)))
  }
  if (!isTRUE(all.equal(Sigma, t(Sigma), tolerance = 1e-8))) {
    stop("corr_matrix must be symmetric")
  }
  if (any(abs(diag(Sigma) - 1) > 1e-6)) {
    stop("corr_matrix must have 1's on the diagonal (it's a correlation, not covariance, matrix)")
  }
  ev <- eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values
  if (any(ev < -1e-8)) {
    stop("corr_matrix is not positive semi-definite (has a negative eigenvalue) -- not a valid correlation matrix")
  }
  invisible(TRUE)
}

#' Resolve the user's correlation specification (corr_matrix and/or rho)
#' into a single p x p correlation matrix. Priority: corr_matrix > rho.
.resolve_corr_matrix <- function(p, rho = NULL, corr_matrix = NULL) {
  ### Validate and return the supplied matrix, ignoring rho.
  if (!is.null(corr_matrix)) {
    .validate_corr_matrix(corr_matrix, p)
    return(corr_matrix)
  }
  ### Default to zero correlation if rho is not specified.
  if (is.null(rho)) rho <- 0
  ### If no matrix was supplied, use rho as common pairwise correlation.
  make_compound_symmetry_corr(p, rho)
}

#' Simulate correlated standard-normal predictors using a Cholesky factor.
.simulate_covariates <- function(N, p, corr_matrix) {
  ### Find the upper-triangular factor such that t(Rchol) %*% Rchol equals corr_matrix.
  Rchol <- tryCatch(
    chol(corr_matrix),
    error = function(e) {
      ### Explain why a positive semi-definite matrix may fail here.
      stop("Could not Cholesky-decompose corr_matrix -- it must be (strictly) ",
           "positive definite, not just positive semi-definite. Original error: ",
           conditionMessage(e))
    }
  )                                     
  ### Draw independent standard-normal values for N individuals and p predictors.
  Z <- matrix(rnorm(N * p), nrow = N, ncol = p)
  ### Introduce the specified correlations while keeping each predictor standard normal.
  X <- Z %*% Rchol   
  ### Name the predictor columns
  colnames(X) <- paste0("x", seq_len(p))
  
  ### Return
  X
}

## -----------------------------------------------------------------------
## 2A. Transform simulated predictors into the format required by the DGM, including nonlinear and interaction terms.
##
##     Constructs the complete design matrix used by the event and censoring
##     mechanisms. The returned matrix contains:
##       - the original p simulated predictors
##       - centred quadratic terms, X_j^2 - 1, for selected predictors
##       - centred interaction terms, X_j * X_k - E(X_j * X_k), for selected
##         predictor pairs
##
##     Interaction centres are estimated from the large search population when
##     interaction_centres is NULL. The centres are stored as an attribute of
##     the returned matrix and reused when constructing development and
##     validation designs, ensuring that all samples use identical definitions.
## -----------------------------------------------------------------------

#' Construct the expanded design matrix for the event and censoring DGPs
#'
#' @param X                      numeric matrix containing the original
#'                               simulated predictors, with individuals in rows
#'                               and predictors in columns
#' @param nonlinear_predictors   integer vector identifying columns of X for
#'                               which centred quadratic terms should be added
#' @param interaction_pairs      two-column integer matrix identifying pairs of
#'                               columns of X for which centred product terms
#'                               should be added
#' @param interaction_centres    optional numeric vector containing one fixed
#'                               centre for each interaction term; if NULL, the
#'                               centres are estimated from X
#'
#' @return a numeric matrix containing the original predictors followed by the
#'   centred quadratic and interaction terms. The interaction centres are
#'   stored in the "interaction_centres" attribute.
.make_dgp_design <- function(X,
                             nonlinear_predictors = integer(0),
                             interaction_pairs = matrix(integer(0), ncol = 2),
                             interaction_centres = NULL) {
  
  ### Standardise the original predictors as a numeric matrix.
  X <- as.matrix(X)
  p_original <- ncol(X)
  
  ### Standardise and validate the requested nonlinear and interaction terms.
  nonlinear_predictors <- as.integer(nonlinear_predictors)
  interaction_pairs <- as.matrix(interaction_pairs)
  
  if (length(nonlinear_predictors) > 0L &&
      any(!nonlinear_predictors %in% seq_len(p_original))) {
    stop("nonlinear_predictors contains an invalid original-predictor index")
  }
  
  if (length(interaction_pairs) > 0L) {
    if (ncol(interaction_pairs) != 2L) {
      stop("interaction_pairs must have two columns")
    }
    
    storage.mode(interaction_pairs) <- "integer"
    
    if (any(!interaction_pairs %in% seq_len(p_original))) {
      stop("interaction_pairs contains an invalid original-predictor index")
    }
    
    if (any(interaction_pairs[, 1] == interaction_pairs[, 2])) {
      stop("An interaction cannot contain the same predictor twice")
    }
  }
  
  ### Create centred quadratic terms; E(X^2) = 1 for standard-normal X.
  # Create the terms
  nonlinear_terms <- if (length(nonlinear_predictors) == 0L) {
    NULL
  } else {
    vapply(
      nonlinear_predictors,
      function(j) X[, j]^2 - 1,
      numeric(nrow(X))
    )
  }
  
  # Assign their names
  if (!is.null(nonlinear_terms)) {
    nonlinear_terms <- as.matrix(nonlinear_terms)
    colnames(nonlinear_terms) <- paste0(
      "x",
      nonlinear_predictors,
      "_sq_c"
    )
  }
  
  ### Create centred product terms for the requested predictor interactions.
  if (length(interaction_pairs) == 0L) {
    interaction_terms <- NULL
    interaction_centres <- numeric(0)
  } else {
    ### Estimate interaction centres once using the large search population.
    if (is.null(interaction_centres)) {
      interaction_centres <- vapply(
        seq_len(nrow(interaction_pairs)),
        function(k) {
          mean(
            X[, interaction_pairs[k, 1]] *
              X[, interaction_pairs[k, 2]]
          )
        },
        numeric(1)
      )
    }
    
    if (length(interaction_centres) != nrow(interaction_pairs)) {
      stop("One centre is required for each interaction")
    }
    
    ### Apply the stored centres so all later samples use identical terms.
    interaction_terms <- vapply(
      seq_len(nrow(interaction_pairs)),
      function(k) {
        X[, interaction_pairs[k, 1]] *
          X[, interaction_pairs[k, 2]] -
          interaction_centres[k]
      },
      numeric(nrow(X))
    )
    
    # Assign names
    interaction_terms <- as.matrix(interaction_terms)
    colnames(interaction_terms) <- paste0(
      "x",
      interaction_pairs[, 1],
      "_x",
      interaction_pairs[, 2],
      "_c"
    )
  }
  
  ### Combine the original and derived terms into the complete DGP design.
  Z <- cbind(
    X,
    nonlinear_terms,
    interaction_terms
  )
  
  attr(Z, "interaction_centres") <- interaction_centres
  Z
}

## -----------------------------------------------------------------------
## 2B. Weibull/Cox event-time generator (Bender, Augustin & Blettner, 2005)
##
##    Baseline hazard: h0(t) = lambda0 * gamma_shape * t^(gamma_shape - 1)
##    h(t | X)         = h0(t) * exp(lp),   lp = sigma * X %*% beta_rel
##    Event time:       T = ( -log(U) / (lambda0 * exp(lp)) )^(1/gamma_shape)
## -----------------------------------------------------------------------

#' Function to simulate event times from a weibull distribution
.simulate_weibull_times <- function(lp, lambda0, gamma_shape, U = NULL) {
  n <- length(lp)
  if (is.null(U)) U <- runif(n)
  (-log(U) / (lambda0 * exp(lp)))^(1 / gamma_shape)
}

## -----------------------------------------------------------------------
## 3. Population-level event proportion by t_eval, given lambda0
##
##    P(T <= t_eval) = 1 - E[ exp(-lambda0 * t_eval^gamma_shape * exp(lp)) ]
##    (assumes administrative censoring at t_eval; no other censoring)
##    This is monotone increasing in lambda0, so it can be bisected directly
##    on the survival-function formula -- no need to simulate event times.
## -----------------------------------------------------------------------

#' Calculate the expected event proportion at the evaluation time for a given Weibull baseline hazard.
.weibull_cum_prob <- function(lambda0, lp, gamma_shape, t_eval) {
  1 - mean(exp(-lambda0 * t_eval^gamma_shape * exp(lp)))
}

#' Find the Weibull baseline hazard scale that achieves the target event proportion.
#' Uses bisection, repeatedly narrowing the interval containing the solution.
.bisect_weibull_scale <- function(lp, gamma_shape, t_eval, target_event_prop,
                             lower = 1e-8, upper = 10, tol = 1e-5, max_iter = 60) {
                             
  ### Calculate the difference between the achieved and target event proportions.
  f <- function(l0) .weibull_cum_prob(l0, lp, gamma_shape, t_eval) - target_event_prop
  ### Increase the upper bound until the achieved event proportion exceeds the target.
  it <- 0
  while (f(upper) < 0 && it < 50) { upper <- upper * 2; it <- it + 1 }
  ### Decrease the lower bound until the achieved event proportion falls below the target.
  it <- 0
  while (f(lower) > 0 && it < 50) { lower <- lower / 2; it <- it + 1 }
  ### Initialise the interval containing the solution.
  lo <- lower; hi <- upper
  ### Repeatedly halve the interval to find the required baseline hazard scale.
  for (i in seq_len(max_iter)) {
    mid <- (lo + hi) / 2
    fm <- f(mid)
    if (abs(fm) < tol) break
    if (fm < 0) lo <- mid else hi <- mid
  }
  ### Return the estimated baseline hazard scale.
  mid
}

## -----------------------------------------------------------------------
## 4. Population Harrell's C-index for a given sigma & lambda0
##    (uses the *true* linear predictor as the risk score, in a large
##    super-population, exactly as Austin (2023) uses N = 1e6 to remove
##    Monte-Carlo noise from the parameter-solving step)
## -----------------------------------------------------------------------

#' Function to calculate C-index
.population_c_index <- function(Z,
                                beta_rel,
                                sigma,
                                lambda0,
                                gamma_shape,
                                t_eval,
                                U) {
  
  ### Calculate the true event linear predictor for the candidate scale.
  lp <- as.numeric(
    sigma * (Z %*% beta_rel)
  )
  
  ### Generate latent event times using fixed uniforms for a stable search.
  time <- .simulate_weibull_times(
    lp,
    lambda0,
    gamma_shape,
    U = U
  )
  
  ### Apply administrative censoring at the evaluation time.
  status <- as.numeric(time <= t_eval)
  time_obs <- pmin(time, t_eval)
  
  ### Estimate population concordance using the true linear predictor.
  cc <- survival::concordance(
    Surv(time_obs, status) ~ lp,
    reverse = TRUE
  )
  
  as.numeric(cc$concordance)
}


#' For a candidate coefficient multiplier s, tune lambda0 to match the target event proportion by t_eval, 
#' then return lambda0 and the resulting C-index.
#'
#' NOTE: for a given sigma, lambda0 is *re-solved* so that the event
#' proportion at t_eval is approximately on target, before the
#' C-index is evaluated. This nests the event-proportion bisection inside
#' the C-index bisection, so every candidate sigma is compared on a level
#' playing field (same event proportion) -- this avoids the degenerate
#' case where a poorly-matched lambda0 leaves too few/no events to compute
#' a concordance for some candidate sigma values, and removes the need to
#' alternate the two bisections against each other.
.c_index_given_sigma <- function(s,
                                 Z,
                                 beta_rel,
                                 gamma_shape,
                                 t_eval,
                                 target_event_prop,
                                 U) {
  
  ### Calculate the linear predictor at the candidate coefficient scale.
  lp <- as.numeric(
    s * (Z %*% beta_rel)
  )
  
  ### Re-solve the baseline-hazard scale to retain the target event proportion.
  lambda0 <- .bisect_weibull_scale(
    lp,
    gamma_shape,
    t_eval,
    target_event_prop
  )
  
  ### Return output
  list(
    lambda0 = lambda0,
    c_index = .population_c_index(
      Z,
      beta_rel,
      s,
      lambda0,
      gamma_shape,
      t_eval,
      U
    )
  )
}

#' Find the effect multiplier that achieves the target concordance.
.bisect_sigma <- function(Z,
                          beta_rel,
                          gamma_shape,
                          t_eval,
                          target_c,
                          target_event_prop,
                          U,
                          lower = 1e-4,
                          upper = 3,
                          tol = 1e-3,
                          max_iter = 40) {
  
  ### Compare achieved concordance against the target.
  ### Define the difference between achieved and target concordance.
  f <- function(s) {
    .c_index_given_sigma(
      s,
      Z,
      beta_rel,
      gamma_shape,
      t_eval,
      target_event_prop,
      U
    )$c_index - target_c
  }
  
  ### Expand the upper search bound until it brackets the target.
  it <- 0
  
  while (f(upper) < 0 && it < 30) {
    upper <- upper * 1.5
    it <- it + 1
  }
  
  ### Expand the lower search bound until it brackets the target.
  it <- 0
  
  while (f(lower) > 0 && it < 30) {
    lower <- lower / 1.5
    it <- it + 1
  }
  
  ### Initialise the bisection interval and evaluate its midpoint.
  lo <- lower
  hi <- upper
  mid <- (lo + hi) / 2
  
  res <- .c_index_given_sigma(
    mid,
    Z,
    beta_rel,
    gamma_shape,
    t_eval,
    target_event_prop,
    U
  )
  
  ### Bisect until concordance is within tolerance or iterations are exhausted.
  for (i in seq_len(max_iter)) {
    ### Try the midpoint of the current coefficient-scale interval.
    mid <- (lo + hi) / 2
    
    ### Set the baseline hazard to match the target event proportion, then calculate concordance.
    res <- .c_index_given_sigma(
      mid,
      Z,
      beta_rel,
      gamma_shape,
      t_eval,
      target_event_prop,
      U
    )
    
    ### Calculate how far the achieved concordance is above or below the target.
    fm <- res$c_index - target_c
    
    ### Stop if concordance is close enough to the target.
    if (abs(fm) < tol) {
      break
    }
    
    ### If concordance is too low, raise the lower bound; otherwise lower the upper bound
    if (fm < 0) {
      lo <- mid
    } else {
      hi <- mid
    }
  }
  
  ### Return
  list(
    sigma = mid,
    lambda0 = res$lambda0,
    achieved_c = res$c_index
  )
}


## -----------------------------------------------------------------------
## 5. Main parameter-solving function (the iterative bisection procedure)
## -----------------------------------------------------------------------

#' Solve for Weibull-Cox DGP parameters that hit a target C-index and
#' event proportion, by bisection.
#'
#' @param p               number of predictors
#' @param beta_rel        numeric vector of containing relative coefficients;
#'                        only their relative magnitudes/signs matter -- they
#'                        are all rescaled by a single fitted sigma.
#'                        Default: log(2) for a "strong" first few predictors,
#'                        tapering off, if not supplied.
#' @param nonlinear_predictors integer vector specifying non-linear predictors
#' @param interaction_pairs matrix identifying pairs of predictors to have interaction terms
#' @param rho             common pairwise correlation between predictors
#'                        (compound symmetry); ignored if corr_matrix is
#'                        supplied. Use 0 (the default) for independent
#'                        predictors.
#' @param corr_matrix     optional p x p correlation matrix giving the full
#'                        correlation structure between predictors (symmetric,
#'                        positive definite, 1's on the diagonal). Overrides
#'                        rho if supplied. Build one by hand, or with the
#'                        helpers make_compound_symmetry_corr(p, rho),
#'                        make_ar1_corr(p, rho), or make_block_corr(blocks).
#' @param gamma_shape     Weibull shape parameter for the baseline hazard
#'                        (gamma_shape = 1 gives an exponential baseline hazard;
#'                        >1 increasing hazard, <1 decreasing hazard).
#' @param t_eval          evaluation time at which the target event
#'                        proportion should be achieved (administrative
#'                        censoring is applied at t_eval).
#' @param target_c        target population Harrell's C-index.
#' @param target_event_prop  target cumulative proportion of events by t_eval.
#' @param N_search        super-population size used only for solving the
#'                        parameters (large, to remove Monte-Carlo noise --
#'                        Austin 2023 used 1e6 for the analogous logistic/Cox
#'                        problems).
#' @param seed            RNG seed for the search super-population.
#'
#' @return a list with:
#'   beta          - solved coefficient vector (= sigma * beta_rel), ready
#'                   to plug into log(h(t|X)) = log(h0(t)) + Z %*% beta
#'   sigma         - the fitted scaling factor
#'   lambda0       - the fitted Weibull scale parameter
#'   gamma_shape   - the (fixed) Weibull shape parameter, echoed back
#'   achieved_c    - population C-index achieved with the returned parameters
#'   achieved_event_prop - population event proportion by t_eval achieved
#'   rho, corr_matrix, t_eval - echoed back for convenience (corr_matrix is
#'                   always the resolved full p x p matrix that was actually
#'                   used, whether you supplied rho or corr_matrix)
#'
#' @examples
#' dgp <- solve_weibull_cox_dgp_params(
#'   p = 20,
#'   beta_rel = c(rep(1, 5), rep(0.5, 5), rep(0.25, 10)),
#'   rho = 0.2,
#'   gamma_shape = 1.2,
#'   t_eval = 5,
#'   target_c = 0.75,
#'   target_event_prop = 0.40
#' )
solve_weibull_cox_dgp_params <- function(
    p,
    beta_rel = NULL,
    nonlinear_predictors = integer(0),
    interaction_pairs = matrix(integer(0), ncol = 2),
    rho = 0,
    corr_matrix = NULL,
    gamma_shape = 1,
    t_eval = 5,
    target_c = 0.75,
    target_event_prop = 0.40,
    N_search = 200000,
    seed = 1) {
  
  ### Validate the requested population targets.
  stopifnot(target_c > 0.5, target_c < 1)
  stopifnot(target_event_prop > 0, target_event_prop < 1)
  
  ### Count all linear, nonlinear and interaction terms in the event DGP.
  n_terms <-
    p +
    length(nonlinear_predictors) +
    nrow(as.matrix(interaction_pairs))
  
  if (is.null(beta_rel)) {
    beta_rel <- rep(1, n_terms)
  }
  
  stopifnot(length(beta_rel) == n_terms)
  
  ### Resolve the correlation matrix for the original simulated predictors.
  Sigma <- .resolve_corr_matrix(
    p,
    rho = rho,
    corr_matrix = corr_matrix
  )
  
  ### Simulate one fixed search population of the original predictors.
  set.seed(seed)
  
  X <- .simulate_covariates(
    N_search,
    p,
    Sigma
  )
  
  ### Expand the search population with the prespecified derived terms.
  Z <- .make_dgp_design(
    X = X,
    nonlinear_predictors = nonlinear_predictors,
    interaction_pairs = interaction_pairs
  )
  
  ### Retain the interaction centres for all subsequent simulated samples.
  interaction_centres <- attr(
    Z,
    "interaction_centres"
  )
  
  ### Fix the uniforms so the bisection objective is deterministic.
  U <- runif(N_search)
  
  ### Jointly solve the coefficient and baseline-hazard scales.
  fit <- .bisect_sigma(
    Z,
    beta_rel,
    gamma_shape,
    t_eval,
    target_c,
    target_event_prop,
    U
  )
  
  sigma <- fit$sigma
  lambda0 <- fit$lambda0
  
  ### Recalculate the final true linear predictor at the solved scale.
  lp_final <- as.numeric(
    sigma * (Z %*% beta_rel)
  )
  
  ### Calculate achieved event prop
  achieved_event_prop <- .weibull_cum_prob(
    lambda0,
    lp_final,
    gamma_shape,
    t_eval
  )
  
  ### Calculate achieved C-index
  achieved_c <- .population_c_index(
    Z,
    beta_rel,
    sigma,
    lambda0,
    gamma_shape,
    t_eval,
    U
  )
  
  ### Return list with relevant input parameters
  list(
    beta = sigma * beta_rel,
    beta_rel = beta_rel,
    sigma = sigma,
    lambda0 = lambda0,
    gamma_shape = gamma_shape,
    rho = rho,
    corr_matrix = Sigma,
    p_original = p,
    nonlinear_predictors = as.integer(nonlinear_predictors),
    interaction_pairs = as.matrix(interaction_pairs),
    interaction_centres = interaction_centres,
    Sigma_design = stats::cov(Z),
    design_names = colnames(Z),
    t_eval = t_eval,
    achieved_c = achieved_c,
    achieved_event_prop = achieved_event_prop,
    target_c = target_c,
    target_event_prop = target_event_prop
  )
}


## ------------------------------------------------------
## 6. Function to draw an sample from solved DGP params
## ------------------------------------------------------
#' Simulate a survival dataset from a solved Weibull-Cox DGP
#'
#' If `dgp` has been extended with a censoring mechanism (via
#' add_censoring_mechanism()), a latent censoring time is drawn for every
#' subject from that mechanism (using the *same* X draw as the outcome, so
#' any dependence between the two is induced only through shared predictors)
#' and the usual min(event, censoring, t_eval) logic is applied. If no
#' censoring mechanism has been added, this behaves exactly as before
#' (administrative censoring at t_eval only).
#'
#' @param n            sample size to simulate
#' @param dgp          the list returned by solve_weibull_cox_dgp_params(),
#'                     optionally extended by add_censoring_mechanism()
#' @param seed         optional RNG seed
#' @param keep_latent  if TRUE, also return the latent (pre-censoring) event
#'                     time, and the latent censoring time if a censoring
#'                     mechanism is present, for diagnostic purposes
#' @return a data.frame with columns x1..xp, time, status (and, if
#'   keep_latent = TRUE, time_event_true and possibly time_cens_true)
simulate_from_dgp_params <- function(n,
                                     dgp,
                                     seed = NULL,
                                     keep_latent = FALSE) {
  
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  ### Simulate only the original predictors using their specified correlation.
  p <- dgp$p_original
  
  ### Simulate predictors
  X <- .simulate_covariates(
    n,
    p,
    dgp$corr_matrix
  )
  
  ### Add nonlinear and interaction terms, reusing the stored interaction centres.
  Z <- .make_dgp_design(
    X = X,
    nonlinear_predictors = dgp$nonlinear_predictors,
    interaction_pairs = dgp$interaction_pairs,
    interaction_centres = dgp$interaction_centres
  )
  
  ### Check alignment and calculate the true event linear predictor.
  stopifnot(ncol(Z) == length(dgp$beta))
  
  lp_event <- as.numeric(
    Z %*% dgp$beta
  )
  
  ### Generate latent event times from the solved event DGP.
  time_event <- .simulate_weibull_times(
    lp_event,
    dgp$lambda0,
    dgp$gamma_shape
  )
  
  ### Generate latent censoring times when a censoring mechanism is present.
  has_censoring <- !is.null(dgp$beta_cens)
  
  ### Simulate censoring times only when censoring parameters are available.
  if (has_censoring) {
    ### Check that there is one censoring coefficient per design-matrix column.
    stopifnot(ncol(Z) == length(dgp$beta_cens))
    
    ### Calculate each individual's censoring linear predictor.
    lp_cens <- as.numeric(
      Z %*% dgp$beta_cens
    )
    
    ### Simulate latent censoring times from the Weibull censoring model.
    time_cens <- .simulate_weibull_times(
      lp_cens,
      dgp$lambda_cens,
      dgp$gamma_shape_cens
    )
  } else {
  ### Leave the censoring score missing when no censoring mechanism is specified.
    lp_cens <- rep(NA_real_, n)
    ### Use infinite censoring times so this mechanism cannot end follow-up.
    time_cens <- rep(Inf, n)
  }
  
  ### Take the earliest of event, censoring and administrative end times.
  time <- pmin(
    time_event,
    time_cens,
    dgp$t_eval
  )
  
  ### Record whether the event occurred before censoring or the evaluation time.
  status <- as.numeric(
    time_event <= pmin(time_cens, dgp$t_eval)
  )
  
  ### Identify censoring that occurs before the evaluation time.
  cens_indicator <- as.numeric(
    status == 0 & time_cens < dgp$t_eval
  )
  
  ### Combine original predictors, true scores and observed survival outcomes.
  df <- as.data.frame(X)
  df$true.lp <- lp_event
  df$true.lp.cens <- lp_cens
  df$time <- time
  df$status <- status
  df$cens_time <- time
  df$cens_indicator <- cens_indicator
  df$id <- seq_len(nrow(df))
  
  ### Optionally retain latent times for diagnostics.
  if (keep_latent) {
    df$time_event_true <- time_event
    
    if (has_censoring) {
      df$time_cens_true <- time_cens
    }
  }
  
  ### Return data
  df
  
}


## -----------------------------------------------------------------------
## 7. Covariate-dependent censoring mechanism
##
##
## The censoring mechanism uses the same covariate effects as the event
## mechanism, multiplied by cens_multiplier.
##
## For positive multipliers, the event and censoring linear predictors
## are perfectly correlated. The multiplier controls the strength of
## covariate effects on censoring, not their correlation.
##
## The baseline censoring hazard is tuned to achieve the specified
## latent censoring probability by the evaluation time.
## Adds a *second* Weibull hazard model for a latent "time until censoring",
## built from the same X and the same predictor correlation structure as the
## outcome model, so that:
##   - given X, the censoring time is generated independently of the event
##     time (drawn with its own fresh uniform random draw) -- there is no
##     residual/unmeasured dependence beyond what X induces
##   - any *marginal* (unconditional-on-X) dependence between event risk and
##     censoring risk comes entirely from both being functions of the same
##     shared predictors X
##
## -----------------------------------------------------------------------

#' Add a covariate-dependent censoring mechanism to a solved DGP
#' @param dgp                    the list returned by
#'                               solve_weibull_cox_dgp_params().
#' @param cens_multiplier        non-negative scalar multiplying the complete
#'                               outcome coefficient vector:
#'                               beta_cens = cens_multiplier * dgp$beta.
#'                               The same main effects, nonlinear terms and
#'                               interactions therefore drive both mechanisms.
#'                               No normalisation is applied.
#'                               0 gives covariate-independent censoring;
#'                               larger values strengthen the shared
#'                               covariate effects on censoring.
#'                               For positive values, the outcome and
#'                               censoring linear predictors have correlation
#'                               1, provided the outcome score varies.
#'                               The multiplier controls effect strength,
#'                               not score correlation.
#' @param target_censoring_prop  target marginal P(censoring time <= t_eval),
#'                               i.e. the proportion the censoring mechanism
#'                               would censor by t_eval in the absence of
#'                               competing events. Only the baseline
#'                               censoring hazard is tuned to this target.
#'                               The realised fraction of censored
#'                               observations can differ once event times
#'                               and administrative censoring are included.
#' @param gamma_shape_cens       positive Weibull shape parameter for the
#'                               censoring hazard, specified independently
#'                               of the outcome's shape parameter.
#' @param N_search               super-population size used to solve
#'                               lambda_cens and calculate the achieved
#'                               censoring proportion and score diagnostics.
#' @param seed                   RNG seed for the search super-population.
#'
#' @return `dgp`, with these elements added:
#'   \itemize{
#'     \item beta_cens: cens_multiplier times the outcome coefficients.
#'     \item lambda_cens: tuned baseline censoring hazard scale.
#'     \item gamma_shape_cens: censoring Weibull shape parameter.
#'     \item cens_multiplier: specified shared-effect multiplier.
#'     \item achieved_dep: empirical correlation between the outcome and
#'       censoring linear predictors in the search population. This is 1
#'       for positive multipliers when the outcome score varies, and NA
#'       when either score has zero variance.
#'     \item sd_lp_event: outcome linear-predictor standard deviation.
#'     \item sd_lp_cens: censoring linear-predictor standard deviation.
#'     \item target_censoring_prop: specified latent censoring probability
#'       by t_eval.
#'     \item achieved_censoring_prop: achieved latent censoring probability
#'       by t_eval in the search population.
#'   }
#'   All outcome-model elements of `dgp` are left unchanged.
add_shared_censoring_mechanism <- function(dgp, cens_multiplier,
                                          target_censoring_prop = 0.30,
                                          gamma_shape_cens = 1,
                                          N_search = 200000,
                                          seed = 1){

  ### Validate inputs
  stopifnot(length(cens_multiplier) == 1L,
            is.finite(cens_multiplier),
            cens_multiplier >= 0,
            target_censoring_prop > 0,
            target_censoring_prop < 1,
            gamma_shape_cens > 0)

  ### Scale shared effects without normalising their coefficient vector
  beta_cens <- cens_multiplier * dgp$beta

  ### Simulate a fixed population for baseline-hazard tuning
  set.seed(seed)
  X <- .simulate_covariates(N_search, dgp$p_original, dgp$corr_matrix)
  Z <- .make_dgp_design(X = X,
                        nonlinear_predictors = dgp$nonlinear_predictors,
                        interaction_pairs = dgp$interaction_pairs,
                        interaction_centres = dgp$interaction_centres)

  ### Calculate event and censoring scores
  lp_event <- as.numeric(Z %*% dgp$beta)
  lp_cens <- as.numeric(Z %*% beta_cens)

  ### Tune only the baseline censoring hazard
  lambda_cens <- .bisect_weibull_scale(lp_cens, gamma_shape_cens, dgp$t_eval, target_censoring_prop)
  achieved_censoring_prop <- .weibull_cum_prob(lambda_cens, lp_cens, gamma_shape_cens, dgp$t_eval)

  ### Record score diagnostics; correlation is undefined for constant censoring scores
  sd_event <- stats::sd(lp_event)
  sd_cens <- stats::sd(lp_cens)
  achieved_dep <- if (sd_event > 0 && sd_cens > 0) stats::cor(lp_event, lp_cens) else NA_real_

  ### Append censoring parameters without altering the event DGP
  dgp$beta_cens <- beta_cens
  dgp$lambda_cens <- lambda_cens
  dgp$gamma_shape_cens <- gamma_shape_cens
  dgp$cens_multiplier <- cens_multiplier
  dgp$achieved_dep <- achieved_dep
  dgp$sd_lp_event <- sd_event
  dgp$sd_lp_cens <- sd_cens
  dgp$target_censoring_prop <- target_censoring_prop
  dgp$achieved_censoring_prop <- achieved_censoring_prop

  ### Return
  return(dgp)
}