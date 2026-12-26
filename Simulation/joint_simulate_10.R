# joint_simulate_10.R | Scenario 10 | Version 2
# Uncapped index trial and a fixed comparator end-of-study time
#
# analyze_jre() draws M target covariates and uses the same vector for all A1 and
# all C. Each world generates its own exposures and counts, producing 2*M rows
# for the treatment-only NB fit with offset(log(E)).
# analyze_nb() fits Y ~ A1 * X + offset(log(E)) and evaluates beta_A + beta_AX*xbar_2.
# analyze_bucher() uses the observed index treatment-only NB-offset log IRR.
# Each method subtracts the same reported comparator A2-versus-C log IRR.
# Both synthetic worlds and all oracle worlds use the calibrated comparator EOS.
#
# Run all 500 replicates with Rscript joint_simulate_10.R (requires MASS and survival).
# To import the functions only, set options(jrestc.autorun = FALSE) before source().
# Configurable environment variables are JRESTC_N_ITERATIONS, JRESTC_N_ORACLE,
# JRESTC_N_SYNTHETIC (per world) and JRESTC_OUTPUT_DIR.
# Default M = 10000 per synthetic world, n_oracle = 500000 per oracle world.

SCENARIO_ID <- 10L

required_packages <- c("MASS", "survival")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop(
    "Install the required package(s) before running this script: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

# ------------------------------------------------------------------------------
# 1. Data-generating parameters
# ------------------------------------------------------------------------------

common_parameters <- list(
  beta0 = log(1.50),    # baseline recurrent-event rate per unit exposure
  betaX = 0.35,         # prognostic effect of X on recurrence
  betaAX = 0.6,        # treatment-by-X interaction for recurrence
  gammaX = 0.40,        # X effect on composite termination hazard
  gammaAX = 0.5,       # treatment-by-X interaction for termination
  lambdaD = 0.30,       # Weibull cumulative-hazard scale
  kappa = 1.20,         # Weibull shape
  theta = 3,         # variance of TRUE shared gamma frailty
  tau = NA_real_       # set below to the calibrated comparator eos_time
)

A1_effects <- list(
  betaA = log(0.72),    # conditional recurrent-event IRR at X = 0
  gammaA = log(0.85)    # conditional termination HR at X = 0
)

A2_effects <- list(
  betaA = log(0.82),
  gammaA = log(0.95)
)

trial_parameters <- list(
  n_ipd = 1600L,
  n_agd = 1800L,
  ipd_x_mean = 0.00,
  ipd_x_sd = 1.00,
  agd_x_mean = 1.5,
  agd_x_sd = 1.10,
  n_synthetic = 10000L
)

# Scenario 10 uses a fixed comparator EOS time selected from its population
# distribution BEFORE any simulation replicate. It is not an empirical quantile
# of a realized trial. For gamma frailty with alpha=1, marginalizing xi gives
# S_D(t | A,X) = [1 + theta * lambdaD * t^kappa * exp(eta_D)]^(-1/theta).
# The target 25% is P(D > eos_time) in the randomized A2/C comparator mixture;
# the fractions in its separate arms and in a synthetic A1/C trial may differ.
.eos_log1pexp <- function(x) {
  pmax(x, 0) + log1p(exp(-abs(x)))
}

population_administrative_fraction <- function(
    eos_time,
    common_par = common_parameters,
    A2_par = A2_effects,
    x_mean = trial_parameters$agd_x_mean,
    x_sd = trial_parameters$agd_x_sd,
    active_probability = 0.5,
    treatment = c("mixture", "C", "A2")) {
  treatment <- match.arg(treatment)
  stopifnot(length(eos_time) == 1L, is.finite(eos_time), eos_time > 0,
            common_par$theta > 0, common_par$lambdaD > 0,
            common_par$kappa > 0, x_sd > 0,
            active_probability >= 0, active_probability <= 1)
  survival_integrand <- function(z) {
    X <- x_mean + x_sd * z
    log_base <- log(common_par$theta) + log(common_par$lambdaD) +
      common_par$kappa * log(eos_time)
    survival_C <- exp(-.eos_log1pexp(
      log_base + common_par$gammaX * X
    ) / common_par$theta)
    survival_A2 <- exp(-.eos_log1pexp(
      log_base + A2_par$gammaA +
        (common_par$gammaX + common_par$gammaAX) * X
    ) / common_par$theta)
    survival <- switch(treatment,
      C = survival_C,
      A2 = survival_A2,
      mixture = (1 - active_probability) * survival_C +
        active_probability * survival_A2
    )
    survival * stats::dnorm(z)
  }
  ans <- stats::integrate(survival_integrand, lower = -Inf, upper = Inf,
                         rel.tol = 1e-10, abs.tol = 1e-11,
                         subdivisions = 500L, stop.on.error = TRUE)
  unname(ans$value)
}

calibrate_eos_time <- function(
    administrative_fraction = 0.25,
    common_par = common_parameters,
    A2_par = A2_effects,
    x_mean = trial_parameters$agd_x_mean,
    x_sd = trial_parameters$agd_x_sd,
    active_probability = 0.5) {
  stopifnot(administrative_fraction > 0, administrative_fraction < 1)
  objective <- function(log_time) {
    population_administrative_fraction(
      eos_time = exp(log_time), common_par = common_par, A2_par = A2_par,
      x_mean = x_mean, x_sd = x_sd,
      active_probability = active_probability
    ) - administrative_fraction
  }
  lower <- -20
  upper <- 20
  while (objective(lower) <= 0 && lower > -600) lower <- lower - 20
  while (objective(upper) >= 0 && upper < 600) upper <- upper + 20
  if (objective(lower) * objective(upper) >= 0) {
    stop("Could not bracket the population EOS calibration.", call. = FALSE)
  }
  exp(stats::uniroot(objective, lower = lower, upper = upper,
                    tol = 1e-10)$root)
}

# A prespecified population calculation, not a replicate-specific calibration.
# Under the Scenario 10 parameters, the calibrated EOS time is approximately 17.04830392.
eos_time <- calibrate_eos_time(administrative_fraction = 0.25)
common_parameters$eos_time <- eos_time
common_parameters$tau <- eos_time       # comparator, synthetic and oracle cap
common_parameters$tau_ipd <- Inf        # index has no administrative censoring

# Under the ideal gamma model with theta=3 and kappa=1.2, uncapped D has
# infinite population mean (the inherited machine-epsilon frailty floor is kept):
# E[D] contains E[xi^(-1/kappa)], finite only when 1/theta > 1/kappa.

eos_calibration <- list(
  eos_time = eos_time, tau_ipd = Inf, target_administrative_fraction = 0.25,
  expected_comparator_admin_fraction = population_administrative_fraction(eos_time),
  expected_control_admin_fraction = population_administrative_fraction(eos_time, treatment = "C"),
  expected_A2_admin_fraction = population_administrative_fraction(eos_time, treatment = "A2")
)

# ------------------------------------------------------------------------------
# 2. Internal utilities
# ------------------------------------------------------------------------------

.log_sum_exp3 <- function(a, b, c) {
  m <- pmax(a, b, c)
  m + log(exp(a - m) + exp(b - m) + exp(c - m))
}

.get_coef <- function(coef_vector, name, fallback = 0) {
  if (name %in% names(coef_vector) &&
      is.finite(coef_vector[[name]])) {
    return(unname(coef_vector[[name]]))
  }

  fallback
}

# Scenario-10-only numerical initialization retry. Very long uncapped index
# exposures can defeat glm.nb's default initial Poisson fit. Keep every default
# fit that succeeds; only on an ERROR retry the SAME NB likelihood and formula
# from deterministic, data-derived starts. Neither E nor Y is modified.
.fit_nb_with_initialization_retry <- function(formula, data, control) {
  original_error <- NULL
  fit <- tryCatch(
    MASS::glm.nb(formula = formula, data = data, control = control),
    error = function(e) {
      original_error <<- conditionMessage(e)
      NULL
    }
  )
  if (!is.null(fit)) {
    attr(fit, "initialization_retry") <- FALSE
    return(fit)
  }
  frame <- stats::model.frame(formula, data = data)
  response <- stats::model.response(frame)
  offset <- stats::model.offset(frame)
  if (is.null(offset)) offset <- rep(0, length(response))
  if (any(!is.finite(response)) || any(!is.finite(offset)) ||
      all(response == 0)) {
    stop("NB initialization failed with invalid or all-zero response data: ",
         original_error, call. = FALSE)
  }
  design <- stats::model.matrix(formula, data = data)
  initial <- stats::setNames(rep(0, ncol(design)), colnames(design))
  if (!"(Intercept)" %in% names(initial)) {
    stop("NB initialization retry requires an intercept: ", original_error,
         call. = FALSE)
  }
  initial[["(Intercept)"]] <- stats::median(log(response + 0.5) - offset)
  warning("Scenario 10 NB default initialization failed; retrying the same ",
          "likelihood from median log-rate starts and init.theta=1. Original: ",
          original_error, call. = FALSE)
  fit <- tryCatch(
    MASS::glm.nb(formula = formula, data = data, start = initial,
                 init.theta = 1, control = control),
    error = function(e) stop(
      "NB initialization retry failed: ", conditionMessage(e),
      "; original error: ", original_error, call. = FALSE)
  )
  attr(fit, "initialization_retry") <- TRUE
  fit
}

.safe_nb_log_irr <- function(data, treatment) {
  model_formula <- stats::as.formula(
    paste0("Y ~ ", treatment, " + offset(log(E))")
  )

  fit <- .fit_nb_with_initialization_retry(
    formula = model_formula,
    data = data,
    control = stats::glm.control(maxit = 200)
  )

  estimate <- unname(stats::coef(fit)[[treatment]])

  if (!is.finite(estimate)) {
    stop("The negative-binomial treatment coefficient is non-finite.",
         call. = FALSE)
  }

  estimate
}

# ------------------------------------------------------------------------------
# 3. Simulate one randomized trial from the joint data-generating model
# ------------------------------------------------------------------------------

simulate_joint_trial <- function(n,
                                 trt_name,
                                 x_mean,
                                 x_sd,
                                 beta0,
                                 betaA,
                                 betaX,
                                 betaAX,
                                 gammaA,
                                 gammaX,
                                 gammaAX,
                                 lambdaD,
                                 kappa,
                                 theta,
                                 tau) {
  stopifnot(
    n >= 2L,
    x_sd > 0,
    lambdaD > 0,
    kappa > 0,
    theta > 0,
    tau > 0
  )

  # Exact or near-exact 1:1 randomization.
  treatment <- rep(c(0L, 1L), length.out = n)
  treatment <- sample(treatment, size = n, replace = FALSE)

  X <- stats::rnorm(n, mean = x_mean, sd = x_sd)

  # Gamma frailty with mean 1 and variance theta.
  U <- pmax(
    stats::rgamma(
      n,
      shape = 1 / theta,
      rate = 1 / theta
    ),
    .Machine$double.eps
  )

  eta_N <-
    beta0 +
    betaA * treatment +
    betaX * X +
    betaAX * treatment * X

  eta_D <-
    gammaA * treatment +
    gammaX * X +
    gammaAX * treatment * X

  # Weibull PH inverse-CDF generation:
  # H_D(t | U, A, X) = U * lambdaD * t^kappa * exp(eta_D).
  terminal_uniform <- stats::runif(n)

  D <- (
    -log(terminal_uniform) /
      (U * lambdaD * exp(eta_D))
  )^(1 / kappa)

  E <- pmin(D, tau)
  delta <- as.integer(D <= tau)

  # Poisson conditional on the gamma frailty. Marginally, this has a
  # negative-binomial / Poisson-gamma interpretation.
  mu_Y <- U * E * exp(eta_N)
  Y <- stats::rpois(n, lambda = mu_Y)

  output <- data.frame(
    X = X,
    Y = Y,
    E = E,
    delta = delta,
    stringsAsFactors = FALSE
  )

  output[[trt_name]] <- treatment
  output <- output[, c(trt_name, "X", "Y", "E", "delta")]

  output
}

# ------------------------------------------------------------------------------
# 4. Closed-form joint gamma-frailty likelihood, alpha fixed at 1
# ------------------------------------------------------------------------------

joint_frailty_nll <- function(par,
                              data,
                              trt = "A1",
                              x = "X",
                              y = "Y",
                              exposure = "E",
                              delta = "delta") {
  # Parameter order:
  # beta0, betaA, betaX, betaAX,
  # gammaA, gammaX, gammaAX,
  # log(lambdaD), log(kappa), log(theta)

  beta0 <- par[[1L]]
  betaA <- par[[2L]]
  betaX <- par[[3L]]
  betaAX <- par[[4L]]

  gammaA <- par[[5L]]
  gammaX <- par[[6L]]
  gammaAX <- par[[7L]]

  lambdaD <- exp(par[[8L]])
  kappa <- exp(par[[9L]])
  theta <- exp(par[[10L]])
  k_theta <- 1 / theta

  A <- data[[trt]]
  X <- data[[x]]
  Y <- data[[y]]
  E <- pmax(data[[exposure]], .Machine$double.eps)
  Delta <- data[[delta]]

  eta_N <-
    beta0 +
    betaA * A +
    betaX * X +
    betaAX * A * X

  eta_D <-
    gammaA * A +
    gammaX * X +
    gammaAX * A * X

  log_R <- log(E) + eta_N
  log_Q <- log(lambdaD) + kappa * log(E) + eta_D

  log_g <-
    log(kappa) +
    log(lambdaD) +
    (kappa - 1) * log(E) +
    eta_D

  log_denominator <- .log_sum_exp3(
    rep(log(k_theta), length(E)),
    log_R,
    log_Q
  )

  log_likelihood_i <-
    Y * log_R -
    lgamma(Y + 1) +
    Delta * log_g +
    k_theta * log(k_theta) -
    lgamma(k_theta) +
    lgamma(k_theta + Y + Delta) -
    (k_theta + Y + Delta) * log_denominator

  if (any(!is.finite(log_likelihood_i))) {
    return(.Machine$double.xmax / 100)
  }

  -sum(log_likelihood_i)
}

# ------------------------------------------------------------------------------
# 5. Fit the joint frailty model to the A1-versus-C IPD trial
# ------------------------------------------------------------------------------

fit_joint_frailty <- function(data,
                              trt = "A1",
                              x = "X",
                              y = "Y",
                              exposure = "E",
                              delta = "delta") {
  required <- c(trt, x, y, exposure, delta)
  missing_variables <- setdiff(required, names(data))

  if (length(missing_variables) > 0L) {
    stop(
      "Missing variable(s): ",
      paste(missing_variables, collapse = ", "),
      call. = FALSE
    )
  }

  # Separate count and survival fits are used only to obtain starting values.
  nb_formula <- stats::as.formula(
    paste0(
      y, " ~ ", trt, " * ", x,
      " + offset(log(", exposure, "))"
    )
  )

  nb_start_fit <- try(
    MASS::glm.nb(
      formula = nb_formula,
      data = data,
      control = stats::glm.control(maxit = 100)
    ),
    silent = TRUE
  )

  if (!inherits(nb_start_fit, "try-error")) {
    b <- stats::coef(nb_start_fit)

    beta_start <- c(
      .get_coef(
        b,
        "(Intercept)",
        log((sum(data[[y]]) + 0.5) / sum(data[[exposure]]))
      ),
      .get_coef(b, trt, 0),
      .get_coef(b, x, 0),
      .get_coef(
        b,
        paste0(trt, ":", x),
        .get_coef(b, paste0(x, ":", trt), 0)
      )
    )

    theta_start <- if (
      is.finite(nb_start_fit$theta) &&
      nb_start_fit$theta > 0
    ) {
      1 / nb_start_fit$theta
    } else {
      0.5
    }
  } else {
    beta_start <- c(
      log((sum(data[[y]]) + 0.5) / sum(data[[exposure]])),
      0, 0, 0
    )
    theta_start <- 0.5
  }

  survival_formula <- stats::as.formula(
    paste0(
      "survival::Surv(", exposure, ", ", delta, ") ~ ",
      trt, " * ", x
    )
  )

  survival_start_fit <- try(
    survival::survreg(
      formula = survival_formula,
      data = data,
      dist = "weibull"
    ),
    silent = TRUE
  )

  if (!inherits(survival_start_fit, "try-error")) {
    a <- stats::coef(survival_start_fit)
    aft_scale <- survival_start_fit$scale

    kappa_start <- 1 / aft_scale
    lambda_start <- exp(
      -.get_coef(a, "(Intercept)", 0) / aft_scale
    )

    gamma_start <- c(
      -.get_coef(a, trt, 0) / aft_scale,
      -.get_coef(a, x, 0) / aft_scale,
      -.get_coef(
        a,
        paste0(trt, ":", x),
        .get_coef(a, paste0(x, ":", trt), 0)
      ) / aft_scale
    )
  } else {
    kappa_start <- 1
    lambda_start <- max(
      sum(data[[delta]]) / sum(data[[exposure]]),
      1e-4
    )
    gamma_start <- c(0, 0, 0)
  }

  initial_parameters <- c(
    beta_start,
    gamma_start,
    log(max(lambda_start, 1e-6)),
    log(max(kappa_start, 0.1)),
    log(max(theta_start, 0.02))
  )

  lower <- c(
    rep(-6, 7),
    -10,
    log(0.10),
    log(0.01)
  )

  upper <- c(
    rep(6, 7),
    4,
    log(10.0),
    log(20.0)
  )

  run_optimizer <- function(initial_values) {
    stats::optim(
      par = initial_values,
      fn = joint_frailty_nll,
      data = data,
      trt = trt,
      x = x,
      y = y,
      exposure = exposure,
      delta = delta,
      method = "L-BFGS-B",
      lower = lower,
      upper = upper,
      hessian = FALSE,
      control = list(
        maxit = 5000,
        factr = 1e7
      )
    )
  }

  optimization <- run_optimizer(initial_parameters)

  # A second, more neutral start is attempted if the first optimization fails.
  if (
    optimization$convergence != 0L ||
    !is.finite(optimization$value) ||
    any(!is.finite(optimization$par))
  ) {
    fallback_initial <- c(
      beta_start[[1L]],
      0, 0, 0,
      0, 0, 0,
      log(max(lambda_start, 1e-4)),
      log(1),
      log(0.5)
    )

    optimization <- run_optimizer(fallback_initial)
  }

  if (
    optimization$convergence != 0L ||
    !is.finite(optimization$value) ||
    any(!is.finite(optimization$par))
  ) {
    stop(
      "The joint frailty model failed to converge. Optimizer message: ",
      optimization$message,
      call. = FALSE
    )
  }

  coefficients <- c(
    beta0 = optimization$par[[1L]],
    betaA = optimization$par[[2L]],
    betaX = optimization$par[[3L]],
    betaAX = optimization$par[[4L]],
    gammaA = optimization$par[[5L]],
    gammaX = optimization$par[[6L]],
    gammaAX = optimization$par[[7L]],
    lambdaD = exp(optimization$par[[8L]]),
    kappa = exp(optimization$par[[9L]]),
    theta = exp(optimization$par[[10L]])
  )

  if (any(!is.finite(coefficients))) {
    stop("The fitted joint-model coefficients are non-finite.",
         call. = FALSE)
  }

  list(
    coefficients = coefficients,
    convergence = optimization$convergence,
    objective = optimization$value
  )
}

# ------------------------------------------------------------------------------
# 6. Jointly generate E and Y in a synthetic target population
# ------------------------------------------------------------------------------

simulate_from_joint_fit <- function(fit,
                                    treatment,
                                    X,
                                    tau) {
  coefficients <- fit$coefficients
  n <- length(X)

  if (length(treatment) != n) {
    stop("`treatment` and `X` must have the same length.",
         call. = FALSE)
  }

  frailty <- pmax(
    stats::rgamma(
      n,
      shape = 1 / coefficients[["theta"]],
      rate = 1 / coefficients[["theta"]]
    ),
    .Machine$double.eps
  )

  eta_N <-
    coefficients[["beta0"]] +
    coefficients[["betaA"]] * treatment +
    coefficients[["betaX"]] * X +
    coefficients[["betaAX"]] * treatment * X

  eta_D <-
    coefficients[["gammaA"]] * treatment +
    coefficients[["gammaX"]] * X +
    coefficients[["gammaAX"]] * treatment * X

  terminal_uniform <- stats::runif(n)

  D <- (
    -log(terminal_uniform) /
      (
        frailty *
        coefficients[["lambdaD"]] *
        exp(eta_D)
      )
  )^(1 / coefficients[["kappa"]])

  E <- pmin(D, tau)
  mu_Y <- frailty * E * exp(eta_N)
  Y <- stats::rpois(n, lambda = mu_Y)

  data.frame(
    treatment = treatment,
    X = X,
    Y = Y,
    E = E
  )
}

generate_trial_pair <- function(seed,
                          n_ipd = trial_parameters$n_ipd,
                          n_agd = trial_parameters$n_agd,
                          common_par = common_parameters,
                          A1_par = A1_effects,
                          A2_par = A2_effects,
                          ipd_x_mean = trial_parameters$ipd_x_mean,
                          ipd_x_sd = trial_parameters$ipd_x_sd,
                          agd_x_mean = trial_parameters$agd_x_mean,
                          agd_x_sd = trial_parameters$agd_x_sd) {
  set.seed(seed)

  # --------------------------------------------------------------------------
  # A. Simulate the A1-versus-C IPD trial.
  # --------------------------------------------------------------------------
  ipd <- simulate_joint_trial(
    n = n_ipd,
    trt_name = "A1",
    x_mean = ipd_x_mean,
    x_sd = ipd_x_sd,
    beta0 = common_par$beta0,
    betaA = A1_par$betaA,
    betaX = common_par$betaX,
    betaAX = common_par$betaAX,
    gammaA = A1_par$gammaA,
    gammaX = common_par$gammaX,
    gammaAX = common_par$gammaAX,
    lambdaD = common_par$lambdaD,
    kappa = common_par$kappa,
    theta = common_par$theta,
    tau = common_par$tau_ipd
  )

  # --------------------------------------------------------------------------
  # B. Simulate the A2-versus-C competitor trial and retain only:
  #    1. its treatment-only NB log IRR; and
  #    2. its published baseline summary statistics for X.
  # --------------------------------------------------------------------------
  agd_hidden <- simulate_joint_trial(
    n = n_agd,
    trt_name = "A2",
    x_mean = agd_x_mean,
    x_sd = agd_x_sd,
    beta0 = common_par$beta0,
    betaA = A2_par$betaA,
    betaX = common_par$betaX,
    betaAX = common_par$betaAX,
    gammaA = A2_par$gammaA,
    gammaX = common_par$gammaX,
    gammaAX = common_par$gammaAX,
    lambdaD = common_par$lambdaD,
    kappa = common_par$kappa,
    theta = common_par$theta,
    tau = common_par$tau
  )

  agd_log_irr_A2C <- .safe_nb_log_irr(
    data = agd_hidden,
    treatment = "A2"
  )

  agd_x_mean_observed <- mean(agd_hidden$X)
  agd_x_sd_observed <- stats::sd(agd_hidden$X)

  diagnostics <- list(
    ipd_x_mean = mean(ipd$X), agd_x_mean = mean(agd_hidden$X),
    ipd_mean_exposure = mean(ipd$E), agd_mean_exposure = mean(agd_hidden$E),
    ipd_admin_fraction = mean(ipd$delta == 0),
    agd_admin_fraction = mean(agd_hidden$delta == 0),
    ipd_admin_fraction_C = mean(ipd$delta[ipd$A1 == 0] == 0),
    ipd_admin_fraction_A1 = mean(ipd$delta[ipd$A1 == 1] == 0),
    agd_admin_fraction_C = mean(agd_hidden$delta[agd_hidden$A2 == 0] == 0),
    agd_admin_fraction_A2 = mean(agd_hidden$delta[agd_hidden$A2 == 1] == 0),
    ipd_max_exposure = max(ipd$E), agd_max_exposure = max(agd_hidden$E),
    ipd_median_exposure = stats::median(ipd$E),
    agd_median_exposure = stats::median(agd_hidden$E),
    tau_ipd = common_par$tau_ipd, eos_time = common_par$tau,
    ipd_zero_fraction = mean(ipd$Y == 0), agd_zero_fraction = mean(agd_hidden$Y == 0)
  )
  # No target participant-level records enter any transport estimator.
  rm(agd_hidden)
  list(ipd = ipd, agd_log_irr_A2C = agd_log_irr_A2C,
       agd_x_mean_observed = agd_x_mean_observed,
       agd_x_sd_observed = agd_x_sd_observed,
       diagnostics = diagnostics)
}

analyze_jre <- function(ipd, agd_log_irr_A2C, agd_x_mean_observed,
                        agd_x_sd_observed,
                        n_synthetic = trial_parameters$n_synthetic,
                        common_par = common_parameters) {
  # Fit the existing joint model
  joint_fit <- fit_joint_frailty(
    data = ipd, trt = "A1", x = "X", y = "Y",
    exposure = "E", delta = "delta"
  )

  # Draw ONE target covariate sample. Every sampled X appears in both worlds.
  # n_synthetic is the number of participants PER world (2*n_synthetic rows).
  X_synthetic <- stats::rnorm(
    n_synthetic, mean = agd_x_mean_observed, sd = agd_x_sd_observed
  )

  # Separate calls draw new frailties, termination times and counts in each
  # world; only the covariate vector is shared. There is no random allocation.
  world_A1 <- simulate_from_joint_fit(
    fit = joint_fit, treatment = rep(1L, n_synthetic),
    X = X_synthetic, tau = common_par$tau
  )
  world_C <- simulate_from_joint_fit(
    fit = joint_fit, treatment = rep(0L, n_synthetic),
    X = X_synthetic, tau = common_par$tau
  )
  synthetic <- rbind(world_A1, world_C)
  names(synthetic)[names(synthetic) == "treatment"] <- "A1"

  transported_log_irr_A1C <- .safe_nb_log_irr(synthetic, treatment = "A1")
  lrr <- transported_log_irr_A1C - agd_log_irr_A2C

  list(
    lrr = unname(lrr), rr = unname(exp(lrr)),
    transported_log_irr_A1C = unname(transported_log_irr_A1C),
    primary_fit_converged = identical(joint_fit$convergence, 0L),
    n_synthetic_per_world = n_synthetic,
    n_synthetic_total = nrow(synthetic),
    synthetic_x_mean = mean(X_synthetic),
    synthetic_x_sd = stats::sd(X_synthetic),
    joint_fit = joint_fit,
    synthetic_eos_time = common_par$tau,
    synthetic_max_exposure = max(synthetic$E),
    synthetic_admin_fraction = mean(synthetic$E >= common_par$tau),
    synthetic_A1_admin_fraction = mean(world_A1$E >= common_par$tau),
    synthetic_C_admin_fraction = mean(world_C$E >= common_par$tau)
  )
}

analyze_nb <- function(ipd, agd_log_irr_A2C, agd_x_mean_observed) {
  # Strict mean-substitution NB-STC: fit once, then evaluate the treatment
  # contrast at the comparator mean. No synthetic data or random draws.
  fit <- .fit_nb_with_initialization_retry(
    formula = Y ~ A1 * X + offset(log(E)),
    data = ipd, control = stats::glm.control(maxit = 200L)
  )
  if (!isTRUE(fit$converged)) {
    stop("The negative-binomial model failed to converge.", call. = FALSE)
  }
  if (!is.finite(fit$theta) || fit$theta <= 0) {
    stop("The fitted negative-binomial size parameter is invalid.", call. = FALSE)
  }
  coefficients <- stats::coef(fit)
  if (any(!is.finite(coefficients))) {
    stop("The fitted negative-binomial coefficients are non-finite.", call. = FALSE)
  }
  betaA <- unname(coefficients[["A1"]])
  betaAX <- unname(coefficients[["A1:X"]])
  transported_log_irr_A1C <- betaA + betaAX * agd_x_mean_observed
  lrr <- transported_log_irr_A1C - agd_log_irr_A2C
  list(
    lrr = unname(lrr), rr = unname(exp(lrr)),
    transported_log_irr_A1C = unname(transported_log_irr_A1C),
    target_x_mean = agd_x_mean_observed,
    primary_fit_converged = isTRUE(fit$converged),
    nb_size = fit$theta,
    coefficients = coefficients,
    initialization_retry = isTRUE(attr(fit, "initialization_retry"))
  )
}

analyze_bucher <- function(ipd, agd_log_irr_A2C) {
  lrr <- .safe_nb_log_irr(ipd, treatment = "A1") - agd_log_irr_A2C
  list(lrr = unname(lrr), rr = unname(exp(lrr)))
}

# Generate counterfactual outcomes for the oracle analysis using the comparator EOS horizon.
simulate_true_world <- function(treatment = c("C", "A1", "A2"),
                                X,
                                frailty,
                                terminal_uniform,
                                common_par = common_parameters,
                                A1_par = A1_effects,
                                A2_par = A2_effects) {
  treatment <- match.arg(treatment)

  if (treatment == "C") {
    active <- 0
    betaA <- 0
    gammaA <- 0
  } else if (treatment == "A1") {
    active <- 1
    betaA <- A1_par$betaA
    gammaA <- A1_par$gammaA
  } else {
    active <- 1
    betaA <- A2_par$betaA
    gammaA <- A2_par$gammaA
  }

  eta_N <-
    common_par$beta0 +
    common_par$betaX * X +
    active * (
      betaA +
      common_par$betaAX * X
    )

  eta_D <-
    common_par$gammaX * X +
    active * (
      gammaA +
      common_par$gammaAX * X
    )

  D <- (
    -log(terminal_uniform) /
      (
        frailty *
        common_par$lambdaD *
        exp(eta_D)
      )
  )^(1 / common_par$kappa)

  E <- pmin(D, common_par$tau)
  mu_Y <- frailty * E * exp(eta_N)
  Y <- stats::rpois(length(X), lambda = mu_Y)

  data.frame(
    Y = Y,
    E = E
  )
}

fit_oracle_nb_pair <- function(control_world, active_world) {
  oracle_data <- rbind(
    data.frame(
      trt = 0L,
      Y = control_world$Y,
      E = control_world$E
    ),
    data.frame(
      trt = 1L,
      Y = active_world$Y,
      E = active_world$E
    )
  )

  .safe_nb_log_irr(
    data = oracle_data,
    treatment = "trt"
  )
}

compute_true_effect <- function(n_oracle = 500000L,
                                seed = 9001L,
                                target_x_mean = trial_parameters$agd_x_mean,
                                target_x_sd = trial_parameters$agd_x_sd,
                                common_par = common_parameters,
                                A1_par = A1_effects,
                                A2_par = A2_effects) {
  set.seed(seed)

  X <- stats::rnorm(
    n_oracle,
    mean = target_x_mean,
    sd = target_x_sd
  )

  frailty <- pmax(
    stats::rgamma(
      n_oracle,
      shape = 1 / common_par$theta,
      rate = 1 / common_par$theta
    ),
    .Machine$double.eps
  )

  # Common random numbers reduce Monte Carlo noise across treatment worlds.
  terminal_uniform <- stats::runif(n_oracle)

  world_C <- simulate_true_world(
    treatment = "C",
    X = X,
    frailty = frailty,
    terminal_uniform = terminal_uniform,
    common_par = common_par,
    A1_par = A1_par,
    A2_par = A2_par
  )

  world_A1 <- simulate_true_world(
    treatment = "A1",
    X = X,
    frailty = frailty,
    terminal_uniform = terminal_uniform,
    common_par = common_par,
    A1_par = A1_par,
    A2_par = A2_par
  )

  world_A2 <- simulate_true_world(
    treatment = "A2",
    X = X,
    frailty = frailty,
    terminal_uniform = terminal_uniform,
    common_par = common_par,
    A1_par = A1_par,
    A2_par = A2_par
  )

  lrr_A1C <- fit_oracle_nb_pair(
    control_world = world_C,
    active_world = world_A1
  )

  lrr_A2C <- fit_oracle_nb_pair(
    control_world = world_C,
    active_world = world_A2
  )

  lrr <- lrr_A1C - lrr_A2C

  list(
    lrr = unname(lrr),
    rr = unname(exp(lrr)),
    lrr_A1C = unname(lrr_A1C),
    rr_A1C = unname(exp(lrr_A1C)),
    lrr_A2C = unname(lrr_A2C),
    rr_A2C = unname(exp(lrr_A2C)),
    n_oracle = n_oracle
  )
}

# ------------------------------------------------------------------------------
# Shared orchestration: warnings and failures are retained by method.
# ------------------------------------------------------------------------------

.capture_stage <- function(fun) {
  messages <- character()
  error_message <- NA_character_
  value <- tryCatch(
    withCallingHandlers(fun(), warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) {
      error_message <<- conditionMessage(e)
      NULL
    }
  )
  list(value = value, error = error_message,
       warnings = paste(unique(messages), collapse = " | "))
}

stc_simulator <- function(seed,
                          n_ipd = trial_parameters$n_ipd,
                          n_agd = trial_parameters$n_agd,
                          n_synthetic = trial_parameters$n_synthetic,
                          common_par = common_parameters,
                          A1_par = A1_effects,
                          A2_par = A2_effects,
                          ipd_x_mean = trial_parameters$ipd_x_mean,
                          ipd_x_sd = trial_parameters$ipd_x_sd,
                          agd_x_mean = trial_parameters$agd_x_mean,
                          agd_x_sd = trial_parameters$agd_x_sd) {
  methods <- c("JRE-STC", "NB-STC", "Bucher")
  rows <- data.frame(
    scenario = SCENARIO_ID, seed = seed, method = methods,
    lrr = NA_real_, rr = NA_real_, success = FALSE,
    primary_fit_converged = NA, error = NA_character_, warnings = "",
    stringsAsFactors = FALSE
  )
  prepared <- .capture_stage(function() generate_trial_pair(
    seed = seed, n_ipd = n_ipd, n_agd = n_agd,
    common_par = common_par, A1_par = A1_par, A2_par = A2_par,
    ipd_x_mean = ipd_x_mean, ipd_x_sd = ipd_x_sd,
    agd_x_mean = agd_x_mean, agd_x_sd = agd_x_sd
  ))
  if (is.null(prepared$value)) {
    rows$error <- paste("Shared data/comparator stage:", prepared$error)
    rows$warnings <- prepared$warnings
    return(list(results = rows, diagnostics = NULL, method_details = list()))
  }
  shared <- prepared$value

  # All methods use these same observed data and the same comparator effect.
  # Only JRE-STC draws synthetic data. NB-STC and Bucher are deterministic
  # given the observed inputs, so there are no per-method RNG rewinds.
  outcomes <- list(
    "JRE-STC" = .capture_stage(function() analyze_jre(
      ipd = shared$ipd, agd_log_irr_A2C = shared$agd_log_irr_A2C,
      agd_x_mean_observed = shared$agd_x_mean_observed,
      agd_x_sd_observed = shared$agd_x_sd_observed,
      n_synthetic = n_synthetic, common_par = common_par
    )),
    "NB-STC" = .capture_stage(function() analyze_nb(
      ipd = shared$ipd, agd_log_irr_A2C = shared$agd_log_irr_A2C,
      agd_x_mean_observed = shared$agd_x_mean_observed
    )),
    "Bucher" = .capture_stage(function() analyze_bucher(
      ipd = shared$ipd, agd_log_irr_A2C = shared$agd_log_irr_A2C
    ))
  )
  details <- vector("list", length(methods)); names(details) <- methods
  for (j in seq_along(methods)) {
    outcome <- outcomes[[j]]
    rows$warnings[[j]] <- paste(c(prepared$warnings, outcome$warnings)[
      nzchar(c(prepared$warnings, outcome$warnings))], collapse = " | ")
    if (!is.null(outcome$value) &&
        all(is.finite(c(outcome$value$lrr, outcome$value$rr)))) {
      rows$lrr[[j]] <- outcome$value$lrr
      rows$rr[[j]] <- outcome$value$rr
      rows$success[[j]] <- TRUE
      if (!is.null(outcome$value$primary_fit_converged))
        rows$primary_fit_converged[[j]] <- outcome$value$primary_fit_converged
      details[[j]] <- outcome$value
    } else {
      rows$error[[j]] <- if (!is.na(outcome$error)) outcome$error else
        "Non-finite method estimate."
    }
  }
  list(results = rows, diagnostics = shared$diagnostics, method_details = details)
}

.summarize_methods <- function(results, truth) {
  do.call(rbind, lapply(c("JRE-STC", "NB-STC", "Bucher"), function(method_name) {
    selected <- results[results$method == method_name, , drop = FALSE]
    good <- selected$success & is.finite(selected$lrr) & is.finite(selected$rr)
    n_success <- sum(good)
    do.call(rbind, lapply(c("lrr", "rr"), function(scale_name) {
      estimates <- selected[[scale_name]][good]
      target <- truth[[scale_name]]
      empirical_sd <- if (n_success > 1L) stats::sd(estimates) else NA_real_
      average <- if (n_success) mean(estimates) else NA_real_
      data.frame(
        method = method_name,
        scale = if (scale_name == "lrr") "log rate ratio" else "rate ratio",
        truth = target, mean_estimate = average, bias = average - target,
        empirical_sd = empirical_sd,
        rmse = if (n_success) sqrt(mean((estimates - target)^2)) else NA_real_,
        monte_carlo_se_of_mean = empirical_sd / sqrt(n_success),
        n_success = n_success, n_failure = nrow(selected) - n_success,
        n_warning = sum(nzchar(selected$warnings)), row.names = NULL
      )
    }))
  }))
}

run_simulation_study <- function(n_iterations = 500L,
                                 n_oracle = 500000L,
                                 seed_base = 2026072300L,
                                 oracle_seed = 9001L,
                                 n_synthetic = trial_parameters$n_synthetic,
                                 n_ipd = trial_parameters$n_ipd,
                                 n_agd = trial_parameters$n_agd,
                                 verbose = TRUE,
                                 output_dir = NULL) {
  stopifnot(n_iterations >= 1L, n_oracle >= 2L, n_synthetic >= 2L)
  start_time <- Sys.time()
  if (verbose) {
    cat("Scenario 10 horizons: index = Inf; comparator eos_time = ",
        format(eos_time, digits = 10),
        "; population administrative fraction = 0.25\n", sep = "")
  }
  result_rows <- vector("list", n_iterations)
  diagnostic_rows <- vector("list", n_iterations)
  method_details <- vector("list", n_iterations)
  for (iteration in seq_len(n_iterations)) {
    out <- stc_simulator(seed = seed_base + iteration,
                         n_ipd = n_ipd, n_agd = n_agd,
                         n_synthetic = n_synthetic)
    out$results$iteration <- iteration
    result_rows[[iteration]] <- out$results
    diagnostic_rows[iteration] <- list(out$diagnostics)
    method_details[[iteration]] <- out$method_details
    if (verbose && (iteration == 1L || iteration %% 10L == 0L ||
                    iteration == n_iterations))
      cat("Scenario ", SCENARIO_ID, ": completed ", iteration, "/",
          n_iterations, " replicates\n", sep = "")
  }
  simulation_results <- do.call(rbind, result_rows)
  rownames(simulation_results) <- NULL
  if (verbose) cat("Computing large-population oracle NB-projection truth...\n")
  oracle <- .capture_stage(function() compute_true_effect(
    n_oracle = n_oracle, seed = oracle_seed
  ))
  true_effect <- oracle$value
  if (is.null(true_effect)) {
    true_effect <- list(lrr = NA_real_, rr = NA_real_, n_oracle = n_oracle)
    warning("Oracle failed: ", oracle$error, ". Estimates remain in output.")
  }
  bias_summary <- .summarize_methods(simulation_results, true_effect)
  paired_ids <- which(vapply(result_rows, function(d) all(d$success), logical(1)))
  paired_results <- simulation_results[
    simulation_results$iteration %in% paired_ids, , drop = FALSE]
  paired_bias_summary <- .summarize_methods(paired_results, true_effect)
  failure_summary <- bias_summary[bias_summary$scale == "log rate ratio",
    c("method", "n_success", "n_failure", "n_warning"), drop = FALSE]
  result <- list(
    scenario = SCENARIO_ID, simulation_results = simulation_results,
    true_effect = true_effect, bias_summary = bias_summary,
    paired_bias_summary = paired_bias_summary, n_complete_pairs = length(paired_ids),
    failure_summary = failure_summary, simulation_diagnostics = diagnostic_rows,
    method_details = method_details,
    oracle_error = oracle$error, oracle_warnings = oracle$warnings,
    elapsed_minutes = as.numeric(difftime(Sys.time(), start_time, units = "mins")),
    settings = list(eos_calibration = eos_calibration,
                    n_iterations = n_iterations, n_oracle = n_oracle,
                    n_ipd = n_ipd, n_agd = n_agd, n_synthetic = n_synthetic,
                    n_synthetic_per_world = n_synthetic,
                    n_synthetic_total = 2L * n_synthetic,
                    seed_base = seed_base, oracle_seed = oracle_seed,
                    rng_kind = RNGkind(), common_parameters = common_parameters,
                    A1_effects = A1_effects, A2_effects = A2_effects,
                    trial_parameters = trial_parameters),
    session_info = utils::sessionInfo()
  )
  if (verbose) {
    cat("\nMethod-specific performance (successful replicates for each method)\n")
    print(bias_summary, row.names = FALSE, digits = 6)
    cat("\nReplicates successful for all three methods:", length(paired_ids), "\n")
    print(paired_bias_summary, row.names = FALSE, digits = 6)
    if (nzchar(oracle$warnings)) cat("Oracle warnings:", oracle$warnings, "\n")
  }
  if (!is.null(output_dir) && nzchar(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    prefix <- file.path(output_dir, paste0("scenario_", SCENARIO_ID))
    saveRDS(result, paste0(prefix, "_output.rds"))
    utils::write.csv(simulation_results, paste0(prefix, "_results.csv"), row.names = FALSE)
    utils::write.csv(bias_summary, paste0(prefix, "_summary.csv"), row.names = FALSE)
    utils::write.csv(paired_bias_summary, paste0(prefix, "_paired_summary.csv"), row.names = FALSE)
  }
  result
}

.env_positive_integer <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value)) return(default)
  answer <- suppressWarnings(as.integer(value))
  if (is.na(answer) || answer < 1L) stop(name, " must be a positive integer.")
  answer
}

if (isTRUE(getOption("jrestc.autorun", TRUE))) {
  simulation_output <- run_simulation_study(
    n_iterations = .env_positive_integer("JRESTC_N_ITERATIONS", 500L),
    n_oracle = .env_positive_integer("JRESTC_N_ORACLE", 500000L),
    n_synthetic = .env_positive_integer("JRESTC_N_SYNTHETIC", trial_parameters$n_synthetic),
    output_dir = Sys.getenv("JRESTC_OUTPUT_DIR", unset = "")
  )
  simulation_results <- simulation_output$simulation_results
  true_effect <- simulation_output$true_effect
  bias_summary <- simulation_output$bias_summary
  paired_bias_summary <- simulation_output$paired_bias_summary
  simulation_diagnostics <- simulation_output$simulation_diagnostics
}
