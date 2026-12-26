# g_nbstc_simulate_10.R | Scenario 10 | Unequal trial end times
# Count-only NB G-computation (G-NB-STC)
# Each of the 100,000 target participants contributes one A1 and one C record.
# The two worlds share X. Each has unit exposure and its own simulated NB counts.
# The calibrated cutoff applies to comparator and oracle data. Synthetic E = 1.
#
# Run with Rscript g_nbstc_simulate_10.R (requires MASS).
# To load functions only, set options(jrestc.autorun = FALSE) before source().
# Defaults: 500 replicates, 500,000 per oracle world, 100,000 per synthetic world.
# Overrides: JRESTC_N_ITERATIONS, JRESTC_N_ORACLE, JRESTC_N_SYNTHETIC.
# Set JRESTC_OUTPUT_DIR to save RDS and CSV files under a separate g_nbstc_ prefix.

SCENARIO_ID <- 10L
if (!requireNamespace("MASS", quietly = TRUE)) stop("Please install MASS.")

# ------------------------------------------------------------------------------
# 1. Data-generating parameters
# ------------------------------------------------------------------------------

common_parameters <- list(
  beta0 = log(1.50),    # baseline recurrent-event rate per unit exposure
  betaX = 0.35,         # prognostic effect of X on recurrence
  betaAX = 0.6,         # treatment-by-X interaction for recurrence
  gammaX = 0.40,        # X effect on composite termination hazard
  gammaAX = 0.5,        # treatment-by-X interaction for termination
  lambdaD = 0.30,       # Weibull cumulative-hazard scale
  kappa = 1.20,         # Weibull shape
  theta = 3,            # variance of the shared frailty
  tau = NA_real_        # set below to the calibrated comparator eos_time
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
  n_synthetic = 100000L
)

# Scenario 10 uses a fixed comparator EOS time selected from its population
# distribution BEFORE any simulation replicate. It is not an empirical quantile
# of a realized trial. For gamma frailty with alpha=1, marginalizing xi gives
# S_D(t | A,X) = [1 + theta * lambdaD * t^kappa * exp(eta_D)]^(-1/theta).
# The target 25% is P(D > eos_time) in the randomized A2/C comparator mixture;
# the fractions in the two observed comparator arms may differ.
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
# With these scenario-10 parameters this is approximately 17.04830392.
eos_time <- calibrate_eos_time(administrative_fraction = 0.25)
common_parameters$eos_time <- eos_time
common_parameters$tau <- eos_time       # observed comparator and oracle cap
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
# 2. Marginal NB fit for the comparator report and oracle
# ------------------------------------------------------------------------------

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
# 3. Generate the original trials and keep only the comparator summaries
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

  # Condition on the same frailty that generated the observed exposure.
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
  # B. Simulate the A2-versus-C comparator trial and retain only:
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

# ------------------------------------------------------------------------------
# 4. Count-only NB G-computation in the comparator population
# ------------------------------------------------------------------------------

analyze_g_nbstc <- function(ipd, agd_log_irr_A2C,
                            agd_x_mean_observed, agd_x_sd_observed,
                            n_synthetic = trial_parameters$n_synthetic) {
  # A. Use the original index count regression with observed exposure as offset.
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

  # B. For one normal covariate the Gaussian copula reduces to a normal draw.
  # Both worlds use this same ordered X vector. Unit exposure makes log(E) zero.
  X_synthetic <- stats::rnorm(
    n_synthetic, mean = agd_x_mean_observed, sd = agd_x_sd_observed
  )
  world_A1 <- data.frame(A1 = 1L, X = X_synthetic, E = 1)
  world_C  <- data.frame(A1 = 0L, X = X_synthetic, E = 1)

  # C. Predict the mean under each treatment, then simulate counts separately.
  # The fitted NB size governs dispersion. No follow-up or frailty model is fit.
  mu_A1 <- stats::predict(fit, newdata = world_A1, type = "response")
  mu_C  <- stats::predict(fit, newdata = world_C,  type = "response")
  if (any(!is.finite(mu_A1) | mu_A1 <= 0 | !is.finite(mu_C) | mu_C <= 0)) {
    stop("Invalid predicted NB mean.")
  }
  world_A1$Y <- stats::rnbinom(n_synthetic, size = fit$theta, mu = mu_A1)
  world_C$Y  <- stats::rnbinom(n_synthetic, size = fit$theta, mu = mu_C)

  # D. With E = 1, a treatment-only NB model fits each arm's sample mean
  # exactly. Its log IRR has this closed form for the simulated counts.
  mean_A1 <- mean(world_A1$Y)
  mean_C  <- mean(world_C$Y)
  if (!is.finite(mean_A1) || !is.finite(mean_C) || mean_A1 <= 0 || mean_C <= 0) {
    stop("A synthetic arm has a nonpositive or nonfinite mean count.")
  }
  transported_log_irr_A1C <- log(mean_A1) - log(mean_C)
  lrr <- transported_log_irr_A1C - agd_log_irr_A2C

  list(
    lrr = unname(lrr), rr = unname(exp(lrr)),
    transported_log_irr_A1C = unname(transported_log_irr_A1C),
    agd_log_irr_A2C = agd_log_irr_A2C,
    primary_fit_converged = isTRUE(fit$converged),
    initialization_retry = isTRUE(attr(fit, "initialization_retry")),
    nb_size = fit$theta, coefficients = coefficients,
    n_synthetic_per_world = n_synthetic, n_synthetic_total = 2L * n_synthetic,
    synthetic_x_mean = mean(X_synthetic), synthetic_x_sd = stats::sd(X_synthetic),
    synthetic_mean_A1 = mean_A1, synthetic_mean_C = mean_C
  )
}

# ------------------------------------------------------------------------------
# 5. Original oracle under the comparator follow-up policy
# ------------------------------------------------------------------------------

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
# 6. Run one replicate and preserve warnings and failures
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
  rows <- data.frame(
    scenario = SCENARIO_ID, seed = seed, method = "G-NB-STC",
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

  # The trial generator resets the original seed on every iteration.
  # Synthetic draws here cannot affect the next trial pair or the oracle.
  outcome <- .capture_stage(function() analyze_g_nbstc(
    ipd = shared$ipd, agd_log_irr_A2C = shared$agd_log_irr_A2C,
    agd_x_mean_observed = shared$agd_x_mean_observed,
    agd_x_sd_observed = shared$agd_x_sd_observed,
    n_synthetic = n_synthetic
  ))
  messages <- c(prepared$warnings, outcome$warnings)
  rows$warnings <- paste(messages[nzchar(messages)], collapse = " | ")
  estimate <- outcome$value
  if (!is.null(estimate) && all(is.finite(c(estimate$lrr, estimate$rr)))) {
    rows$lrr <- estimate$lrr
    rows$rr <- estimate$rr
    rows$success <- TRUE
    rows$primary_fit_converged <- estimate$primary_fit_converged
  } else {
    rows$error <- if (!is.na(outcome$error)) outcome$error else "Non-finite method estimate."
  }
  list(results = rows, diagnostics = shared$diagnostics,
       method_details = list("G-NB-STC" = estimate))
}

# ------------------------------------------------------------------------------
# 7. Method-specific performance on the log IRR and IRR scales
# ------------------------------------------------------------------------------

.summarize_methods <- function(results, truth) {
  do.call(rbind, lapply("G-NB-STC", function(method_name) {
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
  # A four-method paired analysis requires the other methods' replicate records.
  # Leave paired summaries unavailable in this standalone run.
  paired_bias_summary <- NULL
  failure_summary <- bias_summary[bias_summary$scale == "log rate ratio",
    c("method", "n_success", "n_failure", "n_warning"), drop = FALSE]
  result <- list(
    scenario = SCENARIO_ID, simulation_results = simulation_results,
    true_effect = true_effect, bias_summary = bias_summary,
    paired_bias_summary = paired_bias_summary, n_complete_pairs = NA_integer_,
    failure_summary = failure_summary, simulation_diagnostics = diagnostic_rows,
    method_details = method_details,
    oracle_error = oracle$error, oracle_warnings = oracle$warnings,
    elapsed_minutes = as.numeric(difftime(Sys.time(), start_time, units = "mins")),
    settings = list(eos_calibration = eos_calibration,
                    n_iterations = n_iterations, n_oracle = n_oracle,
                    n_ipd = n_ipd, n_agd = n_agd, n_synthetic = n_synthetic,
                    n_synthetic_per_world = n_synthetic,
                    n_synthetic_total = 2L * n_synthetic,
                    synthetic_exposure = 1,
                    seed_base = seed_base, oracle_seed = oracle_seed,
                    rng_kind = RNGkind(), common_parameters = common_parameters,
                    A1_effects = A1_effects, A2_effects = A2_effects,
                    trial_parameters = trial_parameters),
    session_info = utils::sessionInfo()
  )
  if (verbose) {
    cat("\nMethod-specific performance (successful replicates for each method)\n")
    print(bias_summary, row.names = FALSE, digits = 6)
    if (nzchar(oracle$warnings)) cat("Oracle warnings:", oracle$warnings, "\n")
  }
  if (!is.null(output_dir) && nzchar(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    prefix <- file.path(output_dir, paste0("g_nbstc_scenario_", SCENARIO_ID))
    saveRDS(result, paste0(prefix, "_output.rds"))
    utils::write.csv(simulation_results, paste0(prefix, "_results.csv"), row.names = FALSE)
    utils::write.csv(bias_summary, paste0(prefix, "_summary.csv"), row.names = FALSE)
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
