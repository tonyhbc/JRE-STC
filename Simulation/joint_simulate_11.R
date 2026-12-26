# joint_simulate_11.R | Scenario 11 | Version 2
# Negative frailty loading with alpha estimated from the index trial
#
# analyze_jre() draws M target covariates and uses the same vector for all A1 and
# all C. Each world generates its own exposures and counts, producing 2*M rows
# for the treatment-only NB fit with offset(log(E)).
# analyze_nb() fits Y ~ A1 * X + offset(log(E)) and evaluates beta_A + beta_AX*xbar_2.
# analyze_bucher() uses the observed index treatment-only NB-offset log IRR.
# Each method subtracts the same reported comparator A2-versus-C log IRR.
# Natural termination uses xi^(-1) in the generator and xi^(fitted alpha) in transport.
#
# Run all 500 replicates with Rscript joint_simulate_11.R (requires MASS and survival).
# To import the functions only, set options(jrestc.autorun = FALSE) before source().
# Configurable environment variables are JRESTC_N_ITERATIONS, JRESTC_N_ORACLE,
# JRESTC_N_SYNTHETIC (per world) and JRESTC_OUTPUT_DIR.
# Default M = 10000 per synthetic world, n_oracle = 500000 per oracle world.

SCENARIO_ID <- 11L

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
  alpha = -1,          # TRUE frailty loading in termination hazard
  tau = 5.00            # administrative study horizon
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
  n_ipd = 300L,
  n_agd = 400L,
  ipd_x_mean = 0.00,
  ipd_x_sd = 1.00,
  agd_x_mean = 1.5,
  agd_x_sd = 1.10,
  n_synthetic = 10000L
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

.safe_nb_log_irr <- function(data, treatment) {
  model_formula <- stats::as.formula(
    paste0("Y ~ ", treatment, " + offset(log(E))")
  )

  fit <- MASS::glm.nb(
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
                                 tau,
                                 alpha = common_parameters$alpha) {
  stopifnot(
    n >= 2L,
    x_sd > 0,
    lambdaD > 0,
    kappa > 0,
    theta > 0,
    tau > 0,
    is.finite(alpha)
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
  # H_D(t | U, A, X) = U^alpha * lambdaD * t^kappa * exp(eta_D).
  terminal_uniform <- stats::runif(n)

  D <- (
    -log(terminal_uniform) /
      (U^alpha * lambdaD * exp(eta_D))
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

# Scenario 11: numerical likelihood for a freely estimated powered gamma frailty.
# Internal lambdaD convention is preserved: lambdaD = lambda_E0^kappa.
# alpha is a common regression parameter; it is NOT a participant random effect.
alpha_control <- list(
  estimate_alpha = TRUE,
  fixed_alpha = -1,
  alpha_start = 0,
  alpha_bounds = c(-3, 3),
  rel_tol = 1e-8,
  abs_tol = 1e-10,
  subdivisions = 500L,
  maxit = 1500L,
  factr = 1e5,
  pgtol = 1e-5
)

# I = integral_0^Inf u^(nu-1) exp(-b*u-c*u^alpha) du.
# t=log(u) includes the Jacobian: q(t)=nu*t-b*exp(t)-c*exp(alpha*t).
# q''(t)<0. Integrating in standardized coordinates around its unique mode
# avoids missing a narrow peak, underflow, and a singularity at u=0.
# Negative nu is valid when alpha<0 and c>0.
.powered_integral_one <- function(nu, b, c, alpha, moments = FALSE,
                                  control = alpha_control) {
  if (!all(is.finite(c(nu, b, c, alpha))) || b <= 0 || c <= 0 ||
      (alpha >= 0 && nu <= 0)) {
    stop("Invalid powered-frailty integral arguments.", call. = FALSE)
  }
  qprime <- function(t) {
    nu - exp(pmin(log(b) + t, 700)) -
      alpha * exp(pmin(log(c) + alpha * t, 700))
  }
  if (alpha == 0) {
    mode <- log(nu) - log(b)
  } else {
    lo <- -8
    hi <- 8
    while (qprime(lo) <= 0 && lo > -4096) lo <- 2 * lo
    while (qprime(hi) >= 0 && hi < 4096) hi <- 2 * hi
    if (qprime(lo) <= 0 || qprime(hi) >= 0) {
      stop("Cannot bracket log-frailty integral mode.", call. = FALSE)
    }
    mode <- stats::uniroot(qprime, c(lo, hi), tol = 1e-11)$root
  }
  B <- exp(log(b) + mode)
  C <- exp(log(c) + alpha * mode)
  curvature <- B + alpha^2 * C
  width <- 1 / sqrt(curvature)
  if (!is.finite(width) || width <= 0) {
    stop("Invalid curvature of the log-frailty integral.", call. = FALSE)
  }
  # At the mode nu=B+alpha*C. This form avoids cancellation near the peak.
  kernel <- function(z, power = 0, log_moment = FALSE) {
    ans <- numeric(length(z))
    keep <- is.finite(z)
    d <- width * z[keep]
    phi <- function(v) v - expm1(v)
    log_value <- B * phi(d) + C * phi(alpha * d) + power * d
    finite <- is.finite(log_value)
    vals <- numeric(length(d))
    vals[finite] <- exp(log_value[finite])
    if (log_moment) vals[finite] <- vals[finite] * d[finite]
    if (any(!is.finite(vals))) {
      stop("Non-finite scaled integrand.", call. = FALSE)
    }
    ans[keep] <- vals
    ans
  }
  integrate_both <- function(power = 0, log_moment = FALSE) {
    f <- function(z) kernel(z, power, log_moment)
    left <- stats::integrate(f, -Inf, 0,
      rel.tol = control$rel_tol, abs.tol = control$abs_tol,
      subdivisions = control$subdivisions, stop.on.error = FALSE)
    right <- stats::integrate(f, 0, Inf,
      rel.tol = control$rel_tol, abs.tol = control$abs_tol,
      subdivisions = control$subdivisions, stop.on.error = FALSE)
    if (left$message != "OK" || right$message != "OK" ||
        !is.finite(left$value + right$value)) {
      stop(paste("Numerical frailty integration failed:",
                 left$message, "/", right$message), call. = FALSE)
    }
    c(value = left$value + right$value,
      error = left$abs.error + right$abs.error)
  }
  I0 <- integrate_both()
  if (I0[["value"]] <= 0) {
    stop("The scaled frailty integral is not positive.", call. = FALSE)
  }
  out <- c(log_integral = nu * mode - B - C + log(width) + log(I0[["value"]]),
           relative_error = I0[["error"]] / I0[["value"]])
  if (moments) {
    I1 <- integrate_both(power = 1)[["value"]]
    Ia <- if (alpha == 0) I0[["value"]] else integrate_both(power = alpha)[["value"]]
    Iz <- integrate_both(log_moment = TRUE)[["value"]]
    Iaz <- if (alpha == 0) Iz else integrate_both(power = alpha, log_moment = TRUE)[["value"]]
    EU <- exp(mode) * I1 / I0[["value"]]
    EUa <- exp(alpha * mode) * Ia / I0[["value"]]
    ElogU <- mode + Iz / I0[["value"]]
    EUalogU <- exp(alpha * mode) * (mode * Ia + Iaz) / I0[["value"]]
    out <- c(out, EU = EU, EUa = EUa, ElogU = ElogU, EUalogU = EUalogU)
    if (any(!is.finite(out))) stop("Non-finite posterior frailty moments.", call. = FALSE)
  }
  out
}

.powered_nll_gradient <- function(par, data, trt = "A1", x = "X", y = "Y",
                                  exposure = "E", delta = "delta",
                                  estimate_alpha = alpha_control$estimate_alpha,
                                  fixed_alpha = alpha_control$fixed_alpha,
                                  gradient = TRUE, control = alpha_control) {
  alpha <- if (estimate_alpha) par[[11L]] else fixed_alpha
  kappa <- exp(par[[9L]])
  k <- exp(-par[[10L]])
  A <- data[[trt]]
  X <- data[[x]]
  Y <- data[[y]]
  E <- pmax(data[[exposure]], .Machine$double.eps)
  Delta <- data[[delta]]
  design_R <- cbind(1, A, X, A * X)
  design_D <- cbind(A, X, A * X)
  logE <- log(E)
  logR <- logE + as.vector(design_R %*% par[1:4])
  etaD <- as.vector(design_D %*% par[5:7])
  logQ <- par[[8L]] + kappa * logE + etaD
  logg <- par[[9L]] + par[[8L]] + (kappa - 1) * logE + etaD
  R <- exp(logR)
  Q <- exp(logQ)
  if (any(!is.finite(c(R, Q))) || any(Q <= 0)) {
    stop("Invalid rate or exposure hazard during powered-frailty fit.", call. = FALSE)
  }
  vals <- vapply(seq_along(Y), function(i) {
    .powered_integral_one(k + Y[[i]] + alpha * Delta[[i]], k + R[[i]], Q[[i]],
                         alpha, moments = gradient, control = control)
  }, numeric(if (gradient) 6L else 2L))
  logLi <- Y * logR - lgamma(Y + 1) + Delta * logg + k * log(k) - lgamma(k) +
    vals["log_integral", ]
  if (any(!is.finite(logLi))) stop("Non-finite powered-frailty likelihood.", call. = FALSE)
  result <- list(value = -sum(logLi),
                 max_relative_error = max(vals["relative_error", ]))
  if (gradient) {
    EU <- vals["EU", ]
    EUa <- vals["EUa", ]
    ElogU <- vals["ElogU", ]
    EUalogU <- vals["EUalogU", ]
    score_R <- Y - R * EU
    score_D <- Delta - Q * EUa
    score <- c(
      as.vector(crossprod(design_R, score_R)),
      as.vector(crossprod(design_D, score_D)),
      sum(score_D),
      sum(Delta + kappa * logE * score_D),
      sum(-k * (log(k) + 1 - digamma(k) + ElogU - EU))
    )
    if (estimate_alpha) score <- c(score, sum(Delta * ElogU - Q * EUalogU))
    result$gradient <- -score
  }
  result
}

joint_frailty_nll <- function(par, data, trt = "A1", x = "X", y = "Y",
                              exposure = "E", delta = "delta",
                              alpha = if (length(par) == 11L) par[[11L]] else -1) {
  .powered_nll_gradient(par, data, trt, x, y, exposure, delta,
                        estimate_alpha = length(par) == 11L,
                        fixed_alpha = alpha, gradient = FALSE)$value
}

# Preserve separate NB/Weibull starting values; optimize the general likelihood
# with its analytic score. Posterior moments in that score are also evaluated
# by numerical integration. Repeated optim fn/gr calls reuse one evaluation.
fit_joint_frailty <- function(data, trt = "A1", x = "X", y = "Y",
                              exposure = "E", delta = "delta",
                              control = alpha_control) {
  required <- c(trt, x, y, exposure, delta)
  if (length(setdiff(required, names(data)))) stop("Missing required model variable.")
  nb_formula <- stats::as.formula(paste0(y, " ~ ", trt, " * ", x,
                                        " + offset(log(", exposure, "))"))
  nb_start <- try(suppressWarnings(MASS::glm.nb(nb_formula, data = data,
                      control = stats::glm.control(maxit = 100))), silent = TRUE)
  if (!inherits(nb_start, "try-error")) {
    b <- stats::coef(nb_start)
    beta_start <- c(.get_coef(b, "(Intercept)", 0), .get_coef(b, trt),
      .get_coef(b, x), .get_coef(b, paste0(trt, ":", x),
                                .get_coef(b, paste0(x, ":", trt))))
    theta_start <- if (is.finite(nb_start$theta) && nb_start$theta > 0) 1 / nb_start$theta else .5
  } else {
    beta_start <- c(log((sum(data[[y]]) + .5) / sum(data[[exposure]])), 0, 0, 0)
    theta_start <- .5
  }
  sf <- stats::as.formula(paste0("survival::Surv(", exposure, ", ", delta,
                                ") ~ ", trt, " * ", x))
  surv_start <- try(survival::survreg(sf, data = data, dist = "weibull"), silent = TRUE)
  if (!inherits(surv_start, "try-error")) {
    a <- stats::coef(surv_start)
    scale <- surv_start$scale
    kappa_start <- 1 / scale
    lambda_start <- exp(-.get_coef(a, "(Intercept)") / scale)
    gamma_start <- -c(.get_coef(a, trt), .get_coef(a, x),
      .get_coef(a, paste0(trt, ":", x), .get_coef(a, paste0(x, ":", trt)))) / scale
  } else {
    kappa_start <- 1
    lambda_start <- max(sum(data[[delta]]) / sum(data[[exposure]]), 1e-4)
    gamma_start <- c(0, 0, 0)
  }
  initial <- c(beta_start, gamma_start, log(max(lambda_start, 1e-6)),
               log(max(kappa_start, .1)), log(max(theta_start, .02)))
  lower <- c(rep(-6, 7), -10, log(.10), log(.01))
  upper <- c(rep(6, 7), 4, log(10), log(20))
  if (control$estimate_alpha) {
    initial <- c(initial, control$alpha_start)
    lower <- c(lower, control$alpha_bounds[[1L]])
    upper <- c(upper, control$alpha_bounds[[2L]])
  }
  initial <- pmax(lower + 1e-6, pmin(upper - 1e-6, initial))
  cache_par <- NULL
  cache_value <- NULL
  evaluate <- function(par) {
    if (is.null(cache_par) || !identical(par, cache_par)) {
      cache_value <<- .powered_nll_gradient(par, data, trt, x, y, exposure, delta,
        estimate_alpha = control$estimate_alpha, fixed_alpha = control$fixed_alpha,
        gradient = TRUE, control = control)
      cache_par <<- par
    }
    cache_value
  }
  run <- function(start) {
    stats::optim(start, function(par) evaluate(par)$value,
                 gr = function(par) evaluate(par)$gradient,
                 method = "L-BFGS-B", lower = lower, upper = upper,
                 control = list(maxit = control$maxit, factr = control$factr,
                                pgtol = control$pgtol))
  }
  # No data-generating alpha is used as a starting value. A negative start is
  # a numerical retry, not knowledge of the true parameter supplied to fitting.
  starts <- list(initial)
  if (control$estimate_alpha) {
    negative <- initial
    negative[[11L]] <- -.5
    starts[[2L]] <- negative
  }
  attempts <- vector("list", length(starts))
  for (j in seq_along(starts)) {
    attempts[[j]] <- tryCatch(run(starts[[j]]), error = function(e) list(
      convergence = 999L, value = Inf, message = conditionMessage(e)))
    if (attempts[[j]]$convergence == 0L && is.finite(attempts[[j]]$value)) break
  }
  valid <- vapply(attempts, function(z) !is.null(z) && z$convergence == 0L &&
                   is.finite(z$value) && all(is.finite(z$par)), logical(1))
  if (!any(valid)) {
    msgs <- vapply(attempts[!vapply(attempts, is.null, logical(1))],
                   function(z) z$message %||% "optimizer failed", character(1))
    stop(paste("Powered-frailty model failed:", paste(msgs, collapse = "; ")), call. = FALSE)
  }
  opts <- attempts[valid]
  best <- opts[[which.min(vapply(opts, function(z) z$value, numeric(1)))]]
  final <- evaluate(best$par)
  coefficients <- c(beta0 = best$par[[1]], betaA = best$par[[2]],
    betaX = best$par[[3]], betaAX = best$par[[4]], gammaA = best$par[[5]],
    gammaX = best$par[[6]], gammaAX = best$par[[7]],
    lambdaD = exp(best$par[[8]]), kappa = exp(best$par[[9]]),
    theta = exp(best$par[[10]]),
    alpha = if (control$estimate_alpha) best$par[[11]] else control$fixed_alpha)
  near_bound <- which(abs(best$par - lower) < 1e-4 | abs(best$par - upper) < 1e-4)
  if (length(near_bound)) warning("Powered-frailty fit reached a parameter bound: ",
                                 paste(names(coefficients)[near_bound], collapse = ", "))
  list(coefficients = coefficients, convergence = best$convergence,
       objective = best$value, alpha_estimated = control$estimate_alpha,
       # Reported error concerns the likelihood mass integral; integrate() also
       # checks each posterior-moment integral and fails on a non-OK status.
       max_quadrature_relative_error = final$max_relative_error,
       max_abs_score = max(abs(final$gradient)),
       parameters_at_bounds = names(coefficients)[near_bound],
       optimizer_counts = best$counts)
}
`%||%` <- function(x, y) if (is.null(x)) y else x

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
        frailty^coefficients[["alpha"]] *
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
    tau = common_par$tau,
    alpha = common_par$alpha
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
    tau = common_par$tau,
    alpha = common_par$alpha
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
    joint_fit = joint_fit
  )
}

analyze_nb <- function(ipd, agd_log_irr_A2C, agd_x_mean_observed) {
  # Strict mean-substitution NB-STC: fit once, then evaluate the treatment
  # contrast at the comparator mean. No synthetic data or random draws.
  fit <- MASS::glm.nb(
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
    coefficients = coefficients
  )
}

analyze_bucher <- function(ipd, agd_log_irr_A2C) {
  lrr <- .safe_nb_log_irr(ipd, treatment = "A1") - agd_log_irr_A2C
  list(lrr = unname(lrr), rr = unname(exp(lrr)))
}

# Oracle retains the original NB-projection construction with alpha=-1 in D.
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
        frailty^common_par$alpha *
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
    settings = list(n_iterations = n_iterations, n_oracle = n_oracle,
                    n_ipd = n_ipd, n_agd = n_agd, n_synthetic = n_synthetic,
                    n_synthetic_per_world = n_synthetic,
                    n_synthetic_total = 2L * n_synthetic,
                    seed_base = seed_base, oracle_seed = oracle_seed,
                    rng_kind = RNGkind(), common_parameters = common_parameters,
                    A1_effects = A1_effects, A2_effects = A2_effects,
                    trial_parameters = trial_parameters,
                    alpha_control = alpha_control),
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
