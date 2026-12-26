# JRE-STC for the skin cancer example
#
# Read the first two functions for the analysis plan. Each subsequent section
# explains one step. The optimizer and its gradient are at the end.
#
# The inputs here are the prepared skin data in days. Each participant has
# one row. trt = 0 means placebo, trt = 1 means the active treatment.
# Both components use the same treatment-by-covariate formula.
# The main script handles resampling of the two trials.

# 1. Two ways to supply target covariates ----------------------------------

# Fit DFMO once and generate comparator profiles from marginal summaries.
jre_stc <- function(data_ipd, formula, summ_agd, agd_eos,
                    n_sim = 100000L, trt_ratio = 0.5, seed = 20261016L) {
  fit <- fit_pwg(data_ipd, formula)
  draws <- jre_integration_draws(n_sim, seed)
  profiles <- reconstruct_profiles(data_ipd, summ_agd, draws$z)

  result <- project_worlds(fit, profiles, draws, agd_eos, trt_ratio)
  result$fit_ipd <- fit
  result$data_agd <- result$data
  result$data <- NULL

  # Save the same numerical summaries for side-by-side comparison.
  save_point_summaries(result, data_ipd, summ_agd, profiles, draws,
                       trt_ratio, n_sim, agd_eos, seed)
}

# Reuse the fitted model and substitute actual comparator baseline profiles.
# For the point estimate we create new draws. The bootstrap passes fixed draws.
jre_evaluate <- function(fit_ipd, target_ipd, agd_eos, ind_rep = 50L,
                         trt_ratio = 0.5, seed = 20261016L,
                         draws = NULL, keep_data = TRUE) {
  x <- target_ipd[, c("male", "age", "priorTumor")]
  rows <- rep(seq_len(nrow(x)), times = ind_rep)
  profiles <- x[rows, ]
  rownames(profiles) <- NULL
  attr(profiles, "profiles") <- nrow(x)
  attr(profiles, "replications_per_profile") <- ind_rep
  n <- nrow(profiles)

  if (is.null(draws)) {
    draws <- jre_integration_draws(n, seed)
  }

  result <- project_worlds(fit_ipd, profiles, draws, agd_eos, trt_ratio, keep_data)
  result$n_target_profiles <- nrow(x)
  result$replications_per_profile <- ind_rep
  result$n_sim <- n
  result$agd_eos <- agd_eos
  result
}

# 2. Construct a synthetic comparator population ---------------------------

jre_skin_agd <- function(data) {
  data.frame(
    variable = c("male", "age", "priorTumor"),
    mean = c(mean(data$male), mean(data$age), mean(data$priorTumor)),
    sd = c(NA_real_, sd(data$age), sd(data$priorTumor)),
    dist = c("bernoulli", "normal", "negative_binomial"),
    shift = c(0, 0, 1)
  )
}

# The skin data require at least one previous tumor. For X = 1 + NB,
# the NB mean is one less than the reported mean. Its variance is unchanged.
prior_size <- function(summ_agd) {
  m <- summ_agd$mean[3] - 1
  s <- summ_agd$sd[3]
  m^2 / (s^2 - m)
}

# Generate all random numbers in the order used in v2.5. The empirical
# analysis also draws z so that its later uniforms start in the same place
# as in the original evaluator. Both treatment worlds use the same draws.
jre_integration_draws <- function(n, seed) {
  set.seed(seed)
  z <- matrix(rnorm(n * 3), nrow = n)
  frailty <- runif(n, 1e-12, 1 - 1e-12)
  termination <- runif(n, 1e-12, 1 - 1e-12)
  count <- runif(n, 1e-12, 1 - 1e-12)
  treatment <- runif(n)
  list(z = z, frailty = frailty, termination = termination,
       count = count, treatment = treatment)
}

reconstruct_profiles <- function(data_ipd, summ_agd, z_ind) {
  # Use observed DFMO Pearson correlations as latent normal correlations.
  # Transforming the binary and count margins can change Pearson correlations.
  R <- cor(data_ipd[, c("male", "age", "priorTumor")])
  R <- (R + t(R)) / 2
  diag(R) <- 1
  z <- z_ind %*% chol(R)
  p <- pmin(pmax(pnorm(z), 1e-12), 1 - 1e-12)

  male <- as.numeric(p[, 1] > 1 - summ_agd$mean[1])
  age <- summ_agd$mean[2] + summ_agd$sd[2] * z[, 2]
  priorTumor <- 1 + qnbinom(p[, 3], mu = summ_agd$mean[3] - 1,
                             size = prior_size(summ_agd))
  data.frame(male = male, age = age, priorTumor = priorTumor)
}

# 3. Generate exposure and tumor counts under one treatment -----------------

one_world <- function(fit, profiles, treatment, frailty, draws, agd_eos) {
  dat <- profiles
  dat$trt <- treatment

  # Predict log count intensity and log Weibull hazard multiplier.
  X <- model.matrix(fit$terms_count, dat)
  Z <- model.matrix(fit$terms_exposure, dat)
  eta_count <- drop(X %*% fit$beta)
  eta_exposure <- drop(Z %*% fit$alpha_exposure)

  # Invert the conditional Weibull survival function. The participant stops
  # at the earlier of the generated ending D and the target horizon C.
  C <- rep(agd_eos, nrow(dat))
  log_D <- (log(-log(draws$termination)) - log(frailty) - eta_exposure) / fit$kappa
  days <- exp(pmin(log_D, log(C)))

  # Generate the count over those days using the same participant frailty.
  mu <- exp(log(frailty) + log(days) + eta_count)
  dat$y_recur <- qpois(draws$count, mu)
  dat$exposure_days <- days
  dat$delta <- as.integer(log_D <= log(C))

  # Retain the quantities needed to trace one participant across both worlds.
  dat$.jre_id <- seq_len(nrow(dat))
  dat$.frailty <- frailty
  dat$.mu_count <- mu
  dat$.log_termination_time <- log_D
  dat$.termination_time <- exp(log_D)
  dat$.administrative_time <- C
  dat$.eta_count <- eta_count
  dat$.eta_exposure <- eta_exposure
  dat
}

# 4. Evaluate both treatments and extract a marginal log rate ratio ---------

project_worlds <- function(fit, profiles, draws, agd_eos, trt_ratio,
                           keep_data = TRUE) {
  k <- 1 / fit$theta
  frailty <- qgamma(draws$frailty, shape = k, rate = k)
  frailty <- pmax(frailty, .Machine$double.xmin)

  placebo <- one_world(fit, profiles, 0L, frailty, draws, agd_eos)
  dfmo <- one_world(fit, profiles, 1L, frailty, draws, agd_eos)
  placebo$do.trt <- 0L
  dfmo$do.trt <- 1L

  # Each profile appears once in each arm. These weights reproduce the
  # comparator allocation proportions when estimating the common NB size.
  placebo$.projection_weight <- 2 * (1 - trt_ratio)
  dfmo$.projection_weight <- 2 * trt_ratio
  dat <- rbind(placebo, dfmo)
  rownames(dat) <- NULL

  # This regression defines the reported JRE-STC estimate.
  pdat <- data.frame(.jre_y = dat$y_recur, .jre_e = dat$exposure_days,
                     .jre_a = dat$do.trt, .jre_w = dat$.projection_weight)
  projection <- MASS::glm.nb(
    .jre_y ~ .jre_a + offset(log(.jre_e)), data = pdat,
    weights = .jre_w, control = glm.control(maxit = 200, epsilon = 1e-9)
  )
  effect <- unname(coef(projection)[".jre_a"])

  # These expected-count rates are separate descriptive summaries.
  rate0 <- sum(placebo$.mu_count) / sum(placebo$exposure_days)
  rate1 <- sum(dfmo$.mu_count) / sum(dfmo$exposure_days)
  log_rate <- log(rate1 / rate0)
  result <- list(effect = effect, effect_term = "do.trt",
                 log_rate_ratio = log_rate,
                 person_time_rates = c(control = rate0, active = rate1,
                                       rate_ratio = exp(log_rate)))

  # Only the point estimates need the full participant records.
  if (keep_data) {
    result$fit_marginal <- projection
    result$data <- dat
    result$covariates <- profiles
    result$followup <- data.frame(
      arm = 0:1, n_sim = rep(nrow(profiles), 2),
      mean = c(mean(placebo$exposure_days), mean(dfmo$exposure_days)),
      median = c(median(placebo$exposure_days), median(dfmo$exposure_days)),
      maximum = c(max(placebo$exposure_days), max(dfmo$exposure_days)),
      administrative_fraction = c(mean(placebo$delta == 0), mean(dfmo$delta == 0)),
      mean_count = c(mean(placebo$.mu_count), mean(dfmo$.mu_count)),
      person_time_rate = c(rate0, rate1)
    )
  }
  result
}

# 5. Numerical details of the joint model ----------------------------------
#
# Each design has an intercept plus the treatment, the three covariates
# and their three interactions. Center and scale the non-intercept columns
# for optimization. The map takes the estimated coefficients back to the
# original covariate units. standardize_coef performs the reverse operation
# when a bootstrap fit starts from the original fitted model.

.jre_scale_design <- function(mm) {
  mm <- as.matrix(mm)
  storage.mode(mm) <- "double"
  ctr <- colMeans(mm)
  ctr[1] <- 0
  sc <- apply(mm, 2, stats::sd)
  sc[1] <- 1
  xs <- sweep(sweep(mm, 2, ctr, "-"), 2, sc, "/")
  # Raw coefficients = map %*% standardized coefficients.
  map <- diag(1 / sc)
  map[1, ] <- -ctr / sc
  map[1, 1] <- 1
  list(x = xs, center = ctr, scale = sc, map = map, names = colnames(mm))
}

.jre_standardize_coef <- function(b, sc) {
  z <- b * sc$scale
  z[1L] <- b[1L] + sum(sc$center[-1L] * b[-1L])
  as.numeric(z)
}

# For one participant, e = observed days and y = total tumors.
# U has Gamma shape and rate k = 1/theta. Conditional on U,
#   expected count       = U * R,  R = e * exp(eta_count)
#   cumulative hazard    = U * Q,  Q = e^kappa * exp(eta_exposure)
# A modeled ending adds the hazard factor to the likelihood.
# Integrating over U gives the expression below. lr and lq are log R and
# log Q. Compute log(k + R + Q) after subtracting the largest log term.
#
# Parameter order in optim
#   1 to p          standardized count coefficients
#   p+1 to p+q      standardized exposure coefficients at the reference time
#   p+q+1           log Weibull shape
#   p+q+2           log Gamma variance

.jre_pwg <- function(par, X, Z, y, e, delta, time_ref = 1, gradient = FALSE) {
  p <- ncol(X)
  q <- ncol(Z)
  bn <- par[seq_len(p)]
  bd <- par[p + seq_len(q)]
  kappa <- exp(par[p + q + 1L])
  k <- exp(-par[p + q + 2L])
  le <- log(e)
  lt <- log(e / time_ref)
  ln <- drop(X %*% bn)
  ld <- drop(Z %*% bd)
  lr <- le + ln
  lq <- kappa * lt + ld

  mx <- pmax(log(k), lr, lq)
  lden <- mx + log(exp(log(k) - mx) + exp(lr - mx) + exp(lq - mx))
  v <- k + y + delta

  ll <- y * lr - lgamma(y + 1) + delta * (log(kappa) + ld + kappa * lt - le) +
    k * log(k) - lgamma(k) + lgamma(v) - v * lden

  # optim requests either the negative log likelihood or its derivative.
  if (!gradient) return(-sum(ll))
  sn <- y - v * exp(lr - lden)
  sd <- delta - v * exp(lq - lden)
  dk <- log(k) + 1 - digamma(k) + digamma(v) - lden - v * exp(-lden)
  c(-drop(crossprod(X, sn)), -drop(crossprod(Z, sd)),
    -sum(delta + kappa * lt * sd), k * sum(dk))
}

.jre_pwg_grad <- function(par, X, Z, y, e, delta, time_ref = 1) {
  .jre_pwg(par, X, Z, y, e, delta, time_ref = time_ref, gradient = TRUE)
}

# 6. Maximum likelihood fit ------------------------------------------------

fit_pwg <- function(dat, formula, warm_start = NULL) {
  # Both model components have the same predictors in this example.
  count_formula <- formula
  count_formula[[2L]] <- as.name("y_recur")
  terms_count <- delete.response(terms(count_formula))
  exposure_formula <- reformulate(attr(terms(count_formula), "term.labels"),
                                  env = environment(formula))
  terms_exposure <- terms(exposure_formula)

  scn <- .jre_scale_design(model.matrix(terms_count, dat))
  scd <- .jre_scale_design(model.matrix(terms_exposure, dat))
  X <- scn$x
  Z <- scd$x
  y <- dat$y_recur
  e <- dat$exposure_days
  d <- dat$delta
  p <- ncol(X)
  q <- ncol(Z)
  nr <- p + q
  time_ref <- median(e)

  # First get starting values from two separate fits.
  count_start <- glm.fit(X, y, offset = log(e), family = poisson())
  bn <- count_start$coefficients
  bd <- rep(0, q)
  bd[1L] <- log(sum(d) / sum(e / time_ref))

  weib_fn <- function(v, gr = FALSE) {
    eta <- drop(Z %*% v[seq_len(q)])
    kap <- exp(v[q + 1L])
    le <- log(e)
    lt <- log(e / time_ref)
    cum <- exp(pmin(eta + kap * lt, 700))
    if (gr) {
      return(c(-drop(crossprod(Z, d - cum)), -sum(d + kap * lt * (d - cum))))
    }
    -sum(d * (log(kap) + eta + kap * lt - le) - cum)
  }

  ws <- optim(c(bd, 0), weib_fn, gr = function(v) weib_fn(v, TRUE),
              method = "L-BFGS-B",
              lower = c(rep(-30, q), log(0.05)),
              upper = c(rep(30, q), log(100)),
              control = list(maxit = 1000))

  # Start at shape 1 unless the separate Weibull fit converges.
  kap0 <- 1
  if (ws$convergence == 0) {
    bd <- ws$par[seq_len(q)]
    kap0 <- exp(ws$par[q + 1L])
  }

  # The joint fit searches the original v2.5 parameter bounds.
  lower <- c(rep(-30, nr), log(0.05), log(1e-4))
  upper <- c(rep(30, nr), log(100), log(100))

  # Three starts for the original fit. Two starts for a bootstrap refit.
  first <- c(bn, bd, log(kap0), log(0.5))
  if (is.null(warm_start)) {
    second <- c(bn, bd, log(kap0), log(2))
    neutral <- c(log((sum(y) + 0.5) / sum(e)), rep(0, p - 1L),
                 log(sum(d) / sum(e / time_ref)), rep(0, q - 1L),
                 0, log(0.5))
    starts <- list(first, second, neutral)
  } else {
    b <- warm_start$beta[scn$names]
    a <- warm_start$alpha_exposure[scd$names]
    a[1L] <- a[1L] + warm_start$kappa * log(time_ref)
    warm <- c(.jre_standardize_coef(b, scn), .jre_standardize_coef(a, scd),
              log(warm_start$kappa), log(warm_start$theta))
    starts <- list(warm, first)
  }

  # Select the converged start with the lowest negative log likelihood.
  fits <- vector("list", length(starts))
  objective <- rep(NA_real_, length(starts))
  for (i in seq_along(starts)) {
    initial <- pmin(pmax(starts[[i]], lower + 1e-7), upper - 1e-7)
    fits[[i]] <- optim(
      initial, .jre_pwg, gr = .jre_pwg_grad,
      X = X, Z = Z, y = y, e = e, delta = d, time_ref = time_ref,
      method = "L-BFGS-B", lower = lower, upper = upper,
      control = list(maxit = 3000L, factr = 1e6, pgtol = 1e-6)
    )
    if (fits[[i]]$convergence == 0) {
      objective[i] <- fits[[i]]$value
    }
  }
  best <- fits[[which.min(objective)]]

  # Return to the original covariate units and the day-scale intercept.
  beta <- setNames(drop(scn$map %*% best$par[seq_len(p)]), scn$names)
  alpha_ref <- setNames(drop(scd$map %*% best$par[p + seq_len(q)]), scd$names)
  kap <- exp(best$par[nr + 1L])
  theta <- exp(best$par[nr + 2L])
  alpha <- alpha_ref
  alpha[1L] <- alpha_ref[1L] - kap * log(time_ref)

  # Retain the numerical summaries reported for the original fit.
  gr <- .jre_pwg_grad(best$par, X, Z, y, e, d, time_ref = time_ref)
  bdry <- abs(best$par - lower) < 1e-5 | abs(best$par - upper) < 1e-5
  pg <- gr
  pg[best$par <= lower + 1e-5 & gr > 0] <- 0
  pg[best$par >= upper - 1e-5 & gr < 0] <- 0
  gmax <- max(abs(pg)) / nrow(dat)
  par_names <- c(paste0("beta_scaled::", scn$names), paste0("exposure_reference_scaled::", scd$names),
                 "log_kappa", "log_theta")
  names(best$par) <- names(bdry) <- par_names
  H <- NULL
  V <- NULL
  mineig <- NA_real_
  if (is.null(warm_start)) {
    H <- optimHess(best$par, .jre_pwg, gr = .jre_pwg_grad,
                   X = X, Z = Z, y = y, e = e, delta = d, time_ref = time_ref)
    H <- (H + t(H)) / 2
    mineig <- min(eigen(H, symmetric = TRUE, only.values = TRUE)$values)
    if (mineig > 1e-8 && !any(bdry)) V <- solve(H)
  }

  ans <- list(beta = beta, gamma = alpha[-1L], alpha_exposure = alpha,
    log_lambdaD = unname(alpha[1L]), lambdaD = unname(exp(alpha[1L])),
    kappa = kap, theta = theta, time_reference = time_ref,
    alpha_exposure_at_reference = alpha_ref,
    coefficients = c(setNames(beta, paste0("beta::", names(beta))),
                     setNames(alpha[-1L], paste0("gamma::", names(alpha)[-1L])),
                     lambdaD = unname(exp(alpha[1L])), kappa = kap, theta = theta),
    par_optimization_scale = best$par, logLik = -best$value, objective = best$value,
    convergence = best$convergence, message = best$message, at_boundary = bdry,
    gradient_per_participant = gmax, hessian_scaled = H, vcov_scaled = V,
    hessian_min_eigenvalue = mineig, scaling_count = scn[c("center", "scale", "names")],
    scaling_exposure = scd[c("center", "scale", "names")],
    terms_count = terms_count, terms_exposure = terms_exposure,
    formula = formula, outcome = "y_recur", exposure = "exposure_days",
    delta = "delta", trt = "trt", n = nrow(dat), n_endings = sum(d))
  class(ans) <- c("jre_joint_fit", "list")
  ans
}

coef.jre_joint_fit <- function(object, ...) object$coefficients

logLik.jre_joint_fit <- function(object, ...) {
  structure(object$logLik, df = length(object$par_optimization_scale),
            nobs = object$n, class = "logLik")
}

# 7. Point estimate summaries ----------------------------------------------
#
# This section labels and stores the outputs after the analysis is complete.
# The fitted treatment effect comes from project_worlds above.
save_point_summaries <- function(result, data_ipd, summ_agd, profiles, draws,
                                 trt_ratio, n_sim, agd_eos, seed) {
  # Internal resampling is off. The outer loop supplies the SE and interval.
  result$coef_trt <- data.frame(
    term = "do.trt", coef = result$effect, "se(coef)" = NA_real_,
    p.value = NA_real_, lower.95 = NA_real_, upper.95 = NA_real_,
    check.names = FALSE
  )
  result$boot_est <- data.frame(replicate = integer(), estimate = numeric(),
                                log_rate_ratio = numeric(), success = logical(),
                                at_boundary = logical(), message = character())
  # Keep the reconstruction summaries available alongside the point fit.
  R <- cor(data_ipd[, summ_agd$variable])
  R <- (R + t(R)) / 2
  diag(R) <- 1
  attr(result, "ipd_correlation") <- R
  attr(result, "synthetic_correlation") <- cor(profiles)
  attr(result, "ipd_covariance") <- cov(data_ipd[, summ_agd$variable])
  attr(result, "synthetic_covariance") <- cov(profiles)
  summary_used <- summ_agd
  summary_used$size <- c(NA_real_, NA_real_, prior_size(summ_agd))
  p <- summ_agd$mean[1]
  summary_used$theoretical_sd <- c(sqrt(p * (1 - p)), summ_agd$sd[2:3])
  attr(result, "summ_agd") <- summary_used
  comparison <- data.frame(variable = summ_agd$variable, dist = summ_agd$dist,
                           shift = summ_agd$shift, target_mean = summ_agd$mean,
                           target_sd = summary_used$theoretical_sd,
                           simulated_mean = 0, simulated_sd = 0, outside_ipd_range = 0)
  for (j in 1:3) {
    x <- profiles[[j]]
    observed <- data_ipd[[summ_agd$variable[j]]]
    comparison$simulated_mean[j] <- mean(x)
    comparison$simulated_sd[j] <- sd(x)
    comparison$outside_ipd_range[j] <- mean(x < min(observed) | x > max(observed))
  }
  attr(result, "target_covariate_check") <- comparison
  attr(result, "integration_draws") <- draws
  attr(result, "covariates_agd") <- profiles
  attr(result, "person_time_rates") <- result$person_time_rates
  attr(result, "followup_check") <- result$followup
  attr(result, "trt_ratio") <- trt_ratio
  attr(result, "n_sim") <- n_sim
  attr(result, "n_boot") <- 0L
  attr(result, "agd_eos") <- agd_eos
  attr(result, "seed") <- seed
  attr(result, "tau") <- agd_eos
  attr(result, "n_ipd") <- nrow(data_ipd)
  attr(result, "n_boot_success") <- 0L
  attr(result, "conf_level") <- 0.95
  rates <- result$coef_trt
  rates$term <- "person_time_rate_ratio"
  rates$coef <- result$log_rate_ratio
  attr(result, "rate_ratio_inference") <- rates
  result
}
