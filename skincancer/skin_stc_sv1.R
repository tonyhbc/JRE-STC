# Skin tumor incidence in the DFMO and beta-carotene trials
# Run from the project root with Rscript skin_stc_sv1.R

library(MASS)
source("jre_stc_sv1.R", local = TRUE)

raw_dfmo <- read.csv("data/skinTumor.csv", check.names = FALSE)
raw_carotene <- read.csv("data/ipd_carotene.csv", check.names = FALSE)

dir.create("output", showWarnings = FALSE)

seed <- 20261016L
n_sim <- 100000
ind_rep <- 50L
B <- 300
agd_eos <- 5.25 * 365
covariates <- c("male", "age", "priorTumor")

nb_control <- glm.control(maxit = 200, epsilon = 1e-9)

# DFMO trial -----------------------------------------------------------

dfmo_ids <- sort(unique(raw_dfmo$id))
first_exam <- match(dfmo_ids, raw_dfmo$id)

ipd_dfmo <- data.frame(
  id = dfmo_ids,
  trt = raw_dfmo$dfmo[first_exam],
  age = raw_dfmo$age[first_exam],
  male = raw_dfmo$male[first_exam],
  priorTumor = raw_dfmo$priorTumor[first_exam],
  y_recur = 0L, y_bc = 0L, y_sc = 0L,
  exposure_years = 0, exposure_days = 0L, n_exams = 0L
)

for (i in seq_along(dfmo_ids)) {
  visits <- raw_dfmo[raw_dfmo$id == dfmo_ids[i], ]

  ipd_dfmo$y_bc[i] <- sum(visits$countBC)
  ipd_dfmo$y_sc[i] <- sum(visits$countSC)
  ipd_dfmo$y_recur[i] <- sum(visits$countBC + visits$countSC)
  ipd_dfmo$exposure_days[i] <- max(visits$time)
  ipd_dfmo$n_exams[i] <- nrow(visits)
}

ipd_dfmo$exposure_years <- ipd_dfmo$exposure_days / 365

# Follow-up beyond 4.9 years is treated as administratively censored.
ipd_dfmo$delta <- as.integer(ipd_dfmo$exposure_years <= 4.9)
ipd_dfmo$exposure <- ipd_dfmo$exposure_days
ipd_dfmo$log_exposure_days <- log(ipd_dfmo$exposure_days)

table(ipd_dfmo$trt, ipd_dfmo$delta)
write.csv(ipd_dfmo, "output/ipd_dfmo.csv", row.names = FALSE)

# Beta-carotene trial --------------------------------------------------

carotene_ids <- sort(unique(raw_carotene$ID))
first_visit <- match(carotene_ids, raw_carotene$ID)

ipd_carotene <- data.frame(
  id = carotene_ids,
  trt = as.numeric(raw_carotene$TRT[first_visit]),
  age = raw_carotene$AGE[first_visit],
  male = as.numeric(raw_carotene$GENDER[first_visit]),
  priorTumor = raw_carotene$EXPOSURE[first_visit],
  y_recur = 0L, exposure_study_years = 0L,
  exposure_years = 0, n_exams = 0L
)

for (i in seq_along(carotene_ids)) {
  visits <- raw_carotene[raw_carotene$ID == carotene_ids[i], ]

  ipd_carotene$y_recur[i] <- sum(visits$Y)
  ipd_carotene$exposure_study_years[i] <- max(visits$YEAR)
  ipd_carotene$n_exams[i] <- nrow(visits)
}

# The first study period lasted 15 months.
ipd_carotene$exposure_years <- ipd_carotene$exposure_study_years + 0.25
ipd_carotene$delta <- as.integer(ipd_carotene$exposure_study_years != 5)
ipd_carotene$exposure_days <- ipd_carotene$exposure_years * 365
ipd_carotene$exposure <- ipd_carotene$exposure_days
ipd_carotene$log_exposure_days <- log(ipd_carotene$exposure_days)

table(ipd_carotene$exposure_days, ipd_carotene$delta)
write.csv(ipd_carotene, "output/ipd_carotene.csv", row.names = FALSE)

# Trial summaries ------------------------------------------------------

arms <- list(ipd_dfmo[ipd_dfmo$trt == 0, ],
             ipd_dfmo[ipd_dfmo$trt == 1, ],
             ipd_carotene[ipd_carotene$trt == 0, ],
             ipd_carotene[ipd_carotene$trt == 1, ])

trial_audit <- data.frame(
  trial = c("DFMO", "DFMO", "Beta-carotene", "Beta-carotene"),
  arm = c("Placebo", "Active", "Placebo", "Active"),
  n = 0L, tumors = 0L, delta0 = 0L, delta1 = 0L,
  mean_days = 0, median_days = 0, max_days = 0
)

for (i in 1:4) {
  group <- arms[[i]]
  trial_audit$n[i] <- nrow(group)
  trial_audit$tumors[i] <- sum(group$y_recur)
  trial_audit$delta0[i] <- sum(group$delta == 0)
  trial_audit$delta1[i] <- sum(group$delta == 1)
  trial_audit$mean_days[i] <- mean(group$exposure_days)
  trial_audit$median_days[i] <- median(group$exposure_days)
  trial_audit$max_days[i] <- max(group$exposure_days)
}

trial_audit
write.csv(trial_audit, "output/trial_audit.csv", row.names = FALSE)

carotene_time_grid <- data.frame(
  last_YEAR = 1:5,
  n = as.integer(table(ipd_carotene$exposure_study_years))
)
carotene_time_grid$exposure_days <- (carotene_time_grid$last_YEAR + 0.25) * 365
carotene_time_grid$delta <- as.integer(carotene_time_grid$last_YEAR != 5)
carotene_time_grid$proportion <- carotene_time_grid$n / nrow(ipd_carotene)

carotene_time_grid

# Bucher's method ------------------------------------------------------

fit_dfmo_nb <- glm.nb(
  y_recur ~ trt + offset(log(exposure_days)),
  data = ipd_dfmo, control = nb_control
)
fit_carotene_nb <- glm.nb(
  y_recur ~ trt + offset(log(exposure_days)),
  data = ipd_carotene, control = nb_control
)

log_dfmo_unadjusted <- unname(coef(fit_dfmo_nb)["trt"])
log_carotene <- unname(coef(fit_carotene_nb)["trt"])
se_dfmo_unadjusted <- sqrt(vcov(fit_dfmo_nb)["trt", "trt"])
se_carotene <- sqrt(vcov(fit_carotene_nb)["trt", "trt"])

log_bucher <- log_dfmo_unadjusted - log_carotene
se_bucher <- sqrt(se_dfmo_unadjusted^2 + se_carotene^2)

standalone <- data.frame(
  analysis = c("DFMO versus placebo", "Beta-carotene versus placebo"),
  logIRR = c(log_dfmo_unadjusted, log_carotene),
  SE_logIRR = c(se_dfmo_unadjusted, se_carotene)
)
standalone$IRR <- exp(standalone$logIRR)
standalone$lower95 <- exp(standalone$logIRR - qnorm(.975) * standalone$SE_logIRR)
standalone$upper95 <- exp(standalone$logIRR + qnorm(.975) * standalone$SE_logIRR)
standalone$NB_size <- c(fit_dfmo_nb$theta, fit_carotene_nb$theta)

standalone
write.csv(standalone, "output/standalone.csv", row.names = FALSE)

# Plug-in NB-STC -------------------------------------------------------

fit_plugin_nb <- glm.nb(
  y_recur ~ trt * (male + age + priorTumor) + offset(log(exposure_days)),
  data = ipd_dfmo, control = nb_control
)

target_means <- colMeans(ipd_carotene[, covariates])
profile <- data.frame(
  male = rep(target_means[["male"]], 2),
  age = rep(target_means[["age"]], 2),
  priorTumor = rep(target_means[["priorTumor"]], 2),
  trt = 0:1,
  exposure_days = agd_eos
)

eta <- as.numeric(predict(fit_plugin_nb, newdata = profile, type = "link"))
log_plugin <- eta[2] - eta[1]
profile$predicted_count <- exp(eta)

profile
write.csv(profile, "output/plugin_predictions.csv", row.names = FALSE)

design <- model.matrix(delete.response(terms(fit_plugin_nb)), profile)
columns <- names(coef(fit_plugin_nb))
L <- design[2, columns] - design[1, columns]
se_fixed_target <- sqrt(drop(t(L) %*% vcov(fit_plugin_nb) %*% L))
plugin <- list(estimate = log_plugin, se_fixed_target = se_fixed_target,
               predictions = profile)

# JRE-STC with synthetic comparator profiles ---------------------------

joint_formula <- cbind(y_recur, exposure_days, delta) ~
  trt * (male + age + priorTumor)

summ_agd <- jre_skin_agd(ipd_carotene)
trt_ratio <- 0.5

summ_agd

jre_synthetic <- jre_stc(
  data_ipd = ipd_dfmo, formula = joint_formula, summ_agd = summ_agd,
  agd_eos = agd_eos, n_sim = n_sim, trt_ratio = trt_ratio, seed = seed
)

fit_joint <- jre_synthetic$fit_ipd
synthetic_covariates <- jre_synthetic$covariates
point_draws <- attr(jre_synthetic, "integration_draws")
log_jre_synthetic <- jre_synthetic$coef_trt$coef[1]

joint_parameters <- data.frame(
  parameter = names(fit_joint$coefficients),
  estimate = unname(fit_joint$coefficients)
)

joint_parameters
fit_joint$logLik
fit_joint$gradient_per_participant
fit_joint$hessian_min_eigenvalue
sum(fit_joint$at_boundary)
attr(jre_synthetic, "target_covariate_check")

write.csv(joint_parameters, "output/joint_parameters.csv", row.names = FALSE)
write.csv(synthetic_covariates, "output/synthetic_carotene_covariates.csv",
          row.names = FALSE)

# JRE-STC with observed comparator profiles ----------------------------

jre_actual <- jre_evaluate(
  fit_ipd = fit_joint, target_ipd = ipd_carotene[, covariates],
  agd_eos = agd_eos, ind_rep = ind_rep, trt_ratio = trt_ratio, seed = seed
)
log_jre_actual <- jre_actual$effect

transport <- data.frame(
  profiles = c("Synthetic", "Actual"),
  profiles_per_arm = c(n_sim, nrow(ipd_carotene) * ind_rep),
  logIRR = c(log_jre_synthetic, log_jre_actual)
)
transport$IRR <- exp(transport$logIRR)

transport

# NOTE: point_fits.rds required to produce figures (figures.R)
saveRDS(list(synthetic = jre_synthetic, actual = jre_actual,
             comparator_nb = fit_carotene_nb, dfmo_nb = fit_dfmo_nb,
             plugin_nb = fit_plugin_nb), "output/point_fits.rds")

# Stratified bootstrap -------------------------------------------------

n_sim_boot <- as.integer(nrow(ipd_carotene) * ind_rep)
boot_draws <- jre_integration_draws(n_sim_boot, seed + 1L)

dfmo_placebo <- which(ipd_dfmo$trt == 0)
dfmo_active <- which(ipd_dfmo$trt == 1)
carotene_placebo <- which(ipd_carotene$trt == 0)
carotene_active <- which(ipd_carotene$trt == 1)

boot <- data.frame(
  replicate = seq_len(B), success = FALSE, boundary = NA,
  log_carotene = NA_real_, log_plugin = NA_real_, log_synthetic = NA_real_,
  log_actual = NA_real_, count_prior_slope_placebo = NA_real_,
  count_prior_slope_dfmo = NA_real_, max_synthetic_prior = NA_real_,
  fraction_above_source_prior_max = NA_real_, target_prior_NB_size = NA_real_,
  message = NA_character_
)

set.seed(seed + 2L)

for (b in seq_len(B)) {
  d0 <- sample(dfmo_placebo, length(dfmo_placebo), replace = TRUE)
  d1 <- sample(dfmo_active, length(dfmo_active), replace = TRUE)
  c0 <- sample(carotene_placebo, length(carotene_placebo), replace = TRUE)
  c1 <- sample(carotene_active, length(carotene_active), replace = TRUE)

  da <- ipd_dfmo[c(d0, d1), ]
  db <- ipd_carotene[c(c0, c1), ]
  da$id <- seq_len(nrow(da))
  db$id <- seq_len(nrow(db))
  rownames(da) <- NULL
  rownames(db) <- NULL

  # The synthetic and plug-in analyses use fixed comparator summaries.
  joint_b <- fit_pwg(da, joint_formula, warm_start = fit_joint)
  synthetic_b <- reconstruct_profiles(da, summ_agd, boot_draws$z)

  simulated_b <- project_worlds(joint_b, synthetic_b, boot_draws,
                                agd_eos, trt_ratio, keep_data = FALSE)
  actual_b <- jre_evaluate(
    fit_ipd = joint_b, target_ipd = db[, covariates],
    agd_eos = agd_eos, ind_rep = ind_rep, trt_ratio = trt_ratio,
    draws = boot_draws, keep_data = FALSE
  )

  comparator_b <- glm.nb(
    y_recur ~ trt + offset(log(exposure_days)),
    data = db, control = nb_control
  )

  adjusted_b <- glm.nb(
    y_recur ~ trt * (male + age + priorTumor) + offset(log(exposure_days)),
    data = da, control = nb_control
  )

  means_b <- target_means
  profile_b <- profile[, c(covariates, "trt", "exposure_days")]
  profile_b$male <- means_b[["male"]]
  profile_b$age <- means_b[["age"]]
  profile_b$priorTumor <- means_b[["priorTumor"]]
  eta_b <- as.numeric(predict(adjusted_b, newdata = profile_b, type = "link"))

  boot$log_carotene[b] <- unname(coef(comparator_b)["trt"])
  boot$log_plugin[b] <- eta_b[2] - eta_b[1]
  boot$log_synthetic[b] <- simulated_b$effect
  boot$log_actual[b] <- actual_b$effect

  boot$count_prior_slope_placebo[b] <- joint_b$beta["priorTumor"]
  boot$count_prior_slope_dfmo[b] <- joint_b$beta["priorTumor"] +
                                    joint_b$beta["trt:priorTumor"]
  boot$max_synthetic_prior[b] <- max(synthetic_b$priorTumor)
  boot$fraction_above_source_prior_max[b] <-
    mean(synthetic_b$priorTumor > max(da$priorTumor))
  boot$target_prior_NB_size[b] <- prior_size(summ_agd)
  boot$boundary[b] <- any(joint_b$at_boundary)
  boot$success[b] <- TRUE

  print(b)
}

write.csv(boot, "output/bootstrap_replicates.csv", row.names = FALSE)

# Anchored comparisons -------------------------------------------------

num <- c(log_dfmo_unadjusted, log_plugin, log_jre_synthetic, log_jre_actual)

num_se <- c(se_dfmo_unadjusted,
            log_plugin = sd(boot$log_plugin),
            log_synthetic = sd(boot$log_synthetic),
            log_actual = sd(boot$log_actual))

final_log <- num - log_carotene
final_se <- sqrt(num_se^2 + se_carotene^2)
# The actual-IPD comparison uses paired bootstrap differences.
final_se[4L] <- sd(boot$log_actual - boot$log_carotene)
z95 <- qnorm(.975)

results <- data.frame(
  method = c(
    "Bucher",
    "Plug-in NB STC",
    "JRE-STC synthetic IPD",
    "JRE-STC actual IPD"
  ),
  DFMO_vs_placebo_logIRR = num,
  DFMO_vs_placebo_IRR = exp(num),
  SE_DFMO_vs_placebo_logIRR = num_se,
  DFMO_vs_carotene_logIRR = final_log,
  SE_final_logIRR = final_se,
  IRR = exp(final_log),
  lower95 = exp(final_log - z95 * final_se),
  upper95 = exp(final_log + z95 * final_se),
  uncertainty = c(
    "Independent NB model variance sum",
    rep("Independent bootstrap and NB model variance sum", 2),
    "Paired bootstrap differences"
  )
)

results

write.csv(results, "output/results.csv", row.names = FALSE)

paper_table <- data.frame(
  Method = results$method,
  DFMO_vs_placebo = sprintf("%.3f", results$DFMO_vs_placebo_IRR),
  DFMO_vs_carotene = sprintf("%.3f", results$IRR),
  CI_95 = sprintf("%.3f to %.3f", results$lower95, results$upper95)
)

print(paper_table, row.names = FALSE)
write.csv(paper_table, "output/paper_table.csv", row.names = FALSE)

# Paired comparison of synthetic and observed profiles -----------------

gap <- log_jre_synthetic - log_jre_actual
gap_se <- sd(boot$log_synthetic - boot$log_actual)

agreement <- data.frame(
  logIRR_gap = gap,
  SE_logIRR_gap = gap_se,
  lower95 = gap - z95 * gap_se,
  upper95 = gap + z95 * gap_se,
  ratio_of_IRRs = exp(gap),
  percent_relative_gap = 100 * expm1(gap)
)

agreement
write.csv(agreement, "output/agreement.csv", row.names = FALSE)

settings <- list(agd_eos = agd_eos, n_sim = n_sim, n_sim_boot = n_sim_boot,
                 n_boot = B, seed = seed)
saveRDS(list(results = results, agreement = agreement, bootstrap = boot,
             trial_audit = trial_audit, summ_agd = summ_agd,
             settings = settings), "output/analysis_results.rds")
