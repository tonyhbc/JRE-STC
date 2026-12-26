# Skin tumor trial figures
# Run after skin_stc_sv1.R from the project root.

library(ggplot2)
library(patchwork)

outfile <- function(name) file.path("output", name)
write_table <- function(x, name) {
  write.csv(x, outfile(name), row.names = FALSE)
}

ipd_dfmo <- read.csv(outfile("ipd_dfmo.csv"))
ipd_carotene <- read.csv(outfile("ipd_carotene.csv"))
jre_synthetic <- readRDS(outfile("point_fits.rds"))$synthetic
synthetic_covariates <- attr(jre_synthetic, "covariates_agd")
agd_eos <- attr(jre_synthetic, "agd_eos")
covariates <- c("male", "age", "priorTumor")

# Baseline covariates --------------------------------------------------

cohort_levels <- c(
  "DFMO cohort", "Synthetic B-Carotene", "Actual B-Carotene"
)

cohort_data <- setNames(list(
  ipd_dfmo[, covariates, drop = FALSE],
  synthetic_covariates[, covariates, drop = FALSE],
  ipd_carotene[, covariates, drop = FALSE]
), cohort_levels)

cohort_col <- c(
  "DFMO cohort"           = "#3B556B",
  "Synthetic B-Carotene" = "#B66A4A",
  "Actual B-Carotene"    = "#2A7F78"
)
cohort_shape <- setNames(c(16, 17, 15), cohort_levels)
cohort_line <- setNames(
  c("solid", "longdash", "dotdash"), cohort_levels
)

plot_cov <- do.call(rbind, lapply(cohort_levels, function(g) {
  transform(cohort_data[[g]], cohort = g)
}))
plot_cov$cohort <- factor(plot_cov$cohort, levels = cohort_levels)

theme_publication <- theme_classic(
  base_size = 12, base_family = "sans"
) +
  theme(
    text = element_text(colour = "#26343D"),
    plot.title = element_text(
      face = "bold", size = 14, margin = margin(b = 12)
    ),
    plot.title.position = "plot",
    axis.title = element_text(size = 11.5),
    axis.title.x = element_text(margin = margin(t = 9)),
    axis.title.y = element_text(margin = margin(r = 9)),
    axis.text = element_text(size = 11, colour = "#46545D"),
    axis.line = element_line(colour = "#849198", linewidth = 0.35),
    axis.ticks = element_line(colour = "#849198", linewidth = 0.35),
    panel.grid.major.y = element_line(
      colour = "#E7EBED", linewidth = 0.3
    ),
    legend.position = "none",
    plot.margin = margin(12, 16, 12, 12),
    plot.background = element_rect(fill = "white", colour = NA)
  )

sex_plot <- data.frame(
  cohort = factor(cohort_levels, levels = cohort_levels),
  proportion = vapply(
    cohort_data, function(d) mean(d$male), numeric(1)
  )
)

p_sex <- ggplot(sex_plot, aes(proportion, cohort)) +
  geom_segment(
    aes(x = 0, xend = proportion, yend = cohort),
    colour = "#D5DDE1", linewidth = 0.7
  ) +
  geom_point(
    aes(colour = cohort, shape = cohort), size = 3.5
  ) +
  geom_text(
    aes(label = scales::percent(proportion, accuracy = 0.1)),
    nudge_x = 0.035, hjust = 0, size = 3.8,
    colour = "#26343D"
  ) +
  scale_colour_manual(values = cohort_col) +
  scale_shape_manual(values = cohort_shape) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25),
    labels = scales::label_percent(accuracy = 1),
    expand = expansion(mult = c(0, 0.04))
  ) +
  scale_y_discrete(
    limits = rev(cohort_levels),
    labels = setNames(c("DFMO", "Synthetic", "Actual"), cohort_levels),
    expand = expansion(add = 0.65)
  ) +
  labs(title = "A  Sex", x = "Male participants (%)", y = NULL) +
  theme_publication +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(
      colour = "#E7EBED", linewidth = 0.3
    )
  )

age_bw <- stats::bw.nrd0(ipd_carotene$age)

p_age <- ggplot(
  plot_cov, aes(age, colour = cohort, linetype = cohort)
) +
  geom_density(
    data = subset(plot_cov, cohort == "DFMO cohort"),
    bw = age_bw, adjust = 1.5, linewidth = 0.95) +
  geom_density(
    data = subset(plot_cov, cohort != "DFMO cohort"),
    bw = age_bw, adjust = 1, linewidth = 0.95) +
  scale_colour_manual(values = cohort_col) +
  scale_linetype_manual(values = cohort_line) +
  scale_x_continuous(
    breaks = scales::breaks_pretty(n = 5),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    title = "B  Age",
    x = "Age at enrollment (years)", y = "Density"
  ) +
  theme_publication

prior_levels <- c("1", "2", "3", "4", "5", "6-9", "10+")

prior_plot <- do.call(rbind, lapply(cohort_levels, function(g) {
  d <- cohort_data[[g]]
  group <- cut(
    d$priorTumor,
    breaks = c(0, 1, 2, 3, 4, 5, 9, Inf),
    labels = prior_levels,
    right = TRUE
  )
  data.frame(
    cohort = g,
    prior_group = prior_levels,
    proportion = as.numeric(table(group)) / nrow(d)
  )
}))
prior_plot$cohort <- factor(
  prior_plot$cohort, levels = cohort_levels
)
prior_plot$prior_group <- factor(
  prior_plot$prior_group, levels = prior_levels
)

p_prior <- ggplot(
  prior_plot, aes(prior_group, proportion, fill = cohort)
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.72, colour = "white", linewidth = 0.2
  ) +
  scale_fill_manual(values = cohort_col) +
  scale_y_continuous(
    labels = scales::label_percent(accuracy = 1),
    breaks = scales::breaks_pretty(n = 5),
    expand = expansion(mult = c(0, 0.1))
  ) +
  labs(
    title = "C  Previous tumors",
    x = "Number of previous tumors",
    y = "Participants (%)"
  ) +
  theme_publication

legend_data <- data.frame(
  cohort = factor(cohort_levels, levels = cohort_levels),
  y = c(3, 2, 1)
)

p_legend <- ggplot(legend_data, aes(y = y, colour = cohort)) +
  geom_segment(
    aes(x = 0.08, xend = 0.27, yend = y, linetype = cohort),
    linewidth = 0.95
  ) +
  geom_point(
    aes(x = 0.175, shape = cohort), size = 3.5
  ) +
  geom_text(
    aes(x = 0.34, label = cohort),
    hjust = 0, colour = "#26343D", size = 4.1
  ) +
  annotate(
    "text", x = 0.08, y = 4.05, label = "Cohort",
    hjust = 0, fontface = "bold", size = 4.7,
    colour = "#26343D"
  ) +
  scale_colour_manual(values = cohort_col) +
  scale_shape_manual(values = cohort_shape) +
  scale_linetype_manual(values = cohort_line) +
  coord_cartesian(
    xlim = c(0, 1), ylim = c(0.25, 4.65),
    expand = FALSE, clip = "off"
  ) +
  theme_void(base_family = "sans") +
  theme(
    legend.position = "none",
    plot.margin = margin(12, 16, 12, 12),
    plot.background = element_rect(fill = "white", colour = NA)
  )

p_cov <- patchwork::wrap_plots(
  p_sex, p_age, p_prior, p_legend,
  ncol = 2, nrow = 2,
  widths = c(1, 1), heights = c(1, 1)
)
if (interactive()) print(p_cov)

ggsave(
  outfile("covariates_three_cohorts_publication.pdf"), p_cov,
  device = grDevices::pdf,
  width = 9.6, height = 7.2, units = "in",
  family = "Helvetica", useDingbats = FALSE, bg = "white"
)

for (nm in c("DFMO", "actual", "synthetic")) {
  d <- switch(
    nm, DFMO = ipd_dfmo,
    actual = ipd_carotene, synthetic = synthetic_covariates
  )
  write_table(
    data.frame(variable = covariates, cor(d[, covariates])),
    paste0("correlation_", nm, ".csv")
  )
}

# Exposure duration ----------------------------------------------------

worlds <- jre_synthetic$data_agd
obs_p <- ipd_carotene$exposure_days[ipd_carotene$trt == 0]
sim_p <- worlds$exposure_days[worlds$do.trt == 0]
sim_d <- worlds$exposure_days[worlds$do.trt == 1]

exposure_plot_data <- rbind(
  data.frame(days = ipd_carotene$exposure_days, group = "observed_all"),
  data.frame(days = obs_p, group = "observed_placebo"),
  data.frame(days = sim_d, group = "jre_dfmo"),
  data.frame(days = sim_p, group = "jre_placebo")
)
exposure_plot_data$group <- factor(
  exposure_plot_data$group,
  levels = c("observed_all", "observed_placebo", "jre_dfmo", "jre_placebo")
)

legend_labels <- c(
  observed_placebo = "Actual: placebo arm",
  jre_placebo      = "JRE: all placebo",
  observed_all     = "Actual: both",
  jre_dfmo         = "JRE: all DFMO"
)
exposure_colours <- c(
  observed_all = "#2A7F62", observed_placebo = "#46B6F0",
  jre_dfmo = "#FC803D", jre_placebo = "#46B6F0"
)
exposure_lines <- c(
  observed_all = "solid", observed_placebo = "solid",
  jre_dfmo = "longdash", jre_placebo = "dashed"
)

p_exposure <- ggplot(
  exposure_plot_data,
  aes(x = days, group = group, colour = group, linetype = group)
) +
  geom_vline(
    xintercept = agd_eos, colour = "#A1A9AF",
    linetype = "dotted", linewidth = 0.36
  ) +
  geom_density(
    aes(y = after_stat(density) * 1000),
    bw = 91.25, linewidth = 0.76, key_glyph = "path"
  ) +
  annotate(
    "text", x = agd_eos - 25, y = Inf, label = "Administrative end",
    hjust = 1, vjust = 1.6, colour = "#687580", size = 3.4
  ) +
  scale_colour_manual(
    name = NULL, values = exposure_colours,
    breaks = names(legend_labels), labels = unname(legend_labels)
  ) +
  scale_linetype_manual(
    name = NULL, values = exposure_lines,
    breaks = names(legend_labels), labels = unname(legend_labels)
  ) +
  scale_x_continuous(breaks = scales::breaks_width(500)) +
  scale_y_continuous(
    labels = scales::label_number(accuracy = 0.1),
    expand = expansion(mult = c(0, 0.14))
  ) +
  coord_cartesian(xlim = c(0, agd_eos + 125)) +
  labs(x = "Exposure duration (days)", y = "Smoothed density (per 1,000 days)") +
  guides(
    colour = guide_legend(nrow = 2, byrow = TRUE),
    linetype = guide_legend(nrow = 2, byrow = TRUE)
  ) +
  theme_classic(base_size = 12, base_family = "sans") +
  theme(
    axis.title = element_text(size = 11, colour = "#34495E"),
    axis.title.x = element_text(margin = margin(t = 9)),
    axis.title.y = element_text(margin = margin(r = 9)),
    axis.text = element_text(size = 10.5, colour = "#53616C"),
    axis.line = element_line(colour = "#AEB7BE", linewidth = 0.35),
    axis.ticks = element_line(colour = "#AEB7BE", linewidth = 0.35),
    panel.grid.major.y = element_line(colour = "#E9EDF0", linewidth = 0.3),
    legend.position = "bottom",
    legend.text = element_text(size = 10, colour = "#34495E"),
    legend.key.width = grid::unit(1.5, "cm"),
    legend.key.height = grid::unit(0.45, "cm"),
    legend.background = element_blank(),
    legend.margin = margin(t = 8, b = 0),
    plot.margin = margin(12, 18, 10, 12)
  )

if (interactive()) print(p_exposure)
ggsave(
  outfile("exposure_density_overlay.pdf"),
  p_exposure, width = 8.6, height = 5, bg = "white"
)

# Baseline correlations ------------------------------------------------

corr_vars <- c("male", "age", "priorTumor")

heat_labels <- c(
  male = "Male\n(0/1)",
  age = "Age",
  priorTumor = "Previous\ntumors"
)

X_dfmo <- ipd_dfmo[, corr_vars, drop = FALSE]
X_carotene <- ipd_carotene[, corr_vars, drop = FALSE]

R_dfmo <- cor(X_dfmo, method = "pearson", use = "all.obs")
R_carotene <- cor(X_carotene, method = "pearson", use = "all.obs")

correlation_heatmap <- function(R, title, n) {

  d <- expand.grid(
    row = corr_vars,
    column = corr_vars,
    stringsAsFactors = FALSE
  )
  d$r <- as.vector(R)
  d$fill_r <- ifelse(d$row == d$column, NA_real_, d$r)
  d$text_colour <- ifelse(
    d$row != d$column & abs(d$r) > 0.55,
    "white", "#253746"
  )

  ggplot(d, aes(column, row)) +
    geom_tile(
      aes(fill = fill_r),
      colour = "white", linewidth = 1.2
    ) +
    geom_text(
      aes(label = sprintf("%.3f", r), colour = text_colour),
      size = 4.5, fontface = "bold"
    ) +
    scale_colour_identity() +
    scale_fill_gradient2(
      low = "#B66A4A",
      mid = "#FAFAF7",
      high = "#2A7F62",
      midpoint = 0,
      limits = c(-1, 1),
      breaks = c(-1, -0.5, 0, 0.5, 1),
      na.value = "#ECEFF1",
      name = "Pearson's coefficient",
      guide = guide_colourbar(
        direction = "horizontal",
        title.position = "top",
        barwidth = grid::unit(6, "cm"),
        barheight = grid::unit(0.3, "cm")
      )
    ) +
    scale_x_discrete(
      limits = corr_vars,
      labels = heat_labels,
      expand = expansion(add = 0)
    ) +
    scale_y_discrete(
      limits = rev(corr_vars),
      labels = heat_labels,
      expand = expansion(add = 0)
    ) +
    coord_fixed() +
    labs(
      title = title,
      subtitle = paste0(
        "N = ", format(n, big.mark = ",")
      ),
      x = NULL, y = NULL
    ) +
    theme_minimal(base_size = 12, base_family = "sans") +
    theme(
      panel.grid = element_blank(),
      axis.text = element_text(colour = "#34495E", size = 11),
      plot.title = element_text(
        face = "bold", size = 13, colour = "#253746"
      ),
      plot.subtitle = element_text(
        size = 10, colour = "#687580", margin = margin(b = 10)
      ),
      legend.position = "bottom",
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 9),
      plot.margin = margin(8, 12, 8, 12)
    )
}

p_dfmo_cor <- correlation_heatmap(
  R_dfmo, "A  DFMO trial", nrow(X_dfmo)
)

p_carotene_cor <- correlation_heatmap(
  R_carotene, "B  Beta-carotene trial", nrow(X_carotene)
)

p_correlation <- (
  wrap_plots(
    p_dfmo_cor, p_carotene_cor,
    ncol = 2, guides = "collect"
  ) +
    plot_annotation(
      theme = theme(
        plot.title = element_text(
          face = "bold", size = 16, colour = "#253746"
        ),
        plot.caption = element_text(
          size = 9, colour = "#687580", hjust = 0
        )
      )
    )
) & theme(legend.position = "bottom")

if (interactive()) print(p_correlation)

ggsave(
  outfile("correlation_transportability.pdf"),
  p_correlation, width = 9.5, height = 5.5, bg = "white"
)
