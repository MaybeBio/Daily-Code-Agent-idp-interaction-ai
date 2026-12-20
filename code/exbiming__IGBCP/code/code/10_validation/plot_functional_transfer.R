#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
  library(svglite)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: Rscript plot_functional_transfer.R NEW_OUTPUT_DIRECTORY")
output_dir <- args[[1]]
if (file.exists(output_dir) || !dir.create(output_dir, recursive = TRUE)) {
  stop("Choose a new output directory.")
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
root <- normalizePath(file.path(dirname(script), "../.."))
inputs <- file.path(root, "results", "functional_validation")
font <- if ("Arial" %in% systemfonts::system_fonts()$family) "Arial" else systemfonts::font_info("sans")$family[[1]]

source_path <- file.path(inputs, "source_cluster_function_metrics.tsv")
uniform_source_path <- file.path(inputs, "source_random_baseline_comparison.tsv")
metrics <- read.delim(source_path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
uniform_metrics <- read.delim(
  uniform_source_path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE
)

sources <- read.delim(file.path(root, "data/validation/native_sources.tsv"))
wanted <- data.frame(
  stratum = sources$species,
  mode = "cross_global",
  display_name = sub("^(.).* ", "\\1. ", sources$scientific_name),
  source_group = "Cross-species sources",
  y = rev(seq_len(nrow(sources)))
)

selected <- metrics[
  metrics$stratum_type == "species" &
    metrics$topk == 3 &
    metrics$namespace == "combined",
  , drop = FALSE
]
selected <- merge(wanted, selected, by = c("stratum", "mode"), all.x = TRUE, sort = FALSE)
selected <- selected[match(wanted$stratum, selected$stratum), , drop = FALSE]

uniform_selected <- uniform_metrics[
  uniform_metrics$stratum_type == "species" &
    uniform_metrics$topk == 3 &
    uniform_metrics$namespace == "combined",
  , drop = FALSE
]
uniform_selected <- merge(
  wanted[, c("stratum", "mode")], uniform_selected,
  by = c("stratum", "mode"), all.x = TRUE, sort = FALSE
)
uniform_selected <- uniform_selected[match(wanted$stratum, uniform_selected$stratum), , drop = FALSE]

required_cols <- c(
  "evaluable_query_n", "hit_n", "observed_concordance", "bootstrap_95ci_low",
  "bootstrap_95ci_high"
)
if (nrow(selected) != 3 || any(!stats::complete.cases(selected[, required_cols]))) {
  stop("The functional transfer plot requires three complete source-level top-three combined rows.", call. = FALSE)
}
uniform_required_cols <- c(
  "uniform_all_cluster_random_expected_concordance",
  "observed_minus_uniform_random",
  "uniform_delta_bootstrap_95ci_low",
  "uniform_delta_bootstrap_95ci_high"
)
if (nrow(uniform_selected) != 3 ||
    any(!stats::complete.cases(uniform_selected[, uniform_required_cols]))) {
  stop("The functional transfer plot requires three complete uniform-random source rows.", call. = FALSE)
}

if (any(selected$bootstrap_95ci_low < 0 | selected$bootstrap_95ci_high > 1 |
        selected$bootstrap_95ci_low > selected$bootstrap_95ci_high) ||
    any(uniform_selected$uniform_delta_bootstrap_95ci_low >
        uniform_selected$uniform_delta_bootstrap_95ci_high)) {
  stop("The functional transfer plot confidence interval bounds are invalid.", call. = FALSE)
}

selected$uniform_all_cluster_random_expected_concordance <-
  uniform_selected$uniform_all_cluster_random_expected_concordance
selected$observed_minus_uniform_random <- uniform_selected$observed_minus_uniform_random
selected$uniform_delta_bootstrap_95ci_low <-
  uniform_selected$uniform_delta_bootstrap_95ci_low
selected$uniform_delta_bootstrap_95ci_high <-
  uniform_selected$uniform_delta_bootstrap_95ci_high

selected$observed_percent <- 100 * selected$observed_concordance
selected$ci_low_percent <- 100 * selected$bootstrap_95ci_low
selected$ci_high_percent <- 100 * selected$bootstrap_95ci_high
selected$random_percent <- 100 * selected$uniform_all_cluster_random_expected_concordance
selected$observed_label <- sprintf("%.1f%%", selected$observed_percent)
# In the rendered 5.90-inch panel, the right vertex of the 3.5-size open
# diamond lies approximately 1.73 percentage points to the right of its
# center. Start the connector there so it meets, rather than crosses, the
# diamond outline.
diamond_right_offset_percent <- 1.73
selected$connector_start_percent <- selected$random_percent + diamond_right_offset_percent

pooled_n <- sum(selected$evaluable_query_n)
pooled_hits <- sum(selected$hit_n)
pooled_observed <- pooled_hits / pooled_n
pooled_random <- weighted.mean(
  selected$uniform_all_cluster_random_expected_concordance,
  selected$evaluable_query_n
)

plot_data <- selected[, c(
  "source_group", "stratum", "display_name", "mode", "topk", "namespace",
  "evaluable_query_n", "hit_n", "observed_concordance", "bootstrap_95ci_low",
  "bootstrap_95ci_high", "uniform_all_cluster_random_expected_concordance",
  "observed_minus_uniform_random", "uniform_delta_bootstrap_95ci_low",
  "uniform_delta_bootstrap_95ci_high"
)]
write.table(
  plot_data,
  file.path(output_dir, "functional_transfer_plot_data.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

pooled_data <- data.frame(
  query_n = pooled_n,
  hit_n = pooled_hits,
  observed_concordance = pooled_observed,
  uniform_all_cluster_random_expected_concordance = pooled_random,
  stringsAsFactors = FALSE
)
write.table(
  pooled_data,
  file.path(output_dir, "functional_transfer_pooled.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

neutral_ink <- "#111111"
connector <- "#A6ADB1"
observed_color <- "#6295B8"
random_color <- "#444B50"

axis_labels <- wanted$display_name

observed_legend <- data.frame(
  x = selected$observed_percent,
  y = selected$y,
  series = "Observed"
)
random_legend <- data.frame(
  x = selected$random_percent,
  y = selected$y,
  series = "Uniform random"
)

p <- ggplot(selected, aes(y = y)) +
  geom_segment(
    aes(x = connector_start_percent, xend = observed_percent, yend = y),
    linewidth = 1.05, color = connector, lineend = "round"
  ) +
  geom_segment(
    aes(x = ci_low_percent, xend = ci_high_percent, yend = y),
    linewidth = 1.00, color = observed_color, lineend = "round"
  ) +
  geom_segment(
    aes(x = ci_low_percent, xend = ci_low_percent, y = y - 0.12, yend = y + 0.12),
    linewidth = 0.68, color = observed_color
  ) +
  geom_segment(
    aes(x = ci_high_percent, xend = ci_high_percent, y = y - 0.12, yend = y + 0.12),
    linewidth = 0.68, color = observed_color
  ) +
  geom_point(
    data = observed_legend,
    aes(x = x, y = y, shape = series),
    size = 3.55, stroke = 1.0, color = observed_color
  ) +
  geom_point(
    data = random_legend,
    aes(x = x, y = y, shape = series),
    size = 3.5, stroke = 1.2, color = random_color, fill = "transparent"
  ) +
  geom_text(
    aes(x = ci_high_percent + 1.7, label = observed_label),
    hjust = 0, vjust = 0.5, family = font, fontface = "bold",
    size = 3.15, color = neutral_ink
  ) +
  scale_x_continuous(
    limits = c(0, 100), breaks = seq(0, 100, 20),
    expand = expansion(mult = c(0, 0.012))
  ) +
  scale_y_continuous(
    limits = c(0.5, 3.5), breaks = selected$y, labels = axis_labels,
    expand = expansion(mult = c(0, 0))
  ) +
  scale_shape_manual(
    values = c("Observed" = 16, "Uniform random" = 23),
    breaks = c("Uniform random", "Observed"),
    name = NULL,
    guide = guide_legend(
      direction = "horizontal",
      override.aes = list(
        size = c(3.05, 3.45),
        color = c(random_color, observed_color),
        fill = c("transparent", observed_color),
        stroke = c(1.2, 1.0)
      )
    )
  ) +
  labs(x = "Functional recovery in top-3 neighbors (%)", y = NULL) +
  theme_classic(base_family = font, base_size = 9) +
  theme(
    text = element_text(family = font, color = neutral_ink),
    axis.title.x = element_text(face = "bold", size = 10.5, margin = margin(t = 7)),
    axis.text.x = element_text(size = 8.9, color = neutral_ink),
    axis.text.y = element_text(face = "italic", size = 9.6, color = neutral_ink, margin = margin(r = 7)),
    axis.line = element_line(color = neutral_ink, linewidth = 0.72),
    axis.ticks = element_line(color = neutral_ink, linewidth = 0.62),
    panel.grid.major.x = element_line(color = "#D8DDE0", linewidth = 0.42),
    panel.grid.minor = element_blank(),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.justification = "center",
    legend.text = element_text(size = 9.4, color = neutral_ink),
    legend.key.width = unit(16, "pt"),
    legend.key.height = unit(12, "pt"),
    legend.spacing.x = unit(8, "pt"),
    # Shift the legend contents downward by exactly 5 pt while preserving the
    # legend box's total vertical allocation (5 + -2 = the original 3 pt).
    legend.margin = margin(t = 5, r = 0, b = -2, l = 0),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.key = element_rect(fill = "transparent", color = NA),
    panel.background = element_rect(fill = "transparent", color = NA),
    plot.background = element_rect(fill = "transparent", color = NA),
    plot.margin = margin(2, 8, 5, 5)
  )

output_width_in <- 5.90
output_height_in <- 3.45
svg_path <- file.path(output_dir, "functional_transfer.svg")

svglite::svglite(
  filename = svg_path,
  width = output_width_in,
  height = output_height_in,
  bg = "transparent",
  system_fonts = list(sans = font)
)
print(p)
invisible(dev.off())

message("Wrote ", svg_path)
