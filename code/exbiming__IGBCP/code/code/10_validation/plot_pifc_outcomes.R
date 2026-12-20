#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
  library(svglite)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: Rscript plot_pifc_outcomes.R NEW_OUTPUT_DIRECTORY")
output_dir <- args[[1]]
if (file.exists(output_dir) || !dir.create(output_dir, recursive = TRUE)) {
  stop("Choose a new output directory.")
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
root <- normalizePath(file.path(dirname(script), "../.."))
inputs <- file.path(root, "results", "pifc_validation")
font <- if ("Arial" %in% systemfonts::system_fonts()$family) "Arial" else systemfonts::font_info("sans")$family[[1]]

source_path <- file.path(inputs, "pifc_balanced_confusion_matrix_long.tsv")
validated <- read.delim(file.path(inputs, "validated_pifc_plot_counts.tsv"), sep = "\t", stringsAsFactors = FALSE)
if (nrow(validated) != 1 || validated$positive_n != 1000 || validated$negative_n != 1000) {
  stop("Missing independently audited 1000-pair outcome counts.", call. = FALSE)
}
confusion <- read.delim(source_path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
required_cols <- c("expected_label", "called_label", "query_n")
if (!all(required_cols %in% names(confusion)) || any(!stats::complete.cases(confusion[, required_cols]))) {
  stop("The confusion table is incomplete.", call. = FALSE)
}

positive <- confusion[confusion$expected_label != "negative", , drop = FALSE]
negative <- confusion[confusion$expected_label == "negative", , drop = FALSE]

positive_expected <- sum(positive$query_n[positive$called_label == positive$expected_label])
positive_unexpected <- sum(
  positive$query_n[positive$called_label != "no_call" & positive$called_label != positive$expected_label]
)
positive_no_call <- sum(positive$query_n[positive$called_label == "no_call"])
negative_unexpected <- sum(negative$query_n[negative$called_label != "no_call"])
negative_no_call <- sum(negative$query_n[negative$called_label == "no_call"])

if (!identical(
  as.integer(c(positive_expected, positive_unexpected, positive_no_call, negative_unexpected, negative_no_call)),
  as.integer(c(validated$positive_expected_n, validated$positive_incorrect_n,
    validated$positive_no_call_n, validated$negative_incorrect_n, validated$negative_no_call_n))
)) {
  stop("The pIFC plot outcome counts differ from the published results.", call. = FALSE)
}
if (sum(positive$query_n) != 1000 || sum(negative$query_n) != 1000) {
  stop("The pIFC plot requires 1000 projected positives and 1000 matched negatives.", call. = FALSE)
}

summary_df <- data.frame(
  cohort = rep(c("pIFC-positive IDRs", "pIFC-negative IDRs"), each = 3),
  cohort_x = rep(c(1.025, 1.675), each = 3),
  outcome = rep(c("Expected", "Incorrect", "No call"), 2),
  query_n = c(positive_expected, positive_unexpected, positive_no_call, 0, negative_unexpected, negative_no_call),
  cohort_n = 1000,
  stringsAsFactors = FALSE
)
summary_df$cohort <- factor(
  summary_df$cohort,
  levels = c("pIFC-positive IDRs", "pIFC-negative IDRs")
)
summary_df$outcome <- factor(
  summary_df$outcome,
  levels = c("Expected", "Incorrect", "No call")
)
summary_df$percent <- 100 * summary_df$query_n / summary_df$cohort_n
summary_df <- summary_df[order(summary_df$cohort, summary_df$outcome), , drop = FALSE]
summary_df <- do.call(
  rbind,
  lapply(levels(summary_df$cohort), function(cohort_name) {
    x <- summary_df[summary_df$cohort == cohort_name, , drop = FALSE]
    x <- x[order(x$outcome), , drop = FALSE]
    x$ymax <- cumsum(x$percent)
    x$ymin <- x$ymax - x$percent
    x$ymid <- (x$ymin + x$ymax) / 2
    x
  })
)
rownames(summary_df) <- NULL

bar_width <- 0.322
summary_df$bar_xmin <- summary_df$cohort_x - bar_width / 2
summary_df$bar_xmax <- summary_df$cohort_x + bar_width / 2
summary_df$label <- sprintf("%.2f%%", summary_df$percent)

if (any(abs(tapply(summary_df$percent, summary_df$cohort, sum) - 100) > 1e-10)) {
  stop("The pIFC plot percentages do not sum to 100% within both cohorts.", call. = FALSE)
}

write.table(
  summary_df[, c(
    "cohort", "cohort_x", "outcome", "query_n", "cohort_n", "percent",
    "ymin", "ymax", "ymid", "bar_xmin", "bar_xmax"
  )],
  file.path(output_dir, "pifc_outcomes_plot_data.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

neutral_ink <- "#111111"
outcome_colors <- c(
  "Expected" = "#6295B8",
  "Incorrect" = "#D18A7C",
  "No call" = "#E9ECEF"
)
bar_border <- "#4A5054"

bars <- unique(summary_df[, c("cohort", "cohort_x", "bar_xmin", "bar_xmax")])
inside_labels <- summary_df[summary_df$query_n > 0 & summary_df$percent >= 10, , drop = FALSE]
small_labels <- summary_df[summary_df$query_n > 0 & summary_df$percent < 10, , drop = FALSE]
small_labels$label_side <- ifelse(
  small_labels$cohort == "pIFC-positive IDRs", "right", "left"
)
small_labels$leader_xstart <- ifelse(
  small_labels$label_side == "right", small_labels$bar_xmax, small_labels$bar_xmin
)
small_labels$leader_xend <- small_labels$leader_xstart + ifelse(
  small_labels$label_side == "right", 0.050, -0.050
)
small_labels$label_x <- small_labels$leader_xstart + ifelse(
  small_labels$label_side == "right", 0.075, -0.075
)
small_labels$label_hjust <- ifelse(small_labels$label_side == "right", 0, 1)
small_labels$label_y <- small_labels$ymax + 4.0
small_labels$leader_yend <- small_labels$label_y - 1.2

boundaries <- summary_df[
  summary_df$query_n > 0 & summary_df$outcome != "No call" &
    summary_df$ymax > 0 & summary_df$ymax < 100,
  , drop = FALSE
]

p <- ggplot() +
  geom_rect(
    data = summary_df[summary_df$query_n > 0, , drop = FALSE],
    aes(xmin = bar_xmin, xmax = bar_xmax, ymin = ymin, ymax = ymax, fill = outcome),
    color = NA
  ) +
  geom_rect(
    data = bars,
    aes(xmin = bar_xmin, xmax = bar_xmax, ymin = 0, ymax = 100),
    fill = NA, color = bar_border, linewidth = 0.50
  ) +
  geom_segment(
    data = boundaries,
    aes(x = bar_xmin, xend = bar_xmax, y = ymax, yend = ymax),
    color = bar_border, linewidth = 0.45
  ) +
  geom_segment(
    data = small_labels,
    aes(x = leader_xstart, y = ymid, xend = leader_xend, yend = leader_yend),
    color = neutral_ink, linewidth = 0.45
  ) +
  geom_text(
    data = inside_labels,
    aes(x = cohort_x, y = ymid, label = label),
    family = font, fontface = "bold", size = 2.75, color = neutral_ink
  ) +
  geom_text(
    data = small_labels,
    aes(x = label_x, y = label_y, label = label, hjust = label_hjust),
    vjust = 0.5, family = font, fontface = "bold",
    size = 2.75, color = neutral_ink
  ) +
  scale_x_continuous(
    limits = c(0.60, 2.10), breaks = bars$cohort_x,
    labels = c("pIFC-positive IDRs", "pIFC-negative IDRs"),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_continuous(
    limits = c(0, 100), breaks = seq(0, 100, 20),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_fill_manual(
    values = outcome_colors,
    breaks = c("Expected", "Incorrect", "No call"),
    drop = FALSE,
    name = "pIFC assignment"
  ) +
  labs(x = NULL, y = "IDRs (%)") +
  guides(
    fill = guide_legend(
      direction = "vertical", title.position = "top", title.hjust = 0,
      keywidth = unit(13, "pt"), keyheight = unit(9, "pt"), byrow = TRUE
    )
  ) +
  theme_classic(base_family = font, base_size = 9) +
  theme(
    text = element_text(family = font, color = neutral_ink),
    axis.title.y = element_text(face = "bold", size = 10.5, margin = margin(r = 7)),
    axis.text.x = element_text(size = 9.7, color = neutral_ink, margin = margin(t = 6)),
    axis.text.y = element_text(size = 8.9, color = neutral_ink),
    axis.line = element_line(color = neutral_ink, linewidth = 0.72),
    axis.ticks = element_line(color = neutral_ink, linewidth = 0.62),
    panel.grid.major.y = element_line(color = "#D8DDE0", linewidth = 0.42),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.direction = "vertical",
    legend.box = "vertical",
    legend.box.just = "left",
    legend.justification = "center",
    legend.title = element_text(face = "bold", size = 9.4, hjust = 0, margin = margin(b = 4, l = 0.6)),
    legend.text = element_text(size = 9.4, color = neutral_ink),
    legend.key.spacing.y = unit(4, "pt"),
    legend.spacing.y = unit(5, "pt"),
    legend.margin = margin(t = 0, r = 0, b = 0, l = 8),
    legend.key = element_rect(fill = "transparent", color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    panel.background = element_rect(fill = "transparent", color = NA),
    plot.background = element_rect(fill = "transparent", color = NA),
    plot.margin = margin(7, 6, 5, 5)
  )

output_width_in <- 4.80
output_height_in <- 3.45
svg_path <- file.path(output_dir, "pifc_outcomes.svg")

svglite::svglite(
  filename = svg_path,
  width = output_width_in,
  height = output_height_in,
  bg = "transparent",
  system_fonts = list(sans = font)
)
print(p)
invisible(dev.off())

svg_lines <- readLines(svg_path, warn = FALSE, encoding = "UTF-8")

# Move only the rendered Y-axis title 7 pt to the right. Post-layout
# translation preserves the calibrated bar and category geometry.
y_title_idx <- grep(">IDRs \\(%\\)</text>", svg_lines)
if (length(y_title_idx) != 1) {
  stop("Unable to identify the rendered Y-axis title.", call. = FALSE)
}
y_title_match <- regexec("translate\\(([0-9.]+),", svg_lines[[y_title_idx]])
y_title_parts <- regmatches(svg_lines[[y_title_idx]], y_title_match)[[1]]
if (length(y_title_parts) != 2) {
  stop("Unable to parse the rendered Y-axis title position.", call. = FALSE)
}
y_title_x_before <- as.numeric(y_title_parts[[2]])
y_title_x_after <- y_title_x_before + 7
svg_lines[[y_title_idx]] <- sub(
  "translate\\([0-9.]+,",
  sprintf("translate(%.2f,", y_title_x_after),
  svg_lines[[y_title_idx]]
)
writeLines(svg_lines, svg_path, useBytes = TRUE)

message("Wrote ", svg_path)
