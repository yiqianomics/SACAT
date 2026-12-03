#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
})

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]])
study_dir <- dirname(dirname(normalizePath(script)))
table_dir <- Sys.getenv("SACAT_SIMULATION_TABLES", file.path(study_dir, "tables"))
figure_dir <- Sys.getenv("SACAT_SIMULATION_FIGURES", file.path(study_dir, "figures"))
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

methods <- c("SACAT", "ZINQ", "MaAsLin 3", "ANCOM-BC2", "DESeq2", "edgeR",
             "LinDA", "corncob", "metagenomeSeq")
colors <- setNames(c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#56B4E9",
                     "#882255", "#A48E00", "#222222", "#777777"), methods)
shapes <- setNames(c(16, 17, 15, 18, 3, 0, 8, 1, 4), methods)
lines <- setNames(c(rep("solid", 3), rep("dashed", 6)), methods)
format_groups <- function(data) {
    data[, method := factor(method, levels = methods)]
    data[, covariate := factor(covariate, levels = c("without_covariate", "with_covariate"),
                               labels = c("Without covariate", "With covariate"))]
    data
}
theme_study <- theme_bw(base_size = 9, base_family = "serif") + theme(
    panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "#DAE0E3", linewidth = .25),
    panel.border = element_rect(colour = "#A6ADB0", linewidth = .3),
    strip.background = element_rect(fill = "#EEF1F3", colour = "#C8CFD2", linewidth = .3),
    strip.text = element_text(face = "bold", size = 9),
    axis.text = element_text(colour = "#333333", size = 8),
    legend.position = "bottom", legend.title = element_blank(),
    legend.text = element_text(size = 8.5), legend.key.width = grid::unit(1.1, "lines"),
    legend.key.height = grid::unit(.8, "lines"), legend.box.spacing = grid::unit(2, "pt"),
    panel.spacing = grid::unit(6, "pt"), plot.margin = margin(4, 5, 4, 5)
)
method_scales <- function(legend_rows) {
    guide <- guide_legend(nrow = legend_rows, byrow = TRUE)
    list(scale_color_manual(values = colors), scale_shape_manual(values = shapes),
         scale_linetype_manual(values = lines),
         guides(colour = guide, shape = guide, linetype = guide))
}
save_plot <- function(name, plot, width, height) {
    ggsave(file.path(figure_dir, name), plot = plot, device = grDevices::cairo_pdf,
           width = width, height = height, units = "in", family = "serif")
}

results <- format_groups(fread(file.path(table_dir, "setting_summary.csv")))
mechanism <- results[run == "base" & n_per_group == 80L &
    scenario %in% c("observed_prevalence_only", "structural_matched_prevalence") &
    ((method == "SACAT" & component == "structural_absence") |
     (method %in% c("ZINQ", "MaAsLin 3") & component == "observed_prevalence"))]
mechanism[, scenario := factor(scenario,
    levels = c("observed_prevalence_only", "structural_matched_prevalence"),
    labels = c("Detection difference\n(SA unchanged)", "SA probability reduction\n(detection matched)"))]
mechanism_plot <- ggplot(mechanism, aes(effect_parameter, calibrated_bh_designated_rejection,
                                        color = method, shape = method, linetype = method)) +
    geom_line(linewidth = .54) + geom_point(size = 1.75) +
    facet_grid(covariate ~ scenario, scales = "free_x") + method_scales(1) + theme_study +
    scale_y_continuous(breaks = seq(0, 1, .25), limits = c(0, 1)) +
    labs(x = "Probability difference", y = "Target rejection probability")
save_plot("mechanism_separation.pdf", mechanism_plot, 6.65, 4.25)

joint <- results[run == "joint" & n_per_group == 80L & effect_index > 0L & primary_comparison]
pairs <- unique(joint[order(effect_index), .(effect_index, structural_difference, abundance_log_effect)])
joint[, effect := factor(effect_index, levels = pairs$effect_index,
                         labels = sprintf("%.2f\n%.2f", pairs$structural_difference,
                                          pairs$abundance_log_effect))]
joint_plot <- function(metric, y_label, upper) {
    ggplot(joint, aes(effect, .data[[metric]], color = method, shape = method,
                      linetype = method, group = method)) +
        geom_line(linewidth = .50) + geom_point(size = 1.65) +
        facet_grid(. ~ covariate) + method_scales(2) + theme_study +
        scale_y_continuous(limits = c(0, upper), breaks = scales::breaks_pretty(5)) +
        labs(x = "Joint effect magnitude (SA / RA)", y = y_label)
}
power_plot <- joint_plot("calibrated_bh_power", "Power under joint effects", 1)
save_plot("power.pdf", power_plot, 6.65, 3.35)
upper <- min(1, max(.10, max(joint$raw_bh_fdr) * 1.08))
fdr_plot <- joint_plot("raw_bh_fdr", "False discovery rate", upper) +
    geom_hline(yintercept = .05, linetype = "dotted", color = "#555555", linewidth = .38)
save_plot("fdr.pdf", fdr_plot, 6.65, 3.35)

nulls <- format_groups(fread(file.path(table_dir, "type1_error.csv")))
primary <- unique(results[run == "joint" & primary_comparison, .(method, component)])
joint_null <- merge(nulls[run == "joint"], primary, by = c("method", "component"))
joint_null[, `:=`(lower = pmax(0, type1_error - 1.96 * monte_carlo_se),
                 upper = pmin(1, type1_error + 1.96 * monte_carlo_se))]
names_axis <- setNames(c("SACAT omnibus", "ZINQ joint", "MaAsLin 3 joint", methods[4:9]), methods)
type1_plot <- ggplot(mapping = aes(type1_error, method, color = method, shape = method)) +
    geom_vline(xintercept = .05, linetype = "dotted", color = "#555555", linewidth = .38) +
    geom_errorbar(aes(xmin = lower, xmax = upper), orientation = "y", width = .22, linewidth = .4) +
    geom_point(size = 1.65) + facet_grid(. ~ covariate) +
    scale_y_discrete(limits = rev(methods), labels = names_axis) +
    scale_x_continuous(limits = c(0, min(1, max(.10, max(joint_null$upper) * 1.04))),
                       breaks = scales::breaks_pretty(4)) +
    scale_color_manual(values = colors) + scale_shape_manual(values = shapes) + theme_study +
    theme(legend.position = "none", panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = "#DAE0E3", linewidth = .25)) +
    labs(x = "Global-null Type I error (raw p < 0.05)", y = NULL)
for (size in sort(unique(joint_null$n_per_group))) {
    type1_plot$data <- joint_null[n_per_group == size]
    save_plot(sprintf("type1_error_%d_%d.pdf", size, size), type1_plot, 6.65, 2.7)
}
