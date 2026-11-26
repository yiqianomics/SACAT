# Run the seven real-data analyses and create their standard tables and figures.

options(stringsAsFactors = FALSE, warn = 1)

locate_analysis_directory <- function() {
    file_argument <- grep("^--file=", commandArgs(trailingOnly = FALSE),
                          value = TRUE)
    if (length(file_argument) == 1L) {
        script_path <- sub("^--file=", "", file_argument)
        return(dirname(normalizePath(script_path)))
    }
    search_paths <- unique(c(
        getwd(),
        file.path(getwd(), "Analysis", "RealDataAnalysis")
    ))
    search_paths <- unique(vapply(
        search_paths, normalizePath, character(1), mustWork = FALSE
    ))
    matches <- search_paths[
        file.exists(file.path(search_paths, "analysis.R"))
    ]
    if (length(matches) != 1L) {
        stop("Could not identify the RealDataAnalysis directory.", call. = FALSE)
    }
    normalizePath(matches[[1L]])
}

analysis_directory <- locate_analysis_directory()
arguments <- commandArgs(trailingOnly = TRUE)
plot_only <- "--plot-only" %in% arguments
dataset_arguments <- grep("^--dataset=", arguments, value = TRUE)
unknown_arguments <- setdiff(
    arguments, c("--plot-only", dataset_arguments)
)
if (length(unknown_arguments)) {
    stop(
        sprintf("Unknown argument: %s", unknown_arguments[[1L]]),
        call. = FALSE
    )
}

local_library <- file.path(analysis_directory, "R_lib")
if (dir.exists(local_library)) {
    .libPaths(c(normalizePath(local_library), .libPaths()))
}

plot_packages <- c("ggplot2", "tidyr", "patchwork")
analysis_packages <- c(
    "SACAT", "maaslin3", "ZINQ", "ANCOMBC", "MicrobiomeStat",
    "corncob", "edgeR", "DESeq2", "metagenomeSeq", "Biobase"
)
required_packages <- if (plot_only) {
    plot_packages
} else {
    c(analysis_packages, plot_packages)
}
missing_packages <- required_packages[!vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
)]
if (length(missing_packages)) {
    stop(
        sprintf("Required R packages are unavailable: %s",
                paste(missing_packages, collapse = ", ")),
        call. = FALSE
    )
}
if (!plot_only && utils::packageVersion("SACAT") < "0.7.1") {
    stop("SACAT 0.7.1 or later is required.", call. = FALSE)
}

method_order <- c(
    "SACAT structural absence",
    "SACAT present-conditional abundance",
    "SACAT combined",
    "MaAsLin3 prevalence",
    "MaAsLin3 abundance",
    "MaAsLin3 combined",
    "ZINQ prevalence",
    "ZINQ abundance",
    "ZINQ combined",
    "ANCOM-BC2",
    "LinDA",
    "corncob",
    "edgeR",
    "DESeq2",
    "metagenomeSeq"
)

method_information <- data.frame(
    method = method_order,
    family = c(
        rep("SACAT", 3L), rep("MaAsLin3", 3L), rep("ZINQ", 3L),
        "ANCOM-BC2", "LinDA", "corncob", "edgeR", "DESeq2",
        "metagenomeSeq"
    ),
    component = c(
        "structural absence", "present-conditional abundance", "combined",
        "prevalence", "abundance", "combined",
        "prevalence", "abundance", "combined",
        rep("differential abundance", 6L)
    ),
    stringsAsFactors = FALSE
)

dataset_configurations <- list(
    crc_baxter = list(
        dataset_id = "crc_baxter",
        output_prefix = "baxter_crc",
        input_file = "crc_baxter_sacat_input.rds",
        reference = "H",
        comparison = "CRC",
        covariates = c("age_z", "sex"),
        seed = 20260821L
    ),
    cdi_schubert = list(
        dataset_id = "cdi_schubert",
        output_prefix = "schubert_cdi",
        input_file = "cdi_schubert_sacat_input.rds",
        reference = "H",
        comparison = "CDI",
        covariates = c("age_z", "sex", "antibiotics_3mo"),
        seed = 20260822L
    ),
    gems_pediatric_diarrhea = list(
        dataset_id = "gems_pediatric_diarrhea",
        output_prefix = "gems_pediatric_diarrhea",
        input_file = "gems_pediatric_diarrhea_sacat_input.rds",
        reference = "Control",
        comparison = "MSD",
        covariates = c("age_z", "country"),
        seed = 20260823L
    ),
    korean_hypertension = list(
        dataset_id = "korean_hypertension",
        output_prefix = "korean_hypertension",
        input_file = "korean_hypertension_sacat_input.rds",
        reference = "Normotension",
        comparison = "Hypertension",
        covariates = c("age_z", "sex", "bmi_z"),
        seed = 20260827L,
        plot_labels = c("Normal BP", "High BP")
    ),
    microbiomehd_zupancic_obesity = list(
        dataset_id = "microbiomehd_zupancic_obesity",
        output_prefix = "microbiomehd_zupancic_obesity",
        input_file = "microbiomehd_zupancic_obesity_sacat_input.rds",
        reference = "H",
        comparison = "OB",
        covariates = "sex",
        seed = 20260829L
    ),
    qiita_1939_pediatric_crohn = list(
        dataset_id = "qiita_1939_pediatric_crohn",
        output_prefix = "qiita_1939_pediatric_crohn",
        input_file = "qiita_1939_pediatric_crohn_sacat_input.rds",
        reference = "Control",
        comparison = "Crohn",
        covariates = c("age_z", "sex"),
        seed = 20260838L
    ),
    ravel_vaginal_ethnicity = list(
        dataset_id = "ravel_vaginal_ethnicity",
        output_prefix = "ravel_vaginal_ethnicity",
        input_file = "ravel_vaginal_ethnicity_sacat_input.rds",
        reference = "White",
        comparison = "Black",
        covariates = character(),
        seed = 20260839L
    )
)

align_numeric <- function(values, taxa) {
    output <- stats::setNames(rep(NA_real_, length(taxa)), taxa)
    if (is.null(values)) return(output)
    value_names <- names(values)
    values <- suppressWarnings(as.numeric(values))
    if (is.null(value_names)) {
        if (length(values) == length(taxa)) output[] <- values
        return(output)
    }
    shared <- intersect(taxa, value_names)
    output[shared] <- values[match(shared, value_names)]
    output
}

align_logical <- function(values, taxa, default = FALSE) {
    output <- stats::setNames(rep(default, length(taxa)), taxa)
    if (is.null(values)) return(output)
    value_names <- names(values)
    values <- as.logical(values)
    if (is.null(value_names)) {
        if (length(values) == length(taxa)) output[] <- values
        return(output)
    }
    shared <- intersect(taxa, value_names)
    output[shared] <- values[match(shared, value_names)]
    output
}

align_character <- function(values, taxa, default = "not available") {
    output <- stats::setNames(rep(default, length(taxa)), taxa)
    if (is.null(values)) return(output)
    value_names <- names(values)
    values <- as.character(values)
    if (is.null(value_names)) {
        if (length(values) == length(taxa)) output[] <- values
        return(output)
    }
    shared <- intersect(taxa, value_names)
    output[shared] <- values[match(shared, value_names)]
    output
}

humanize_result_reason <- function(reason) {
    output <- trimws(as.character(reason))
    names(output) <- names(reason)
    labels <- c(
        "available" = "Available",
        "ok" = "Available",
        "not available" = "Result was unavailable",
        "both component models and a consistent joint p-value were required" =
            paste(
                "Both component models and a consistent joint p-value",
                "were required"
            ),
        "conditional_present_gradient" =
            "Conditional-present fit retained a non-negligible gradient",
        "conditional_present_information_nonpositive" =
            "Conditional-present fit had non-positive information",
        "conditional_present_nonconvergence" =
            "Conditional-present fit did not converge",
        "conditional_present_root_polish_no_descent" =
            paste(
                "Conditional-present root refinement did not improve",
                "the objective"
            ),
        "conditional_present_root_polish_not_closed" =
            "Conditional-present root refinement did not close",
        "filterByExpr excluded taxon" =
            "Taxon was excluded by the edgeR expression filter",
        "inference_derivative_unstable" =
            "Structural-absence inference derivative was unstable",
        "invalid p-value" =
            "The method did not return a valid p-value",
        "model error: All logistic values are the same" =
            paste(
                "Model fitting failed because all logistic responses",
                "were identical"
            ),
        "model error: Fitting error (NA p-value returned from fitting procedure)" =
            "Model fitting did not return a valid p-value",
        "no_observed_zeros" =
            "No zero counts were observed for this taxon",
        "one or both components were unavailable" =
            "One or both components were unavailable",
        "no SACAT component formed" =
            "No SACAT component formed",
        "positive_part_design_rank_deficient" =
            "Positive-count model design was rank deficient",
        "pseudocount sensitivity failed; p-value set to one" =
            "Pseudocount sensitivity failed; p-value was set to one",
        "rank_deficient_positive_mark_design" =
            "Positive-count model design was rank deficient",
        "structural_absence_nonoptimal_nuisance_fit" =
            "Structural-absence nuisance fit was not optimal",
        "structural_absence_persistent_boundary" =
            "Structural-absence fit remained on a parameter boundary",
        "taxon not returned" = "Taxon was not returned"
    )
    matched <- match(output, names(labels))
    replace <- !is.na(matched)
    output[replace] <- unname(labels[matched[replace]])
    output <- gsub("_", " ", output, fixed = TRUE)
    output
}

make_result <- function(taxa, method, family, component, p_value,
                        available, reason = NULL, estimate = NULL,
                        statistic = NULL, native_q_value = NULL,
                        effect_definition = "not reported",
                        components_used = NULL,
                        sensitivity_passed = NULL,
                        p_value_unfiltered = NULL) {
    p_value <- align_numeric(p_value, taxa)
    if (is.null(p_value_unfiltered)) p_value_unfiltered <- p_value
    p_value_unfiltered <- align_numeric(p_value_unfiltered, taxa)
    available <- align_logical(available, taxa)
    reason <- align_character(reason, taxa)
    estimate <- align_numeric(estimate, taxa)
    statistic <- align_numeric(statistic, taxa)
    native_q_value <- align_numeric(native_q_value, taxa)
    components_used <- align_character(components_used, taxa, NA_character_)
    sensitivity_passed <- align_logical(
        sensitivity_passed, taxa, default = NA
    )

    invalid_p <- available & (
        !is.finite(p_value) | p_value < 0 | p_value > 1
    )
    available[invalid_p] <- FALSE
    reason[invalid_p] <- "invalid p-value"
    missing_reason <- available & (
        is.na(reason) | !nzchar(reason) | reason == "not available"
    )
    reason[missing_reason] <- "available"
    reason <- humanize_result_reason(reason)

    p_for_adjustment <- ifelse(available, p_value, 1)
    q_value <- stats::p.adjust(p_for_adjustment, method = "BH")

    data.frame(
        taxon = taxa,
        method = method,
        family = family,
        component = component,
        available = unname(available),
        reason = unname(reason),
        p_value = unname(p_value),
        p_value_unfiltered = unname(p_value_unfiltered),
        p_for_bh = unname(p_for_adjustment),
        q_value = unname(q_value),
        native_q_value = unname(native_q_value),
        estimate = unname(estimate),
        statistic = unname(statistic),
        effect_definition = effect_definition,
        components_used = unname(components_used),
        sensitivity_passed = unname(sensitivity_passed),
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}

discovery_calls <- function(rows, configuration) {
    if (configuration$dataset_id == "cdi_schubert") {
        passed <- rows$family != "ANCOM-BC2" | rows$sensitivity_passed %in% TRUE
        return(rows$available & rows$q_value < 0.05 & passed)
    }
    rows$available & rows$q_value <= 0.05
}

make_failed_results <- function(taxa, family, message_text) {
    rows <- method_information[method_information$family == family, , drop = FALSE]
    do.call(rbind, lapply(seq_len(nrow(rows)), function(index) {
        make_result(
            taxa = taxa,
            method = rows$method[[index]],
            family = family,
            component = rows$component[[index]],
            p_value = NULL,
            available = FALSE,
            reason = paste("method failed:", message_text)
        )
    }))
}

package_version_text <- function(package) {
    as.character(utils::packageVersion(package))
}

execute_family <- function(family, taxa, package, runner) {
    message("Running ", family)
    started <- proc.time()[["elapsed"]]
    outcome <- tryCatch(
        runner(),
        error = function(error) list(
            rows = make_failed_results(taxa, family, conditionMessage(error)),
            note = conditionMessage(error),
            failed = TRUE
        )
    )
    elapsed <- proc.time()[["elapsed"]] - started
    rows <- outcome$rows
    failed <- isTRUE(outcome$failed)
    if (!failed && !identical(sort(unique(rows$method)),
                              sort(method_information$method[
                                  method_information$family == family
                              ]))) {
        stop(sprintf("%s returned an unexpected result set.", family),
             call. = FALSE)
    }
    status <- if (failed) {
        "failed"
    } else if (any(!rows$available)) {
        "completed with unavailable taxa"
    } else {
        "completed"
    }
    list(
        rows = rows,
        status = data.frame(
            family = family,
            package = package,
            version = package_version_text(package),
            status = status,
            available_results = sum(rows$available),
            total_results = nrow(rows),
            elapsed_seconds = round(elapsed, 2),
            note = if (is.null(outcome$note)) "" else outcome$note,
            stringsAsFactors = FALSE
        )
    )
}

formulas_for_dataset <- function(configuration) {
    full_terms <- c(configuration$covariates, "group")
    zinq_terms <- c(configuration$covariates, "log_library_size_z", "group")
    maaslin_depth <- if (configuration$dataset_id == "cdi_schubert") {
        "library_size"
    } else {
        "log_library_size_z"
    }
    maaslin_terms <- c(configuration$covariates, maaslin_depth, "group")
    list(
        full = stats::as.formula(
            paste("~", paste(full_terms, collapse = " + "))
        ),
        full_text = paste(full_terms, collapse = " + "),
        maaslin = stats::as.formula(
            paste("~", paste(maaslin_terms, collapse = " + "))
        ),
        maaslin_text = paste(maaslin_terms, collapse = " + "),
        zinq_text = paste(zinq_terms, collapse = " + ")
    )
}

run_sacat <- function(counts, metadata, configuration, formulas,
                      evaluation_taxa, figure_directory) {
    taxa <- evaluation_taxa
    fit <- SACAT::sacat(
        counts = counts[taxa, , drop = FALSE],
        metadata = metadata,
        formula = formulas$full,
        group = "group",
        library_size = "library_size",
        taxa_are_rows = TRUE,
        reference = configuration$reference,
        p_adjust_method = "BH",
        component = "all",
        full_output = FALSE,
        store_plot_data = TRUE
    )

    results <- fit$results[match(taxa, fit$results$taxon), , drop = FALSE]
    diagnostics <- fit$diagnostics[
        match(taxa, fit$diagnostics$taxon), , drop = FALSE
    ]
    if (anyNA(results$taxon) || anyNA(diagnostics$taxon)) {
        stop("SACAT did not return every taxon.", call. = FALSE)
    }

    names_by_taxon <- function(values) stats::setNames(values, taxa)
    structural_available <- names_by_taxon(
        diagnostics$retained & diagnostics$formed_structural_absence
    )
    abundance_available <- names_by_taxon(
        diagnostics$retained & diagnostics$formed_relative_abundance
    )
    combined_available <- names_by_taxon(
        diagnostics$retained & diagnostics$formed_omnibus
    )

    structural_reason <- names_by_taxon(
        ifelse(
            !diagnostics$retained,
            "taxon not retained",
            diagnostics$reason_structural_absence
        )
    )
    abundance_reason <- names_by_taxon(
        ifelse(
            !diagnostics$retained,
            "taxon not retained",
            diagnostics$reason_relative_abundance
        )
    )
    combined_reason <- names_by_taxon(ifelse(
        combined_available,
        "available",
        "no SACAT component formed"
    ))

    rows <- rbind(
        make_result(
            taxa, "SACAT structural absence", "SACAT",
            "structural absence",
            names_by_taxon(results$p_structural_absence),
            structural_available,
            structural_reason,
            statistic = names_by_taxon(results$z_structural_absence),
            native_q_value = names_by_taxon(
                results$p_adj_structural_absence
            ),
            effect_definition = paste(
                "score z; positive values indicate greater structural",
                "absence in the comparison group"
            )
        ),
        make_result(
            taxa, "SACAT present-conditional abundance", "SACAT",
            "present-conditional abundance",
            names_by_taxon(results$p_relative_abundance),
            abundance_available,
            abundance_reason,
            estimate = names_by_taxon(results$estimate_relative_abundance),
            statistic = names_by_taxon(results$z_relative_abundance),
            native_q_value = names_by_taxon(
                results$p_adj_relative_abundance
            ),
            effect_definition = paste(
                "comparison-minus-reference present-conditional log-relative",
                "abundance contrast against the shared compositional background"
            )
        ),
        make_result(
            taxa, "SACAT combined", "SACAT", "combined",
            names_by_taxon(results$p_omnibus),
            combined_available,
            combined_reason,
            native_q_value = names_by_taxon(results$p_adj_omnibus),
            effect_definition = "Bonferroni minimum-p combination",
            components_used = names_by_taxon(results$components_used)
        )
    )

    discovered <- discovery_calls(rows, configuration)
    plot_rows <- rows[
        rows$method == "SACAT combined" & discovered,
        ,
        drop = FALSE
    ]
    n_selected <- nrow(plot_rows)
    if (!n_selected) {
        plot_rows <- rows[
            rows$method == "SACAT combined" & rows$available,
            ,
            drop = FALSE
        ]
    }
    plot_rows <- plot_rows[order(
        plot_rows$q_value,
        plot_rows$p_value,
        plot_rows$taxon,
        method = "radix"
    ), , drop = FALSE]
    plot_rows <- utils::head(plot_rows, if (n_selected) 24L else 10L)
    if (!nrow(plot_rows)) {
        stop("SACAT returned no formed combined result to plot.",
             call. = FALSE)
    }
    sacat_figure_file <- file.path(
        figure_directory,
        paste0(configuration$output_prefix, "_sacat_profile.pdf")
    )
    graphics::plot(
        fit,
        features = plot_rows$taxon,
        group_labels = configuration$plot_labels,
        file = sacat_figure_file
    )
    message("Saved ", sacat_figure_file)
    saveRDS(fit, file.path(dirname(figure_directory), "sacat_fit.rds"))

    list(
        rows = rows,
        note = paste(
            "The combined result uses every formed component;",
            "unavailable component p-values enter as one."
        )
    )
}

extract_maaslin_rows <- function(table, taxa, comparison) {
    table <- table[
        table$metadata == "group" & table$value == comparison,
        ,
        drop = FALSE
    ]
    p_value <- estimate <- joint_p <- native_q <- joint_q <-
        stats::setNames(rep(NA_real_, length(taxa)), taxa)
    available <- stats::setNames(rep(FALSE, length(taxa)), taxa)
    returned <- usable_in_joint <- available
    reason <- stats::setNames(rep("taxon not returned", length(taxa)), taxa)

    for (taxon in taxa) {
        index <- which(table$feature == taxon)
        if (length(index) != 1L) {
            if (length(index) > 1L) reason[[taxon]] <- "ambiguous contrast rows"
            next
        }
        row <- table[index, , drop = FALSE]
        row_error <- as.character(row$error[[1L]])
        p_value[[taxon]] <- row$pval_individual[[1L]]
        estimate[[taxon]] <- row$coef[[1L]]
        joint_p[[taxon]] <- row$pval_joint[[1L]]
        native_q[[taxon]] <- row$qval_individual[[1L]]
        joint_q[[taxon]] <- row$qval_joint[[1L]]
        returned[[taxon]] <- TRUE
        available[[taxon]] <- is.finite(p_value[[taxon]])
        usable_in_joint[[taxon]] <- available[[taxon]] && is.na(row_error)
        reason[[taxon]] <- if (available[[taxon]]) {
            "available"
        } else if (!is.na(row_error) && nzchar(row_error)) {
            paste("model error:", row_error)
        } else {
            "invalid p-value"
        }
    }
    list(
        p_value = p_value,
        estimate = estimate,
        joint_p = joint_p,
        native_q = native_q,
        joint_q = joint_q,
        returned = returned,
        usable_in_joint = usable_in_joint,
        available = available,
        reason = reason
    )
}

run_maaslin3 <- function(counts, metadata, configuration, formulas,
                         work_directory, evaluation_taxa) {
    taxa <- evaluation_taxa
    output_directory <- file.path(work_directory, "maaslin3")
    if (dir.exists(output_directory)) unlink(output_directory, recursive = TRUE)
    on.exit(try(maaslin3::maaslin_log_reset(), silent = TRUE), add = TRUE)

    cdi <- configuration$dataset_id == "cdi_schubert"
    fit <- maaslin3::maaslin3(
        input_data = as.data.frame(t(counts), check.names = FALSE),
        input_metadata = metadata,
        output = output_directory,
        formula = formulas$maaslin,
        min_abundance = 0,
        min_prevalence = 0,
        max_prevalence = 1.01,
        zero_threshold = 0,
        min_variance = 0,
        normalization = "TSS",
        transform = "LOG",
        correction = "BH",
        standardize = TRUE,
        median_comparison_abundance = TRUE,
        median_comparison_prevalence = FALSE,
        warn_prevalence = TRUE,
        augment = TRUE,
        cores = 1,
        max_significance = if (cdi) 0.1 else 1,
        plot_summary_plot = FALSE,
        plot_associations = FALSE,
        save_models = FALSE,
        save_plots_rds = FALSE,
        verbosity = "WARN",
        reference = paste0("group,", configuration$reference)
    )
    maaslin3::maaslin_log_reset()

    prevalence <- extract_maaslin_rows(
        fit$fit_data_prevalence$results, taxa, configuration$comparison
    )
    abundance <- extract_maaslin_rows(
        fit$fit_data_abundance$results, taxa, configuration$comparison
    )
    joint_p <- prevalence$joint_p
    joint_q <- prevalence$joint_q
    both_rows <- prevalence$returned & abundance$returned
    tolerance <- if (cdi) 0 else 1e-12
    joint_agreement <- is.finite(prevalence$joint_p) & is.finite(abundance$joint_p) &
        abs(prevalence$joint_p - abundance$joint_p) <= tolerance
    if (cdi) {
        abundance_row_only <- abundance$returned & !prevalence$returned
        joint_p[abundance_row_only] <- abundance$joint_p[abundance_row_only]
        joint_q[abundance_row_only] <- abundance$joint_q[abundance_row_only]
        combined_available <- is.finite(joint_p) & (!both_rows | joint_agreement)
        components <- ifelse(
            prevalence$usable_in_joint & abundance$usable_in_joint, "both",
            ifelse(prevalence$usable_in_joint, "prevalence", "abundance")
        )
        components[!combined_available] <- "none"
        unavailable_reason <- "Package joint test unavailable"
    } else {
        combined_available <- prevalence$available & abundance$available & joint_agreement
        components <- ifelse(combined_available, "both", "not both")
        unavailable_reason <- "both component models and a consistent joint p-value were required"
    }
    combined_reason <- ifelse(combined_available, "available", unavailable_reason)

    rows <- rbind(
        make_result(
            taxa, "MaAsLin3 prevalence", "MaAsLin3", "prevalence",
            prevalence$p_value, prevalence$available, prevalence$reason,
            estimate = prevalence$estimate,
            native_q_value = prevalence$native_q,
            effect_definition = paste(
                "change in log odds of observed presence for the comparison",
                "group"
            )
        ),
        make_result(
            taxa, "MaAsLin3 abundance", "MaAsLin3", "abundance",
            abundance$p_value, abundance$available, abundance$reason,
            estimate = abundance$estimate,
            native_q_value = abundance$native_q,
            effect_definition = paste(
                "log2 relative-abundance coefficient tested against the",
                "feature-median compositional null"
            )
        ),
        make_result(
            taxa, "MaAsLin3 combined", "MaAsLin3", "combined",
            joint_p, combined_available, combined_reason,
            native_q_value = joint_q,
            effect_definition = if (cdi) "MaAsLin3 native joint test" else
                "MaAsLin3 Beta(1,2) calibrated joint test",
            components_used = stats::setNames(components, taxa)
        )
    )
    list(
        rows = rows,
        note = if (cdi) {
            "TSS normalization, log2 abundance and standardized library size. Joint p-values come from MaAsLin 3."
        } else paste(
            "TSS normalization and log2 transformation; abundance uses the",
            "default median comparison; both arms are required for the joint set."
        )
    )
}

quantile_cauchy_p <- function(p_values, taus) {
    if (length(p_values) != length(taus) ||
        any(!is.finite(p_values)) || any(p_values < 0 | p_values > 1)) {
        return(NA_real_)
    }
    p_values <- pmin(pmax(p_values, 1e-15), 1 - 1e-15)
    weights <- ifelse(taus <= 0.5, taus, 1 - taus)
    weights <- weights / sum(weights)
    statistic <- sum(weights * tan((0.5 - p_values) * pi))
    min(max(1 - stats::pcauchy(statistic), 0), 1)
}

run_zinq <- function(counts, metadata, configuration, evaluation_taxa) {
    taxa <- evaluation_taxa
    count_by_sample <- t(counts)
    sample_totals <- metadata$library_size
    relative_abundance <- sweep(count_by_sample, 1L, sample_totals, "/")
    group_binary <- as.integer(metadata$group == configuration$comparison)
    covariate_formula <- stats::as.formula(
        paste(
            "~",
            paste(
                c(configuration$covariates, "log_library_size_z"),
                collapse = " + "
            )
        )
    )
    covariate_matrix <- stats::model.matrix(
        covariate_formula, metadata
    )[, -1L, drop = FALSE]
    if (ncol(covariate_matrix)) {
        colnames(covariate_matrix) <- paste0("covariate", seq_len(
            ncol(covariate_matrix)
        ))
    }
    model_terms <- c("group", colnames(covariate_matrix))
    model_formula <- stats::as.formula(
        paste("y ~", paste(model_terms, collapse = " + "))
    )
    taus <- c(0.25, 0.50, 0.75)

    prevalence_p <- abundance_p <- combined_p <-
        stats::setNames(rep(NA_real_, length(taxa)), taxa)
    prevalence_available <- abundance_available <- combined_available <-
        stats::setNames(rep(FALSE, length(taxa)), taxa)
    prevalence_reason <- abundance_reason <- combined_reason <-
        stats::setNames(rep("model did not return a valid p-value", length(taxa)), taxa)

    for (index in seq_along(taxa)) {
        taxon <- taxa[[index]]
        model_data <- data.frame(
            y = as.numeric(relative_abundance[, taxon]),
            group = group_binary,
            stringsAsFactors = FALSE
        )
        if (ncol(covariate_matrix)) {
            model_data <- cbind(
                model_data,
                as.data.frame(covariate_matrix, check.names = FALSE)
            )
        }
        fit <- tryCatch(
            ZINQ::ZINQ_tests(
                formula.logistic = model_formula,
                formula.quantile = model_formula,
                C = "group",
                y_CorD = "C",
                data = model_data,
                taus = taus,
                seed = 2026L + index
            ),
            error = function(error) error
        )
        if (inherits(fit, "error")) {
            failure <- paste("model error:", conditionMessage(fit))
            prevalence_reason[[taxon]] <- failure
            abundance_reason[[taxon]] <- failure
            combined_reason[[taxon]] <- failure
            next
        }

        prevalence_p[[taxon]] <- as.numeric(fit$pvalue.logistic)[[1L]]
        abundance_p[[taxon]] <- quantile_cauchy_p(
            as.numeric(fit$pvalue.quantile), taus
        )
        combined_p[[taxon]] <- tryCatch(
            as.numeric(ZINQ::ZINQ_combination(
                fit, method = "Cauchy", taus = taus
            )),
            error = function(error) NA_real_
        )
        prevalence_available[[taxon]] <- is.finite(prevalence_p[[taxon]])
        abundance_available[[taxon]] <- is.finite(abundance_p[[taxon]])
        combined_available[[taxon]] <- prevalence_available[[taxon]] &
            abundance_available[[taxon]] & is.finite(combined_p[[taxon]])
        prevalence_reason[[taxon]] <- if (prevalence_available[[taxon]]) {
            "available"
        } else {
            "invalid logistic p-value"
        }
        abundance_reason[[taxon]] <- if (abundance_available[[taxon]]) {
            "available"
        } else {
            "invalid quantile component p-value"
        }
        combined_reason[[taxon]] <- if (combined_available[[taxon]]) {
            "available"
        } else {
            "both component models were not available"
        }
    }

    rows <- rbind(
        make_result(
            taxa, "ZINQ prevalence", "ZINQ", "prevalence",
            prevalence_p, prevalence_available, prevalence_reason,
            effect_definition = "Firth logistic test of observed presence"
        ),
        make_result(
            taxa, "ZINQ abundance", "ZINQ", "abundance",
            abundance_p, abundance_available, abundance_reason,
            effect_definition = paste(
                "weighted Cauchy combination of nonzero quantile tests at",
                "0.25, 0.50, and 0.75"
            )
        ),
        make_result(
            taxa, "ZINQ combined", "ZINQ", "combined",
            combined_p, combined_available, combined_reason,
            effect_definition = "native ZINQ Cauchy combination",
            components_used = stats::setNames(
                ifelse(combined_available, "both", "not both"), taxa
            )
        )
    )
    list(
        rows = rows,
        note = paste(
            "Relative abundance uses the original library size; models",
            "adjust for standardized log library size; taus 0.25, 0.50,",
            "and 0.75; native Cauchy joint test."
        )
    )
}

run_ancombc2 <- function(counts, metadata, configuration, formulas,
                         evaluation_taxa) {
    taxa <- evaluation_taxa
    fit <- ANCOMBC::ancombc2(
        data = counts,
        taxa_are_rows = TRUE,
        aggregate_data = counts,
        meta_data = metadata,
        fix_formula = formulas$full_text,
        rand_formula = NULL,
        p_adj_method = "BH",
        pseudo = 0,
        pseudo_sens = TRUE,
        prv_cut = 0,
        lib_cut = 0,
        s0_perc = 0.05,
        group = "group",
        struc_zero = TRUE,
        neg_lb = TRUE,
        alpha = 0.05,
        n_cl = 1,
        verbose = FALSE,
        global = FALSE,
        pairwise = FALSE,
        dunnet = FALSE,
        trend = FALSE,
        iter_control = list(tol = 0.01, max_iter = 20, verbose = FALSE),
        em_control = list(tol = 1e-05, max_iter = 100)
    )
    result <- fit$res
    contrast <- paste0("group", configuration$comparison)
    required_columns <- c(
        "taxon", paste0("lfc_", contrast), paste0("W_", contrast),
        paste0("p_", contrast), paste0("q_", contrast),
        paste0("passed_ss_", contrast)
    )
    missing_columns <- setdiff(required_columns, names(result))
    if (length(missing_columns)) {
        stop(
            sprintf("ANCOM-BC2 output is missing: %s",
                    paste(missing_columns, collapse = ", ")),
            call. = FALSE
        )
    }
    if (anyDuplicated(result$taxon)) {
        stop("ANCOM-BC2 returned duplicated taxon identifiers.", call. = FALSE)
    }
    row_index <- match(taxa, result$taxon)
    raw_p_value <- stats::setNames(
        result[[paste0("p_", contrast)]][row_index], taxa
    )
    native_q <- stats::setNames(
        result[[paste0("q_", contrast)]][row_index], taxa
    )
    estimate <- stats::setNames(
        result[[paste0("lfc_", contrast)]][row_index], taxa
    )
    statistic <- stats::setNames(
        result[[paste0("W_", contrast)]][row_index], taxa
    )
    sensitivity_passed <- stats::setNames(
        result[[paste0("passed_ss_", contrast)]][row_index], taxa
    )
    available <- stats::setNames(
        !is.na(row_index) & is.finite(raw_p_value), taxa
    )
    p_value <- raw_p_value
    sensitivity_failed <- available & !is.na(sensitivity_passed) &
        !sensitivity_passed
    cdi <- configuration$dataset_id == "cdi_schubert"
    if (!cdi) p_value[sensitivity_failed] <- 1
    reason <- stats::setNames(ifelse(
        is.na(row_index),
        "taxon not returned",
        ifelse(
            sensitivity_failed,
            if (cdi) "Pseudocount sensitivity failed" else
                "pseudocount sensitivity failed; p-value set to one",
            ifelse(is.finite(raw_p_value), "available", "invalid p-value")
        )
    ), taxa)

    if (cdi) {
        groups <- levels(metadata$group)
        zero_table <- fit$zero_ind
        zero_columns <- paste0("structural_zero (group = ", groups, ")")
        zero_flags <- as.matrix(zero_table[match(taxa, zero_table$taxon), zero_columns])
        flagged <- !available & rowSums(zero_flags, na.rm = TRUE) > 0
        for (j in which(flagged)) {
            reason[j] <- paste("Structural zero in", paste(groups[which(zero_flags[j, ])],
                                                           collapse = " and "))
        }
    }
    rows <- make_result(
        taxa, "ANCOM-BC2", "ANCOM-BC2", "differential abundance",
        p_value, available, reason,
        estimate = estimate,
        statistic = statistic,
        native_q_value = native_q,
        effect_definition = "bias-corrected natural-log fold change",
        sensitivity_passed = sensitivity_passed,
        p_value_unfiltered = raw_p_value
    )
    list(
        rows = rows,
        note = if (cdi) {
            "Discoveries require BH-adjusted p < 0.05 and a passed pseudocount sensitivity check."
        } else paste(
            "Structural-zero detection and negative lower-bound correction;",
            paste(
                "the p-value used for harmonized BH adjustment is set to one",
                "when pseudocount sensitivity fails."
            )
        )
    )
}

run_linda <- function(counts, metadata, configuration, formulas,
                      evaluation_taxa) {
    taxa <- evaluation_taxa
    fit <- MicrobiomeStat::linda(
        feature.dat = counts,
        meta.dat = metadata,
        formula = paste("~", formulas$full_text),
        feature.dat.type = "count",
        prev.filter = 0,
        mean.abund.filter = 0,
        max.abund.filter = 0,
        is.winsor = TRUE,
        outlier.pct = 0.03,
        adaptive = TRUE,
        zero.handling = "pseudo-count",
        pseudo.cnt = 0.5,
        p.adj.method = "BH",
        alpha = 0.05,
        n.cores = 1,
        verbose = FALSE
    )
    contrast <- paste0("group", configuration$comparison)
    if (!contrast %in% names(fit$output)) {
        stop("LinDA did not return the requested group contrast.", call. = FALSE)
    }
    result <- fit$output[[contrast]]
    if (anyDuplicated(rownames(result))) {
        stop("LinDA returned duplicated taxon identifiers.", call. = FALSE)
    }
    row_index <- match(taxa, rownames(result))
    p_value <- stats::setNames(result$pvalue[row_index], taxa)
    available <- stats::setNames(
        !is.na(row_index) & is.finite(p_value), taxa
    )
    reason <- stats::setNames(ifelse(
        is.na(row_index),
        "taxon not returned",
        ifelse(is.finite(p_value), "available", "invalid p-value")
    ), taxa)
    rows <- make_result(
        taxa, "LinDA", "LinDA", "differential abundance",
        p_value, available, reason,
        estimate = stats::setNames(result$log2FoldChange[row_index], taxa),
        statistic = stats::setNames(result$stat[row_index], taxa),
        native_q_value = stats::setNames(result$padj[row_index], taxa),
        effect_definition = "bias-corrected log2 fold change"
    )
    list(
        rows = rows,
        note = paste(
            "Adaptive bias correction, 3% winsorization, and a 0.5",
            "pseudo-count; package-level filters disabled."
        )
    )
}

run_corncob <- function(counts, metadata, configuration, formulas,
                        evaluation_taxa) {
    taxa <- evaluation_taxa
    p_value <- estimate <- statistic <-
        stats::setNames(rep(NA_real_, length(taxa)), taxa)
    available <- stats::setNames(rep(FALSE, length(taxa)), taxa)
    reason <- stats::setNames(rep("model unavailable", length(taxa)), taxa)
    mean_formula <- stats::as.formula(
        paste("cbind(W, M - W) ~", formulas$full_text)
    )
    dispersion_formula <- stats::as.formula(
        paste("~", formulas$full_text)
    )
    contrast <- paste0("mu.group", configuration$comparison)

    for (taxon in taxa) {
        model_data <- metadata[, c(configuration$covariates, "group"),
                               drop = FALSE]
        model_data$W <- as.numeric(counts[taxon, ])
        model_data$M <- as.numeric(metadata$library_size)
        fit <- tryCatch(
            corncob::bbdml(
                formula = mean_formula,
                phi.formula = dispersion_formula,
                data = model_data,
                method = "trust",
                robust = TRUE
            ),
            error = function(error) error
        )
        if (inherits(fit, "error")) {
            reason[[taxon]] <- paste("model error:", conditionMessage(fit))
            next
        }
        coefficient_table <- tryCatch(
            summary(fit)$coefficients,
            error = function(error) NULL
        )
        if (is.null(coefficient_table) ||
            !contrast %in% rownames(coefficient_table)) {
            reason[[taxon]] <- "group coefficient unavailable"
            next
        }
        p_column <- grep(
            "Pr\\(|p.value|p value", colnames(coefficient_table),
            ignore.case = TRUE, value = TRUE
        )
        statistic_column <- grep(
            "t value|z value|stat", colnames(coefficient_table),
            ignore.case = TRUE, value = TRUE
        )
        if (!length(p_column)) {
            reason[[taxon]] <- "group p-value unavailable"
            next
        }
        p_value[[taxon]] <- coefficient_table[contrast, p_column[[1L]]]
        estimate[[taxon]] <- coefficient_table[contrast, "Estimate"]
        if (length(statistic_column)) {
            statistic[[taxon]] <- coefficient_table[
                contrast, statistic_column[[1L]]
            ]
        }
        available[[taxon]] <- is.finite(p_value[[taxon]])
        reason[[taxon]] <- if (available[[taxon]]) {
            "available"
        } else {
            "invalid p-value"
        }
    }
    native_q <- stats::setNames(
        stats::p.adjust(ifelse(available, p_value, 1), method = "BH"),
        taxa
    )

    rows <- make_result(
        taxa, "corncob", "corncob", "differential abundance",
        p_value, available, reason,
        estimate = estimate,
        statistic = statistic,
        native_q_value = native_q,
        effect_definition = "beta-binomial mean-model logit coefficient"
    )
    list(
        rows = rows,
        note = paste(
            "Robust beta-binomial Wald inference; mean and dispersion models",
            "share the adjusted formula; original library size is the",
            "binomial denominator."
        )
    )
}

run_edger <- function(counts, metadata, configuration, formulas,
                      evaluation_taxa) {
    taxa <- evaluation_taxa
    design <- stats::model.matrix(formulas$full, metadata)
    contrast <- paste0("group", configuration$comparison)
    coefficient <- match(contrast, colnames(design))
    if (is.na(coefficient)) {
        stop("edgeR design does not contain the requested group contrast.",
             call. = FALSE)
    }
    fit_data <- edgeR::DGEList(counts = counts, group = metadata$group)
    keep <- edgeR::filterByExpr(fit_data, design = design)
    if (!any(keep)) {
        stop("edgeR filterByExpr retained no taxa.", call. = FALSE)
    }
    zero_library_after_filtering <- any(
        colSums(fit_data$counts[keep, , drop = FALSE]) == 0
    )
    fit_data <- fit_data[
        keep, , keep.lib.sizes = zero_library_after_filtering
    ]
    normalization_method <- if (zero_library_after_filtering) {
        "TMMwsp"
    } else {
        "TMM"
    }
    fit_data <- edgeR::calcNormFactors(
        fit_data, method = normalization_method
    )
    fit_data <- edgeR::estimateDisp(fit_data, design, robust = TRUE)
    fit <- edgeR::glmQLFit(fit_data, design, robust = TRUE)
    test <- edgeR::glmQLFTest(fit, coef = coefficient)
    result <- edgeR::topTags(test, n = Inf, sort.by = "none")$table
    row_index <- match(taxa, rownames(result))
    p_value <- stats::setNames(result$PValue[row_index], taxa)
    available <- stats::setNames(
        !is.na(row_index) & is.finite(p_value), taxa
    )
    reason <- stats::setNames(ifelse(
        is.na(row_index),
        "filterByExpr excluded taxon",
        ifelse(is.finite(p_value), "available", "invalid p-value")
    ), taxa)
    rows <- make_result(
        taxa, "edgeR", "edgeR", "differential abundance",
        p_value, available, reason,
        estimate = stats::setNames(result$logFC[row_index], taxa),
        statistic = stats::setNames(result$F[row_index], taxa),
        native_q_value = stats::setNames(result$FDR[row_index], taxa),
        effect_definition = "TMM-normalized log2 fold change"
    )
    list(
        rows = rows,
        note = paste(
            normalization_method,
            "normalization with robust quasi-likelihood fitting;",
            if (zero_library_after_filtering) {
                "pre-filter library sizes retained for zero-count samples;"
            } else {
                "library sizes recomputed after filtering;"
            },
            paste(
                "edgeR expression-filter exclusions remain in the common",
                "BH family as one."
            )
        )
    )
}

run_deseq2 <- function(counts, metadata, configuration, formulas,
                       evaluation_taxa) {
    taxa <- evaluation_taxa
    fit_data <- DESeq2::DESeqDataSetFromMatrix(
        countData = counts,
        colData = metadata,
        design = formulas$full
    )
    fit <- DESeq2::DESeq(
        fit_data,
        test = "Wald",
        quiet = TRUE,
        fitType = "parametric",
        sfType = "poscounts",
        betaPrior = FALSE
    )
    result <- DESeq2::results(
        fit,
        contrast = c(
            "group", configuration$comparison, configuration$reference
        ),
        independentFiltering = TRUE,
        cooksCutoff = TRUE,
        alpha = 0.05
    )
    row_index <- match(taxa, rownames(result))
    p_value <- stats::setNames(result$pvalue[row_index], taxa)
    available <- stats::setNames(
        !is.na(row_index) & is.finite(p_value), taxa
    )
    reason <- stats::setNames(ifelse(
        is.na(row_index),
        "taxon not returned",
        ifelse(is.finite(p_value), "available", "invalid p-value")
    ), taxa)
    rows <- make_result(
        taxa, "DESeq2", "DESeq2", "differential abundance",
        p_value, available, reason,
        estimate = stats::setNames(result$log2FoldChange[row_index], taxa),
        statistic = stats::setNames(result$stat[row_index], taxa),
        native_q_value = stats::setNames(result$padj[row_index], taxa),
        effect_definition = "DESeq2 log2 fold change"
    )
    list(
        rows = rows,
        note = paste(
            "Positive-count size factors, parametric dispersion fit, Wald",
            paste(
                "test, and Cook's handling; harmonized BH adjustment uses",
                "all prespecified taxa."
            )
        )
    )
}

run_metagenomeseq <- function(counts, metadata, configuration, formulas,
                              evaluation_taxa) {
    taxa <- evaluation_taxa
    phenotype <- metadata[, c(configuration$covariates, "group"), drop = FALSE]
    experiment <- metagenomeSeq::newMRexperiment(
        counts = counts,
        phenoData = Biobase::AnnotatedDataFrame(phenotype)
    )
    normalization_fallback <- FALSE
    normalization_quantile <- tryCatch(
        metagenomeSeq::cumNormStatFast(experiment, pFlag = FALSE),
        error = function(error) {
            normalization_fallback <<- TRUE
            0.5
        }
    )
    if (!is.finite(normalization_quantile)) {
        normalization_quantile <- 0.5
        normalization_fallback <- TRUE
    }
    experiment <- metagenomeSeq::cumNorm(
        experiment, p = normalization_quantile
    )
    design <- stats::model.matrix(
        formulas$full, data = Biobase::pData(experiment)
    )
    contrast <- paste0("group", configuration$comparison)
    coefficient <- match(contrast, colnames(design))
    if (is.na(coefficient)) {
        stop(
            "metagenomeSeq design does not contain the requested contrast.",
            call. = FALSE
        )
    }
    fit <- metagenomeSeq::fitZig(
        experiment,
        design,
        control = metagenomeSeq::zigControl(maxit = 10, verbose = FALSE)
    )
    result <- as.data.frame(metagenomeSeq::MRcoefs(
        fit,
        by = coefficient,
        number = nrow(counts),
        coef = coefficient,
        group = 4,
        adjustMethod = "BH",
        eff = 0,
        counts = 0
    ))
    p_column <- grep(
        "^pvalues$|^pvalue$|^p\\.value$|^PValue$",
        names(result), value = TRUE
    )
    if (length(p_column) != 1L) {
        stop("metagenomeSeq output has no unique p-value column.",
             call. = FALSE)
    }
    effect_column <- if (contrast %in% names(result)) {
        contrast
    } else {
        setdiff(names(result), c(p_column, "adjPvalues"))[[1L]]
    }
    row_index <- match(taxa, rownames(result))
    p_value <- stats::setNames(result[[p_column]][row_index], taxa)
    available <- stats::setNames(
        !is.na(row_index) & is.finite(p_value), taxa
    )
    reason <- stats::setNames(ifelse(
        is.na(row_index),
        "taxon not returned",
        ifelse(is.finite(p_value), "available", "invalid p-value")
    ), taxa)
    rows <- make_result(
        taxa, "metagenomeSeq", "metagenomeSeq",
        "differential abundance",
        p_value, available, reason,
        estimate = stats::setNames(result[[effect_column]][row_index], taxa),
        native_q_value = stats::setNames(
            if ("adjPvalues" %in% names(result)) {
                result$adjPvalues[row_index]
            } else {
                rep(NA_real_, length(taxa))
            },
            taxa
        ),
        effect_definition = "CSS-normalized zero-inflated Gaussian coefficient"
    )
    list(
        rows = rows,
        note = if (normalization_fallback) {
            paste(
                "cumNormStatFast was unavailable; CSS normalization used",
                "quantile 0.5000 followed by fitZig."
            )
        } else {
            sprintf(
                "CSS normalization at quantile %.4f followed by fitZig.",
                normalization_quantile
            )
        }
    )
}

validate_analysis_input <- function(input, configuration) {
    if (!is.list(input) || !all(c("counts", "metadata") %in% names(input))) {
        stop("The processed input must contain counts and metadata.",
             call. = FALSE)
    }
    counts <- input$counts
    metadata <- input$metadata
    if (!is.matrix(counts) || !is.numeric(counts) || anyNA(counts) ||
        any(!is.finite(counts)) || any(counts < 0) ||
        any(abs(counts - round(counts)) > 1e-8)) {
        stop("Counts must be a nonnegative integer-valued matrix.",
             call. = FALSE)
    }
    if (is.null(rownames(counts)) || is.null(colnames(counts)) ||
        anyDuplicated(rownames(counts)) || anyDuplicated(colnames(counts))) {
        stop("Count row and column names must be present and unique.",
             call. = FALSE)
    }
    if (!is.data.frame(metadata) || is.null(rownames(metadata)) ||
        anyDuplicated(rownames(metadata))) {
        stop("Metadata row names must be present and unique.", call. = FALSE)
    }
    if (!setequal(colnames(counts), rownames(metadata))) {
        stop("Count samples and metadata rows do not agree.", call. = FALSE)
    }
    metadata <- metadata[colnames(counts), , drop = FALSE]
    required_columns <- c(
        "group", "library_size", configuration$covariates
    )
    missing_columns <- setdiff(required_columns, names(metadata))
    if (length(missing_columns)) {
        stop(
            sprintf("Metadata is missing: %s",
                    paste(missing_columns, collapse = ", ")),
            call. = FALSE
        )
    }
    if (any(!stats::complete.cases(metadata[, required_columns,
                                               drop = FALSE]))) {
        stop("Analysis covariates must be complete.", call. = FALSE)
    }
    metadata$group <- factor(
        as.character(metadata$group),
        levels = c(configuration$reference, configuration$comparison)
    )
    if (anyNA(metadata$group) || any(table(metadata$group) == 0L)) {
        stop("Both prespecified comparison groups must be present.",
             call. = FALSE)
    }
    if (any(!is.finite(metadata$library_size)) ||
        any(metadata$library_size <= 0)) {
        stop("Original library sizes must be positive and finite.",
             call. = FALSE)
    }
    retained_depth <- colSums(counts)
    if (any(metadata$library_size + 1e-8 < retained_depth)) {
        stop("A retained count total exceeds its original library size.",
             call. = FALSE)
    }
    metadata$log_library_size_z <- as.numeric(scale(
        log(metadata$library_size)
    ))
    counts <- round(counts)
    storage.mode(counts) <- "integer"
    remainder <- round(metadata$library_size - retained_depth)
    fitting_counts <- rbind(counts, Other_unmodeled = remainder)
    storage.mode(fitting_counts) <- "integer"
    list(
        counts = counts,
        fitting_counts = fitting_counts,
        metadata = metadata,
        retained_fraction = retained_depth / metadata$library_size,
        remainder = remainder
    )
}

make_upset_figure <- function(results, tested_taxa, configuration,
                              table_directory, figure_directory) {
    draw_figure <- configuration$dataset_id != "cdi_schubert"
    required_columns <- c("taxon", "method", "significant")
    expected_rows <- length(method_order) * tested_taxa
    if (nrow(results) != expected_rows ||
        !all(required_columns %in% names(results)) ||
        length(unique(results$taxon)) != tested_taxa ||
        !setequal(unique(results$method), method_order) ||
        anyDuplicated(results[, c("taxon", "method")])) {
        stop("The UpSet input does not contain one row per taxon and method.",
             call. = FALSE)
    }
    results$method <- factor(results$method, levels = method_order)
    results <- results[order(results$method, results$taxon), , drop = FALSE]
    signature <- tidyr::pivot_wider(
        results[, c("taxon", "method", "significant")],
        names_from = "method",
        values_from = "significant",
        values_fill = FALSE
    )
    signature <- signature[, c("taxon", method_order), drop = FALSE]
    significant_matrix <- as.matrix(signature[, method_order, drop = FALSE])
    storage.mode(significant_matrix) <- "logical"
    has_discovery <- rowSums(significant_matrix) > 0L

    if (any(has_discovery)) {
        pattern <- apply(
            significant_matrix[has_discovery, , drop = FALSE],
            1L,
            function(row) paste(method_order[row], collapse = " | ")
        )
        membership <- data.frame(
            taxon = signature$taxon[has_discovery],
            methods = unname(pattern),
            stringsAsFactors = FALSE
        )
        pattern_table <- as.data.frame(table(membership$methods),
                                       stringsAsFactors = FALSE)
        names(pattern_table) <- c("methods", "n")
        pattern_table <- pattern_table[
            order(-pattern_table$n, pattern_table$methods), , drop = FALSE
        ]
        pattern_table$intersection <- paste0("I", seq_len(nrow(pattern_table)))
        membership$intersection <- pattern_table$intersection[
            match(membership$methods, pattern_table$methods)
        ]
    } else {
        pattern_table <- data.frame(
            methods = "No discoveries", n = 0L, intersection = "I1",
            stringsAsFactors = FALSE
        )
        membership <- data.frame(
            taxon = character(), methods = character(),
            intersection = character(), stringsAsFactors = FALSE
        )
    }
    pattern_table <- pattern_table[, c("intersection", "n", "methods")]
    intersection_file <- file.path(
        table_directory,
        paste0(configuration$output_prefix, "_upset_intersections.csv")
    )
    membership_file <- file.path(
        table_directory,
        paste0(
            configuration$output_prefix,
            "_upset_intersection_membership.csv"
        )
    )
    figure_file <- if (draw_figure) file.path(
        figure_directory,
        paste0(configuration$output_prefix, "_upset.pdf")
    ) else character()
    staged_intersection_file <- tempfile(
        "upset-intersections-", table_directory, ".csv"
    )
    staged_membership_file <- tempfile(
        "upset-membership-", table_directory, ".csv"
    )
    staged_figure_file <- if (draw_figure) tempfile(
        "upset-figure-", figure_directory, ".pdf"
    ) else character()
    staged_files <- c(
        staged_intersection_file,
        staged_membership_file,
        staged_figure_file
    )
    on.exit(unlink(staged_files, force = TRUE), add = TRUE)
    utils::write.csv(
        pattern_table,
        staged_intersection_file,
        row.names = FALSE,
        na = ""
    )
    utils::write.csv(
        membership[, c("intersection", "taxon", "methods"), drop = FALSE],
        staged_membership_file,
        row.names = FALSE,
        na = ""
    )

    full_intersection_count <- nrow(pattern_table)
    dense_intersection_layout <- full_intersection_count > 60L
    figure_width_mm <- if (full_intersection_count <= 5L) {
        120
    } else if (full_intersection_count <= 25L) {
        142.875
    } else {
        174
    }
    figure_width <- figure_width_mm / 25.4
    rotate_intersection_labels <- full_intersection_count > 15L
    method_label_size <- if (dense_intersection_layout) 7 else 8
    intersection_label_size <- if (dense_intersection_layout) 6.0 else 7.0
    intersection_label_rows <- if (dense_intersection_layout) 2L else 1L
    inactive_point_size <- if (dense_intersection_layout) 0.45 else if (
        rotate_intersection_labels
    ) 1.45 else 1.9
    active_point_size <- if (dense_intersection_layout) 0.90 else if (
        rotate_intersection_labels
    ) 1.9 else 2.35
    connector_width <- if (dense_intersection_layout) 0.18 else 0.35
    intersection_bar_width <- if (dense_intersection_layout) 0.58 else 0.62
    intersection_count_size <- if (dense_intersection_layout) 1.65 else 2.15
    intersection_count_minimum <- if (dense_intersection_layout) 3L else 2L
    positions <- data.frame(
        method = method_order,
        y = rev(seq_along(method_order)),
        stringsAsFactors = FALSE
    )
    method_counts <- stats::aggregate(significant ~ method, results, sum)
    method_counts <- merge(
        positions, method_counts, by = "method", all.x = TRUE, sort = FALSE
    )
    method_counts <- method_counts[match(method_order, method_counts$method), ]
    names(method_counts)[names(method_counts) == "significant"] <- "discoveries"
    maximum_method_count <- max(1, method_counts$discoveries)
    maximum_intersection <- max(1, pattern_table$n)
    label_inside_fraction <- if (dense_intersection_layout) 0.24 else 0.12
    method_counts$label_inside <- method_counts$discoveries >=
        label_inside_fraction * maximum_method_count
    method_counts$label_x <- ifelse(
        method_counts$label_inside,
        method_counts$discoveries / 2,
        method_counts$discoveries + 0.05 * maximum_method_count
    )
    method_axis_breaks <- unique(c(
        0,
        round(maximum_method_count / 2),
        maximum_method_count
    ))

    method_colors <- c(
        "SACAT structural absence" = "#B2182B",
        "SACAT present-conditional abundance" = "#EF8A62",
        "SACAT combined" = "#D6604D",
        "MaAsLin3 prevalence" = "#2166AC",
        "MaAsLin3 abundance" = "#67A9CF",
        "MaAsLin3 combined" = "#4393C3",
        "ZINQ prevalence" = "#1B7837",
        "ZINQ abundance" = "#A6DBA0",
        "ZINQ combined" = "#5AAE61",
        "ANCOM-BC2" = "#762A83",
        "LinDA" = "#9970AB",
        "corncob" = "#5E3C99",
        "edgeR" = "#008837",
        "DESeq2" = "#E08214",
        "metagenomeSeq" = "#6B6B6B"
    )
    relative_luminance <- function(color) {
        rgb <- grDevices::col2rgb(color) / 255
        rgb <- ifelse(
            rgb <= 0.04045,
            rgb / 12.92,
            ((rgb + 0.055) / 1.055)^2.4
        )
        as.numeric(c(0.2126, 0.7152, 0.0722) %*% rgb)
    }
    fill_luminance <- vapply(
        method_colors, relative_luminance, numeric(1)
    )
    method_counts$label_color <- ifelse(
        method_counts$label_inside &
            fill_luminance[method_counts$method] < 0.20,
        "white", "grey20"
    )
    row_background <- data.frame(
        y = positions$y,
        fill = rep(c("grey98", "grey94"), length.out = nrow(positions))
    )
    common_theme <- ggplot2::theme_classic(base_size = 8.5) +
        ggplot2::theme(
            axis.title = ggplot2::element_text(face = "bold"),
            plot.title = ggplot2::element_text(face = "bold", size = 12),
            plot.margin = ggplot2::margin(6, 7, 6, 7)
        )

    assemble_upset_figure <- function() {
        figure_table <- pattern_table
        intersections <- figure_table$intersection
        figure_table$intersection <- factor(
            figure_table$intersection, levels = intersections
        )
        all_points <- merge(
            expand.grid(
                intersection = intersections,
                method = method_order,
                stringsAsFactors = FALSE
            ),
            positions,
            by = "method",
            sort = FALSE
        )
        all_points$intersection <- factor(
            all_points$intersection, levels = intersections
        )

        if (nrow(membership)) {
            active_points <- do.call(rbind, lapply(
                seq_len(nrow(figure_table)),
                function(index) {
                    methods <- strsplit(
                        figure_table$methods[[index]], " | ", fixed = TRUE
                    )[[1L]]
                    data.frame(
                        intersection = as.character(
                            figure_table$intersection[[index]]
                        ),
                        method = methods,
                        stringsAsFactors = FALSE
                    )
                }
            ))
            active_points <- merge(
                active_points, positions, by = "method", sort = FALSE
            )
            active_points$intersection <- factor(
                active_points$intersection, levels = intersections
            )
            segment_data <- stats::aggregate(
                y ~ intersection, active_points,
                function(values) {
                    c(minimum = min(values), maximum = max(values))
                }
            )
            segment_data <- data.frame(
                intersection = segment_data$intersection,
                minimum = segment_data$y[, "minimum"],
                maximum = segment_data$y[, "maximum"]
            )
        } else {
            active_points <- data.frame(
                intersection = factor(levels = intersections),
                method = character(),
                y = numeric()
            )
            segment_data <- data.frame(
                intersection = factor(levels = intersections),
                minimum = numeric(),
                maximum = numeric()
            )
        }

        method_bar <- ggplot2::ggplot(method_counts) +
            ggplot2::geom_rect(
                ggplot2::aes(
                    xmin = 0, xmax = discoveries,
                    ymin = y - 0.33, ymax = y + 0.33, fill = method
                )
            ) +
            ggplot2::geom_text(
                data = method_counts[method_counts$discoveries > 0L, ],
                ggplot2::aes(
                    x = label_x, y = y, label = discoveries,
                    color = label_color
                ),
                size = 2.35
            ) +
            ggplot2::scale_fill_manual(values = method_colors) +
            ggplot2::scale_color_identity() +
            ggplot2::scale_x_reverse(
                limits = c(maximum_method_count * 1.08, 0),
                breaks = method_axis_breaks,
                expand = ggplot2::expansion(mult = c(0, 0))
            ) +
            ggplot2::scale_y_continuous(
                limits = c(0.5, length(method_order) + 0.5),
                breaks = positions$y,
                labels = positions$method,
                position = "right",
                expand = ggplot2::expansion(mult = c(0, 0))
            ) +
            ggplot2::labs(
                x = "BH\ndiscoveries", y = NULL
            ) +
            common_theme +
            ggplot2::theme(
                legend.position = "none",
                axis.ticks.y = ggplot2::element_blank(),
                axis.text.y = ggplot2::element_text(
                    size = method_label_size, hjust = 0,
                    margin = ggplot2::margin(l = 4, r = 2)
                ),
                axis.title.x = ggplot2::element_text(
                    size = 8, lineheight = 0.9
                ),
                panel.grid.major.x = ggplot2::element_line(
                    color = "grey90", linewidth = 0.3
                ),
                plot.margin = ggplot2::margin(4, 3, 6, 10)
            )

        intersection_bar <- ggplot2::ggplot(
            figure_table,
            ggplot2::aes(x = intersection, y = n)
        ) +
            ggplot2::geom_col(
                width = intersection_bar_width, fill = "grey22"
            ) +
            ggplot2::geom_text(
                data = figure_table[
                    figure_table$n >= intersection_count_minimum, ,
                    drop = FALSE
                ],
                ggplot2::aes(x = intersection, y = n, label = n),
                vjust = -0.25,
                size = intersection_count_size, color = "grey15"
            ) +
            ggplot2::scale_x_discrete(
                expand = ggplot2::expansion(add = 0.65)
            ) +
            ggplot2::scale_y_continuous(
                limits = c(0, maximum_intersection * 1.16),
                expand = ggplot2::expansion(mult = c(0, 0.02))
            ) +
            ggplot2::labs(x = NULL, y = "Intersection size") +
            common_theme +
            ggplot2::theme(
                axis.text.x = ggplot2::element_blank(),
                axis.ticks.x = ggplot2::element_blank(),
                panel.grid.major.y = ggplot2::element_line(
                    color = "grey90", linewidth = 0.35
                ),
                plot.margin = ggplot2::margin(6, 6, 4, 3)
            )

        intersection_matrix <- ggplot2::ggplot() +
            ggplot2::geom_rect(
                data = row_background,
                ggplot2::aes(
                    xmin = -Inf, xmax = Inf,
                    ymin = y - 0.5, ymax = y + 0.5, fill = fill
                ),
                color = NA
            ) +
            ggplot2::scale_fill_identity() +
            ggplot2::geom_point(
                data = all_points,
                ggplot2::aes(x = intersection, y = y),
                color = "grey82", size = inactive_point_size
            ) +
            ggplot2::geom_segment(
                data = segment_data,
                ggplot2::aes(
                    x = intersection, xend = intersection,
                    y = minimum, yend = maximum
                ),
                color = "grey12", linewidth = connector_width
            ) +
            ggplot2::geom_point(
                data = active_points,
                ggplot2::aes(x = intersection, y = y),
                color = "grey12", size = active_point_size
            ) +
            ggplot2::scale_x_discrete(
                expand = ggplot2::expansion(add = 0.65),
                guide = ggplot2::guide_axis(n.dodge = intersection_label_rows)
            ) +
            ggplot2::scale_y_continuous(
                limits = c(0.5, length(method_order) + 0.5),
                breaks = NULL,
                expand = ggplot2::expansion(mult = c(0, 0))
            ) +
            ggplot2::labs(x = "Intersection pattern", y = NULL) +
            common_theme +
            ggplot2::theme(
                axis.ticks.y = ggplot2::element_blank(),
                axis.text.x = ggplot2::element_text(
                    size = intersection_label_size,
                    angle = if (rotate_intersection_labels) 90 else 0,
                    hjust = if (rotate_intersection_labels) 1 else 0.5,
                    vjust = if (rotate_intersection_labels) 0.5 else 0.5
                ),
                plot.margin = ggplot2::margin(4, 6, 6, 3)
            )

        left_column_width <- 0.65
        upper_left_spacer <- ggplot2::ggplot() +
            ggplot2::theme_void() +
            ggplot2::theme(plot.margin = ggplot2::margin(8, 4, 2, 10))

        patchwork::wrap_plots(
            A = upper_left_spacer,
            B = intersection_bar,
            C = method_bar,
            D = intersection_matrix,
            design = "
                AB
                CD
            ",
            widths = c(
                left_column_width,
                figure_width - left_column_width
            ),
            heights = c(0.5, 1.5)
        )
    }

    if (draw_figure) {
        figure <- assemble_upset_figure()
        figure_height_mm <- if (dense_intersection_layout) 124 else 116
        figure_height <- figure_height_mm / 25.4
        grDevices::pdf(
            file = staged_figure_file,
            width = figure_width,
            height = figure_height,
            onefile = TRUE,
            family = "Helvetica",
            useDingbats = FALSE,
            version = "1.5"
        )
        print(figure)
        grDevices::dev.off()
    }
    if (any(!file.exists(staged_files)) || any(file.info(staged_files)$size == 0)) {
        stop("The staged UpSet outputs are incomplete.", call. = FALSE)
    }
    final_files <- c(intersection_file, membership_file, figure_file)
    copied <- file.copy(staged_files, final_files, overwrite = TRUE)
    if (!all(copied)) {
        stop("The UpSet outputs could not be installed.", call. = FALSE)
    }
    list(
        file = figure_file,
        width = figure_width,
        pages = as.integer(draw_figure),
        intersections = full_intersection_count,
        intersections_shown = if (draw_figure) full_intersection_count else 0L,
        taxa_in_union = nrow(membership)
    )
}

run_dataset <- function(configuration, plot_only = FALSE) {
    dataset_directory <- file.path(
        analysis_directory, configuration$dataset_id
    )
    input_path <- file.path(
        dataset_directory, "processed", configuration$input_file
    )
    table_directory <- file.path(dataset_directory, "table")
    figure_directory <- file.path(dataset_directory, "figs")
    work_directory <- file.path(dataset_directory, "work")
    dir.create(table_directory, recursive = TRUE, showWarnings = FALSE)
    dir.create(figure_directory, recursive = TRUE, showWarnings = FALSE)
    results_file <- file.path(
        table_directory,
        paste0(configuration$output_prefix, "_method_results_all_taxa.csv")
    )
    if (plot_only) {
        input_summary_file <- file.path(
            table_directory,
            paste0(
                configuration$output_prefix,
                "_analysis_input_summary.csv"
            )
        )
        if (!file.exists(results_file) || !file.exists(input_summary_file)) {
            stop(
                paste(
                    "Plot-only mode requires the completed method-results",
                    "and analysis-input-summary tables."
                ),
                call. = FALSE
            )
        }
        results <- utils::read.csv(
            results_file, stringsAsFactors = FALSE, check.names = FALSE
        )
        input_summary <- utils::read.csv(
            input_summary_file,
            stringsAsFactors = FALSE,
            check.names = FALSE
        )
        tested_taxa <- suppressWarnings(as.integer(
            input_summary$value[match("tested taxa", input_summary$item)]
        ))
        if (length(tested_taxa) != 1L || !is.finite(tested_taxa) ||
            tested_taxa < 1L) {
            stop(
                "The completed input summary has no valid tested-taxa count.",
                call. = FALSE
            )
        }
        results$significant <- as.logical(results$significant)
        figure <- make_upset_figure(
            results, tested_taxa, configuration,
            table_directory, figure_directory
        )
        if (length(figure$file)) {
            message("Updated ", figure$file)
        } else {
            message("Updated intersection tables for ", configuration$dataset_id)
        }
        return(invisible(figure))
    }

    if (!file.exists(input_path)) {
        stop(
            sprintf(
                "Prepared input is unavailable for %s: %s",
                configuration$dataset_id, input_path
            ),
            call. = FALSE
        )
    }
    dir.create(work_directory, recursive = TRUE, showWarnings = FALSE)
    staging_directory <- tempfile(
        paste0(configuration$dataset_id, "-outputs-"),
        tmpdir = work_directory
    )
    staging_table_directory <- file.path(staging_directory, "table")
    staging_figure_directory <- file.path(staging_directory, "figs")
    dir.create(staging_table_directory, recursive = TRUE, showWarnings = FALSE)
    dir.create(staging_figure_directory, recursive = TRUE, showWarnings = FALSE)
    on.exit(unlink(staging_directory, recursive = TRUE, force = TRUE), add = TRUE)

    validated <- validate_analysis_input(
        readRDS(input_path), configuration
    )
    evaluation_taxa <- rownames(validated$counts)

    formulas <- formulas_for_dataset(configuration)
    counts <- validated$fitting_counts
    metadata <- validated$metadata
    set.seed(configuration$seed)

    families <- list(
        execute_family(
            "SACAT", evaluation_taxa, "SACAT",
            function() run_sacat(
                counts, metadata, configuration, formulas, evaluation_taxa,
                staging_figure_directory
            )
        ),
        execute_family(
            "MaAsLin3", evaluation_taxa, "maaslin3",
            function() run_maaslin3(
                counts, metadata, configuration, formulas,
                work_directory, evaluation_taxa
            )
        ),
        execute_family(
            "ZINQ", evaluation_taxa, "ZINQ",
            function() run_zinq(
                counts, metadata, configuration, evaluation_taxa
            )
        ),
        execute_family(
            "ANCOM-BC2", evaluation_taxa, "ANCOMBC",
            function() run_ancombc2(
                counts, metadata, configuration, formulas, evaluation_taxa
            )
        ),
        execute_family(
            "LinDA", evaluation_taxa, "MicrobiomeStat",
            function() run_linda(
                counts, metadata, configuration, formulas, evaluation_taxa
            )
        ),
        execute_family(
            "corncob", evaluation_taxa, "corncob",
            function() run_corncob(
                counts, metadata, configuration, formulas, evaluation_taxa
            )
        ),
        execute_family(
            "edgeR", evaluation_taxa, "edgeR",
            function() run_edger(
                counts, metadata, configuration, formulas, evaluation_taxa
            )
        ),
        execute_family(
            "DESeq2", evaluation_taxa, "DESeq2",
            function() run_deseq2(
                counts, metadata, configuration, formulas, evaluation_taxa
            )
        ),
        execute_family(
            "metagenomeSeq", evaluation_taxa, "metagenomeSeq",
            function() run_metagenomeseq(
                counts, metadata, configuration, formulas, evaluation_taxa
            )
        )
    )
    results <- do.call(rbind, lapply(families, `[[`, "rows"))
    results$significant <- discovery_calls(results, configuration)
    status <- do.call(rbind, lapply(families, `[[`, "status"))
    status$discoveries <- vapply(status$family, function(family) {
        sum(results$significant[results$family == family])
    }, integer(1))
    results$method <- factor(results$method, levels = method_order)
    results <- results[order(results$method, results$taxon), , drop = FALSE]
    results$method <- as.character(results$method)
    results$dataset <- configuration$dataset_id
    results$reference_group <- configuration$reference
    results$comparison_group <- configuration$comparison
    results$model_formula <- ifelse(
        results$family == "MaAsLin3", formulas$maaslin_text,
        ifelse(results$family == "ZINQ", formulas$zinq_text, formulas$full_text)
    )
    results <- results[, c(
        "dataset", "taxon", "method", "family", "component",
        "reference_group", "comparison_group", "model_formula",
        "available", "reason", "p_value", "p_value_unfiltered",
        "p_for_bh", "q_value", "native_q_value", "significant",
        "estimate", "statistic", "effect_definition",
        "components_used", "sensitivity_passed"
    )]
    status$dataset <- configuration$dataset_id
    status <- status[, c(
        "dataset", "family", "package", "version", "status",
        "available_results", "total_results", "discoveries",
        "elapsed_seconds", "note"
    )]
    availability_summary <- stats::aggregate(
        cbind(available, significant) ~ method + family + component,
        results,
        sum
    )
    availability_summary <- availability_summary[
        match(method_order, availability_summary$method), , drop = FALSE
    ]
    discovery_summary <- availability_summary[
        , c("method", "family", "component", "significant"), drop = FALSE
    ]
    names(discovery_summary)[
        names(discovery_summary) == "significant"
    ] <- "discoveries"
    input_summary <- data.frame(
        item = c(
            "dataset", "reference samples", "comparison samples",
            "tested taxa", "normalization rows including Other_unmodeled",
            "median retained fraction of original reads",
            "minimum retained fraction of original reads",
            "multiplicity family", "significance threshold"
        ),
        value = c(
            configuration$dataset_id,
            sum(metadata$group == configuration$reference),
            sum(metadata$group == configuration$comparison),
            nrow(validated$counts),
            nrow(validated$fitting_counts),
            format(median(validated$retained_fraction), digits = 5),
            format(min(validated$retained_fraction), digits = 5),
            paste0(nrow(validated$counts),
                   " prespecified taxa per result set"),
            if (configuration$dataset_id == "cdi_schubert")
                "BH-adjusted p < 0.05" else "BH-adjusted p <= 0.05"
        ),
        stringsAsFactors = FALSE
    )

    status_for_export <- status[, setdiff(
        names(status), c("available_results", "total_results")
    ), drop = FALSE]
    failed_families <- status$family[status$status == "failed"]
    empty_result_sets <- availability_summary$method[
        availability_summary$available == 0L
    ]
    if (length(failed_families) || length(empty_result_sets)) {
        details <- c(
            if (length(failed_families)) {
                paste0("failed families: ", paste(failed_families, collapse = ", "))
            },
            if (length(empty_result_sets)) {
                paste0(
                    "result sets without an available test: ",
                    paste(empty_result_sets, collapse = ", ")
                )
            }
        )
        stop(
            sprintf(
                "%s did not complete every required result set (%s).",
                configuration$dataset_id, paste(details, collapse = "; ")
            ),
            call. = FALSE
        )
    }

    staged_results_file <- file.path(
        staging_table_directory, basename(results_file)
    )
    staged_status_file <- file.path(
        staging_table_directory,
        paste0(configuration$output_prefix, "_method_status.csv")
    )
    staged_discovery_file <- file.path(
        staging_table_directory,
        paste0(configuration$output_prefix, "_discovery_summary.csv")
    )
    staged_input_file <- file.path(
        staging_table_directory,
        paste0(configuration$output_prefix, "_analysis_input_summary.csv")
    )
    utils::write.csv(
        results, staged_results_file, row.names = FALSE, na = ""
    )
    utils::write.csv(
        status_for_export, staged_status_file, row.names = FALSE, na = ""
    )
    utils::write.csv(
        discovery_summary, staged_discovery_file, row.names = FALSE, na = ""
    )
    utils::write.csv(
        input_summary, staged_input_file, row.names = FALSE, na = ""
    )

    figure <- make_upset_figure(
        results, nrow(validated$counts), configuration,
        staging_table_directory, staging_figure_directory
    )
    staged_profile_file <- file.path(
        staging_figure_directory,
        paste0(configuration$output_prefix, "_sacat_profile.pdf")
    )
    staged_files <- c(
        staged_results_file,
        staged_status_file,
        staged_discovery_file,
        staged_input_file,
        file.path(
            staging_table_directory,
            paste0(configuration$output_prefix, "_upset_intersections.csv")
        ),
        file.path(
            staging_table_directory,
            paste0(
                configuration$output_prefix,
                "_upset_intersection_membership.csv"
            )
        ),
        figure$file,
        staged_profile_file,
        file.path(staging_directory, "sacat_fit.rds")
    )
    if (!all(file.exists(staged_files))) {
        stop("The staged output set is incomplete.", call. = FALSE)
    }
    destinations <- c(
        rep(table_directory, 6L),
        rep(figure_directory, length(figure$file) + 1L),
        work_directory
    )
    final_files <- file.path(destinations, basename(staged_files))
    copied <- mapply(
        file.copy, staged_files, final_files,
        MoreArgs = list(overwrite = TRUE),
        USE.NAMES = FALSE
    )
    if (!all(copied)) {
        stop("Could not replace the completed output set.", call. = FALSE)
    }
    figure$file <- file.path(figure_directory, basename(figure$file))
    message(
        configuration$dataset_id, ": ", figure$taxa_in_union,
        " taxa in ", figure$intersections, " intersections",
        if (length(figure$file)) paste0("; ", figure$file)
    )
    invisible(list(
        results = results,
        status = status,
        discovery_summary = discovery_summary,
        figure = figure
    ))
}

requested_datasets <- if (length(dataset_arguments)) {
    unique(sub("^--dataset=", "", dataset_arguments))
} else {
    names(dataset_configurations)
}
if (length(dataset_arguments) > 1L ||
    any(!requested_datasets %in% names(dataset_configurations))) {
    stop(
        sprintf(
            "Dataset must be one of: %s.",
            paste(names(dataset_configurations), collapse = ", ")
        ),
        call. = FALSE
    )
}
for (dataset_id in requested_datasets) {
    run_dataset(dataset_configurations[[dataset_id]], plot_only = plot_only)
}
