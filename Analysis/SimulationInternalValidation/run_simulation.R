#!/usr/bin/env Rscript
# Model-based simulation of structural absence and conditional abundance.

# Original full library sizes in the Schubert healthy-control and CDI groups.
schubert_depths <- function() {
    list(
        control = c(
            6078, 6822, 7936, 6592, 5228, 2235, 5764, 5448, 7226, 7253,
            5801, 6706, 7809, 4303, 5856, 6999, 9747, 8218, 4675, 4798,
            4083, 6117, 3014, 4866, 4769, 3885, 6429, 5383, 6486, 6251,
            5894, 4579, 5520, 3744, 4806, 5451, 5955, 6911, 6632, 7426,
            6741, 5599, 6366, 5363, 4335, 4510, 4874, 6782, 4632, 8463,
            8163, 16221, 5302, 6272, 7281, 4851, 3933, 4581, 5764, 4229,
            4884, 5766, 5642, 5448, 5185, 5904, 6856, 3541, 4926, 3753,
            4009, 4270, 5041, 5107, 3996, 5886, 5252, 7131, 6856, 5350,
            4456, 3637, 4810, 5159, 4659, 6175, 7599, 6152, 4597, 6125,
            5089, 6276, 7047, 6316, 5855, 5872, 6981, 7698, 6679, 6891,
            7019, 7520, 6241, 6888, 6749, 6965, 4039, 6884, 6530, 6348,
            6788, 4625, 4921, 6083, 6527, 5072, 6519, 6502, 5403, 6489,
            6116, 4931, 5293, 4786, 6073, 4599, 5956, 6096, 10034, 7349,
            7531, 6713, 4817, 6831, 5098, 6172, 3729, 3131, 4975, 3195,
            4829, 5536, 4054, 6974, 8429, 7228, 5736, 8231, 6564, 5373,
            3071, 5093),
        case = c(
            2974, 2749, 3411, 2844, 2508, 2301, 2617, 1669, 1976, 2004,
            8686, 2928, 2413, 1961, 2457, 3210, 2038, 2482, 2208, 2497,
            2522, 2886, 2360, 2570, 2433, 2509, 2512, 3678, 2486, 1502,
            2637, 3047, 5439, 2019, 2309, 2494, 1457, 4005, 2241, 2087,
            2005, 2701, 4772, 4284, 2535, 3216, 5670, 5070, 5454, 4765,
            4345, 5435, 5875, 5572, 4135, 5044, 3531, 6052, 4212, 4875,
            5895, 4489, 5202, 5789, 5693, 6603, 3691, 3652, 4962, 4015,
            4476, 4056, 4703, 5692, 5203, 7174, 5555, 6093, 5060, 5401,
            2722, 4300, 4817, 4405, 3401, 3543, 5550, 6123, 5818, 4260,
            5119)
    )
}

effect_levels <- function() {
    gap <- c(0.08, 0.16, 0.24, 0.32)
    balanced_delta <- c(0.8, 1.5, 2.0, 2.6)
    abundance <- c(0.30, 0.40, 0.50, 0.60, 0.75, 1.20)
    joint_delta <- c(0.4, 0.6, 0.8, 1.0, 1.5, 1.8)
    joint_abundance <- c(0.2, 0.4, 0.5, 0.6, 0.8, 1.4)
    data.frame(
        scenario = rep(c("null", "a", "b", "c", "d"), c(1L, 4L, 4L, 6L, 6L)),
        level = c(0L, 1:4, 1:4, 1:6, 1:6),
        fixed_effect = c(0, gap, balanced_delta, abundance, joint_delta),
        fixed_delta = c(0, rep(0, 4), balanced_delta, rep(0, 6), joint_delta),
        fixed_abs_zeta = c(0, rep(NA_real_, 8), abundance, joint_abundance),
        detection_gap_target = c(0, gap, rep(0, 4), rep(NA_real_, 12))
    )
}

simulation_grid <- function() {
    effects <- effect_levels()
    sizes <- data.frame(n_control = c(80L, 100L, 120L, 152L),
                        n_case = c(80L, 100L, 120L, 91L))
    id <- expand.grid(effect = seq_len(nrow(effects)), size = seq_len(nrow(sizes)),
                      depth_design = c("matched", "cdi"), z_strength = c(0, 0.25, 0.50, 0.75),
                      KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    grid <- data.frame(setting_index = seq_len(nrow(id)), sizes[id$size, , drop = FALSE],
                       depth_design = id$depth_design, z_strength = id$z_strength,
                       with_covariate = id$z_strength != 0, effects[id$effect, , drop = FALSE],
                       row.names = NULL)
    grid$K <- ifelse(grid$scenario == "null", 0L, 10L)
    grid$setting_id <- with(grid, sprintf("%d_%d_%s_z%.2f_%s_L%d",
                            n_control, n_case, depth_design, z_strength, scenario, level))
    grid$n_replications <- 100L
    grid
}

# Gauss-Hermite integration for two independent standard normal variables.
matching_quadrature <- local({
    rule <- NULL
    function() {
        if (is.null(rule)) {
            order <- 56L
            jacobi <- matrix(0, order, order)
            i <- seq_len(order - 1L)
            jacobi[cbind(i, i + 1L)] <- jacobi[cbind(i + 1L, i)] <- sqrt(i)
            decomp <- eigen(jacobi, symmetric = TRUE)
            rule <<- list(nodes = decomp$values, weights = decomp$vectors[1L, ]^2)
        }
        rule
    }
})

# Probability of at least one read, averaged over a common depth distribution.
matching_depth_detection <- local({
    saved <- new.env(parent = emptyenv())
    function(depth_design) {
        if (exists(depth_design, saved, inherits = FALSE)) return(saved[[depth_design]])

        if (depth_design == "cdi") {
            pools <- schubert_depths()
            depths <- unlist(pools, use.names = FALSE)
            weights <- unlist(lapply(pools, function(n) rep(0.5 / length(n), length(n))),
                              use.names = FALSE)
            detect <- function(eta) {
                log_miss <- stats::plogis(eta, lower.tail = FALSE, log.p = TRUE)
                drop(-expm1(outer(log_miss, depths)) %*% weights)
            }
        } else if (depth_design == "matched") {
            # Integer depth probabilities under rounding of the lognormal draw.
            mu <- log(8000)
            sdlog <- 0.45
            upper <- ceiling(stats::qlnorm(1e-14, mu, sdlog, lower.tail = FALSE))
            depths <- seq_len(upper)
            weights <- -diff(stats::plnorm(c(0.5, depths + 0.5), mu, sdlog,
                                           lower.tail = FALSE))
            weights <- weights / sum(weights)
            # Tabulate the integer-depth expectation once for all root evaluations.
            knots <- seq(-44, 0, by = 0.02)
            values <- vapply(knots, function(eta) {
                log_miss <- stats::plogis(eta, lower.tail = FALSE, log.p = TRUE)
                sum(-expm1(depths * log_miss) * weights)
            }, numeric(1))
            interpolate <- stats::splinefun(knots, values, method = "natural")
            detect <- function(eta) {
                pmax(0, pmin(1, interpolate(pmax(-44, pmin(0, eta)))))
            }
        } else {
            stop("Unknown depth design: ", depth_design)
        }
        saved[[depth_design]] <- detect
        detect
    }
})

taxon_truth <- function(setting, replication) {
    # Draw the same taxon templates and targets across settings within each replication.
    set.seed(400011L + 10007L * replication)
    j <- 50L
    template_eta <- qlogis((3 / 8000) * 2^runif(j))
    rho0 <- runif(j, 0.10, 0.20)
    selected <- sample.int(j, 10L)
    scenario <- setting$scenario
    designated <- seq_len(j) %in% selected & scenario != "null"
    truth <- data.frame(taxon = sprintf("Taxon_%03d", seq_len(j)), designated = designated,
                        alpha0 = qlogis(rho0), template_eta = template_eta, eta0 = template_eta,
                        sigma = log(2), sa_prob0 = rho0, delta = 0, zeta = 0,
                        psi = setting$z_strength, phi = setting$z_strength,
                        detection_control = NA_real_, detection_case = NA_real_)
    truth$delta[designated] <- setting$fixed_delta
    if (scenario %in% c("c", "d")) {
        # The same five taxa increase in abundance across levels of (c) and (d).
        set.seed(617429L + 10007L * replication)
        signs <- sample(rep(c(-1, 1), each = 5L))
        truth$zeta[selected] <- signs * setting$fixed_abs_zeta
    }

    rule <- matching_quadrature()
    depth_detection <- matching_depth_detection(setting$depth_design)
    sigma <- log(2)
    phi <- psi <- setting$z_strength
    sd_mark <- sqrt(phi^2 + sigma^2)
    nodes <- rule$nodes
    weights <- rule$weights
    conditional_z <- outer(phi * nodes, sigma * nodes, "+") / sd_mark
    presence_weights <- function(alpha) {
        weights * drop(plogis(-(alpha + psi * conditional_z)) %*% weights)
    }
    read_detection <- function(eta) depth_detection(eta + sd_mark * nodes)
    for (k in seq_len(j)) {
        present0 <- presence_weights(truth$alpha0[k])
        eta <- template_eta[k]
        anchor <- read_detection(eta)
        if (designated[k] && scenario %in% c("a", "b")) {
            # Anchor group 1 at the template and solve for group 0's abundance.
            present1 <- presence_weights(truth$alpha0[k] + truth$delta[k])
            d1 <- sum(present1 * anchor)
            residual <- function(zeta) {
                d1 - sum(present0 * read_detection(eta - zeta)) - setting$detection_gap_target
            }
            truth$zeta[k] <- uniroot(residual, c(0, 32), tol = 1e-12)$root
            truth$eta0[k] <- eta - truth$zeta[k]
            d0 <- sum(present0 * read_detection(truth$eta0[k]))
        } else {
            d0 <- sum(present0 * anchor)
            d1 <- d0
            if (designated[k]) {
                present1 <- presence_weights(truth$alpha0[k] + truth$delta[k])
                d1 <- sum(present1 * read_detection(eta + truth$zeta[k]))
            }
        }
        truth$detection_control[k] <- d0
        truth$detection_case[k] <- d1
    }
    truth$p0 <- plogis(truth$eta0)
    truth$sa_effect <- truth$delta != 0
    truth$ra_effect <- truth$zeta != 0
    truth$omnibus_effect <- truth$sa_effect | truth$ra_effect
    stopifnot(identical(truth$sa_effect, designated & scenario %in% c("b", "d")),
              identical(truth$ra_effect, designated))
    if (scenario %in% c("a", "b")) {
        achieved <- with(truth[designated, ], detection_case - detection_control)
        stopifnot(all(truth$zeta[designated] > 0),
                  all(abs(achieved - setting$detection_gap_target) < 1e-9))
    }
    truth
}

simulate_dataset <- function(setting, replication) {
    truth <- taxon_truth(setting, replication)
    n0 <- setting$n_control
    n1 <- setting$n_case
    n <- n0 + n1
    group <- rep(0:1, c(n0, n1))
    seed_offset <- 10007L * replication
    set.seed(120212L + seed_offset)
    if (setting$depth_design == "matched") {
        control <- as.integer(round(rlnorm(n0, log(8000), 0.45)))
        depth <- c(control, control[sample.int(n0, n1, replace = FALSE)])
    } else {
        pools <- schubert_depths()
        depth <- as.integer(c(sample(pools$control, n0, replace = TRUE),
                              sample(pools$case, n1, replace = TRUE)))
    }
    metadata <- data.frame(group = factor(group, levels = 0:1, labels = c("control", "case")),
                           group_num = group, reads = depth, log_depth = as.numeric(scale(log(depth))),
                           row.names = sprintf("Sample_%03d", seq_len(n)))
    set.seed(234523L + seed_offset)
    z <- rnorm(n)
    if (setting$with_covariate) metadata$z <- z
    set.seed(319853L + seed_offset)
    j <- nrow(truth)
    u <- matrix(runif(n * j), nrow = n)
    epsilon <- matrix(rnorm(n * j), nrow = n)
    alpha <- sweep(outer(group, truth$delta) + outer(z, truth$psi), 2L, truth$alpha0, "+")
    eta <- sweep(outer(group, truth$zeta) + outer(z, truth$phi), 2L, truth$eta0, "+")
    absent <- u < plogis(alpha)
    probability <- plogis(eta + sweep(epsilon, 2L, truth$sigma, "*"))
    probability[absent] <- 0
    background <- 1 - rowSums(probability)
    stopifnot(all(background >= 0), all(depth > 0L))
    probability <- cbind(probability, background)

    # A separate multinomial draw for every setting and replication.
    set.seed(100000000L + 1000L * (setting$setting_index - 1L) + replication)
    counts <- vapply(seq_len(n), function(i) {
        as.integer(rmultinom(1L, depth[i], probability[i, ]))
    }, integer(j + 1L))
    dimnames(counts) <- list(c(truth$taxon, "Other_unmodeled"), rownames(metadata))
    list(counts = counts, metadata = metadata, depth = depth, evaluation_taxa = truth$taxon,
         truth = truth, setting = setting)
}

# Differential-abundance tests

`%||%` <- function(x, y) {
    if (is.null(x) || length(x) == 0L) y else x
}

stopf <- function(fmt, ...) stop(sprintf(fmt, ...), call. = FALSE)

clamp <- function(x, lower, upper) pmin(pmax(x, lower), upper)

safe_dir_create <- function(path) {
    if (!dir.exists(path)) {
        ok <- dir.create(path, recursive = TRUE, showWarnings = FALSE)
        if (!ok && !dir.exists(path)) stopf("Could not create directory: %s", path)
    }
    invisible(path)
}

collapse_text <- function(x) {
    x <- unique(trimws(as.character(x)))
    x <- x[!is.na(x) & nzchar(x)]
    if (!length(x)) NA_character_ else paste(x, collapse = " | ")
}

safe_capture <- function(expr) {
    warnings <- character()
    started <- proc.time()[["elapsed"]]
    value <- tryCatch(
        withCallingHandlers(
            expr,
            warning = function(w) {
                warnings <<- c(warnings, conditionMessage(w))
                invokeRestart("muffleWarning")
            }
        ),
        error = function(e) structure(
            list(message = conditionMessage(e)), class = "sacat_sim_error"
        )
    )
    elapsed <- proc.time()[["elapsed"]] - started
    list(value = value, warnings = unique(warnings), elapsed = elapsed)
}

is_sim_error <- function(x) inherits(x, "sacat_sim_error")

cauchy_combine <- function(p_values, weights = NULL) {
    p_values <- as.numeric(p_values)
    keep <- is.finite(p_values) & p_values >= 0 & p_values <= 1
    if (!any(keep)) return(NA_real_)
    p_values <- clamp(p_values[keep], 1e-15, 1 - 1e-15)
    if (is.null(weights)) {
        weights <- rep(1 / length(p_values), length(p_values))
    } else {
        weights <- as.numeric(weights)[keep]
        if (length(weights) != length(p_values) || any(!is.finite(weights)) ||
            any(weights < 0) || sum(weights) <= 0) {
            return(NA_real_)
        }
        weights <- weights / sum(weights)
    }
    statistic <- sum(weights * tan((0.5 - p_values) * pi))
    clamp(1 - stats::pcauchy(statistic), 0, 1)
}

first_existing_column <- function(data, candidates) {
    candidates <- candidates[candidates %in% names(data)]
    if (!length(candidates)) return(NULL)
    candidates[[1L]]
}

as_numeric_column <- function(data, candidates) {
    column <- first_existing_column(data, candidates)
    if (is.null(column)) return(rep(NA_real_, nrow(data)))
    suppressWarnings(as.numeric(data[[column]]))
}

method_result_template <- function(taxa, method, component, status,
                                   elapsed = NA_real_) {
    data.frame(
        taxon = taxa,
        method = method,
        component = component,
        p_value = NA_real_,
        package_q_value = NA_real_,
        estimate = NA_real_,
        standard_error = NA_real_,
        statistic = NA_real_,
        available = FALSE,
        status = status,
        warning = NA_character_,
        method_detail = NA_character_,
        abundance_induced_flag = NA,
        passed_sensitivity = NA,
        structural_zero_control = NA,
        structural_zero_case = NA,
        runtime_seconds = elapsed,
        runtime_seconds_total_setting = NA_real_,
        p_tau_025 = NA_real_,
        p_tau_050 = NA_real_,
        p_tau_075 = NA_real_,
        stringsAsFactors = FALSE
    )
}

valid_p <- function(x) is.finite(x) & x >= 0 & x <= 1

analysis_terms <- function(simulation, group = "group", depth = FALSE) {
    c(
        group,
        if (isTRUE(simulation$setting$with_covariate)) "z",
        if (depth) "log_depth"
    )
}

analysis_formula <- function(simulation, response = NULL,
                             group = "group", depth = FALSE) {
    stats::reformulate(
        analysis_terms(simulation, group, depth),
        response = response
    )
}

analysis_formula_text <- function(simulation, depth = FALSE,
                                  include_tilde = TRUE) {
    paste0(
        if (include_tilde) "~ " else "",
        paste(analysis_terms(simulation, depth = depth), collapse = " + ")
    )
}

run_sacat <- function(simulation) {
    taxa <- simulation$evaluation_taxa
    captured <- safe_capture(
        SACAT::sacat(
            counts = simulation$counts[taxa, , drop = FALSE],
            metadata = simulation$metadata,
            formula = analysis_formula(simulation),
            group = "group",
            library_size = "reads",
            taxa_are_rows = TRUE,
            reference = "control",
            p_adjust_method = "BH",
            component = "all",
            full_output = FALSE
        )
    )
    if (is_sim_error(captured$value)) {
        status <- paste0("error: ", captured$value$message)
        return(rbind(
            method_result_template(
                taxa, "SACAT", "structural_absence", status, captured$elapsed
            ),
            method_result_template(
                taxa, "SACAT", "present_conditional_abundance", status,
                captured$elapsed
            ),
            method_result_template(
                taxa, "SACAT", "omnibus", status, captured$elapsed
            )
        ))
    }

    fit <- captured$value
    result <- fit$results
    diagnostics <- fit$diagnostics
    result <- result[match(taxa, result$taxon), , drop = FALSE]
    diagnostics <- diagnostics[match(taxa, diagnostics$taxon), , drop = FALSE]

    structural <- method_result_template(
        taxa, "SACAT", "structural_absence", "unavailable", captured$elapsed
    )
    structural$p_value <- suppressWarnings(as.numeric(
        result$p_structural_absence
    ))
    structural$package_q_value <- suppressWarnings(as.numeric(
        result$p_adj_structural_absence
    ))
    structural$statistic <- suppressWarnings(as.numeric(
        result$z_structural_absence
    ))
    structural$available <- valid_p(structural$p_value) &
        as.logical(diagnostics$formed_structural_absence)
    structural$status <- ifelse(
        structural$available &
            as.logical(diagnostics$regular_structural_absence),
        "ok",
        as.character(diagnostics$reason_structural_absence)
    )

    abundance <- method_result_template(
        taxa, "SACAT", "present_conditional_abundance", "unavailable",
        captured$elapsed
    )
    abundance$p_value <- suppressWarnings(as.numeric(
        result$p_relative_abundance
    ))
    abundance$package_q_value <- suppressWarnings(as.numeric(
        result$p_adj_relative_abundance
    ))
    abundance$estimate <- suppressWarnings(as.numeric(
        result$estimate_relative_abundance
    ))
    abundance$standard_error <- suppressWarnings(as.numeric(
        result$se_relative_abundance
    ))
    abundance$statistic <- suppressWarnings(as.numeric(
        result$z_relative_abundance
    ))
    abundance$available <- valid_p(abundance$p_value) &
        as.logical(diagnostics$formed_relative_abundance)
    abundance$status <- ifelse(
        abundance$available,
        "ok",
        as.character(diagnostics$reason_relative_abundance)
    )

    structural$warning <- as.character(
        diagnostics$warning_structural_absence
    )
    abundance$warning <- as.character(
        diagnostics$warning_relative_abundance
    )
    omnibus <- method_result_template(
        taxa, "SACAT", "omnibus", "unavailable", captured$elapsed
    )
    omnibus$p_value <- as.numeric(result$p_omnibus)
    omnibus$package_q_value <- as.numeric(result$p_adj_omnibus)
    omnibus$available <- valid_p(omnibus$p_value) &
        (structural$available | abundance$available)
    omnibus$status <- ifelse(
        omnibus$available, "ok",
        ifelse(
            !structural$available & !abundance$available,
            "both_components_unavailable", "nonfinite_p_value"
        )
    )
    rbind(structural, abundance, omnibus)
}

maaslin_result_frame <- function(fit, component, output_dir) {
    candidate <- if (component == "abundance") {
        fit$fit_data_abundance %||% fit$abundance
    } else {
        fit$fit_data_prevalence %||% fit$prevalence
    }
    if (is.data.frame(candidate)) return(candidate)
    if (is.list(candidate) && is.data.frame(candidate$results)) {
        return(candidate$results)
    }
    if (is.list(fit) && is.data.frame(fit$results)) return(fit$results)

    files <- list.files(
        output_dir,
        pattern = "(all_results|results).*\\.(tsv|txt|csv)$",
        recursive = TRUE, full.names = TRUE, ignore.case = TRUE
    )
    for (file in files) {
        data <- tryCatch(
            if (grepl("\\.csv$", file, ignore.case = TRUE)) {
                utils::read.csv(file, check.names = FALSE)
            } else {
                utils::read.delim(file, check.names = FALSE)
            },
            error = function(e) NULL
        )
        if (is.data.frame(data) && nrow(data)) return(data)
    }
    NULL
}

select_maaslin_row <- function(data, taxon, component) {
    if (is.null(data) || !is.data.frame(data) || !nrow(data)) return(NULL)
    required <- c("feature", "metadata", "value")
    if (!all(required %in% names(data))) {
        stop("MaAsLin 3 results do not contain feature, metadata and value.")
    }
    use <- data$feature == taxon & data$metadata == "group" & data$value == "case"
    if ("model" %in% names(data)) {
        type <- if (component == "abundance") c("linear", "abundance") else c("logistic", "prevalence")
        use <- use & tolower(as.character(data$model)) %in% type
    }
    index <- which(use)
    if (length(index) > 1L) stop("Multiple MaAsLin 3 group contrasts for ", taxon)
    if (length(index)) data[index, , drop = FALSE] else NULL
}

extract_maaslin_component <- function(data, taxa, component, elapsed, warnings) {
    component_label <- if (component == "abundance") {
        "detected_log_abundance"
    } else {
        "observed_prevalence"
    }
    output <- method_result_template(
        taxa, "MaAsLin 3", component_label, "row_unavailable", elapsed
    )
    output$warning <- collapse_text(warnings)
    for (j in seq_along(taxa)) {
        row <- select_maaslin_row(data, taxa[j], component)
        if (is.null(row)) next
        output$p_value[j] <- as_numeric_column(
            row, c("pval_individual", "pval", "p_value", "pvalue")
        )[1L]
        output$package_q_value[j] <- as_numeric_column(
            row, c("qval_individual", "qval", "q_value", "qvalue")
        )[1L]
        output$estimate[j] <- as_numeric_column(
            row, c("coef", "coefficient", "estimate")
        )[1L]
        output$standard_error[j] <- as_numeric_column(
            row, c("stderr", "std_error", "se")
        )[1L]
        output$statistic[j] <- as_numeric_column(
            row, c("stat", "test_statistic", "z")
        )[1L]
        output$available[j] <- valid_p(output$p_value[j])
        error_column <- first_existing_column(row, c("error", "warning"))
        error_text <- if (is.null(error_column)) NA_character_ else {
            collapse_text(row[[error_column]])
        }
        output$method_detail[j] <- error_text
        if (component == "prevalence") {
            output$abundance_induced_flag[j] <- !is.na(error_text) &&
                grepl("abundance|induced", error_text, ignore.case = TRUE)
        }
        output$status[j] <- if (output$available[j]) {
            "ok"
        } else if (!is.na(error_text)) {
            error_text
        } else {
            "nonfinite_p_value"
        }
    }
    output
}

run_edger <- function(simulation) {
    taxa <- simulation$evaluation_taxa
    captured <- safe_capture({
        design <- stats::model.matrix(
            analysis_formula(simulation), data = simulation$metadata
        )
        coefficient <- grep("^group", colnames(design))
        if (length(coefficient) != 1L) {
            stop("Could not identify the edgeR group coefficient.")
        }
        dge <- edgeR::DGEList(counts = simulation$counts)
        keep <- edgeR::filterByExpr(dge, design = design)
        if (!any(rownames(dge)[keep] %in% taxa)) {
            return(method_result_template(taxa, "edgeR", "general_abundance",
                                          "filterByExpr_excluded"))
        }
        dge <- dge[keep, , keep.lib.sizes = FALSE]
        dge <- edgeR::calcNormFactors(dge, method = "TMM")
        dge <- edgeR::estimateDisp(dge, design = design, robust = TRUE)
        fit <- edgeR::glmQLFit(dge, design = design, robust = TRUE)
        test <- edgeR::glmQLFTest(fit, coef = coefficient)
        table <- edgeR::topTags(test, n = Inf, sort.by = "none")$table
        list(table = table, keep = keep)
    })
    output <- method_result_template(
        taxa, "edgeR", "general_abundance", "filtered_or_unavailable",
        captured$elapsed
    )
    output$warning <- collapse_text(captured$warnings)
    if (is_sim_error(captured$value)) {
        output$status <- paste0("error: ", captured$value$message)
        return(output)
    }
    table <- captured$value$table
    matched <- match(taxa, rownames(table))
    present <- !is.na(matched)
    output$p_value[present] <- suppressWarnings(as.numeric(
        table$PValue[matched[present]]
    ))
    output$package_q_value[present] <- suppressWarnings(as.numeric(
        table$FDR[matched[present]]
    ))
    output$estimate[present] <- suppressWarnings(as.numeric(
        table$logFC[matched[present]]
    ))
    output$statistic[present] <- suppressWarnings(as.numeric(
        table$F[matched[present]]
    ))
    output$available <- valid_p(output$p_value)
    output$status <- ifelse(output$available, "ok", "filterByExpr_excluded")
    output
}

run_deseq2 <- function(simulation) {
    taxa <- simulation$evaluation_taxa
    captured <- safe_capture({
        col_data <- simulation$metadata[, analysis_terms(simulation), drop = FALSE]
        dds <- DESeq2::DESeqDataSetFromMatrix(
            countData = round(simulation$counts),
            colData = col_data,
            design = if (isTRUE(simulation$setting$with_covariate)) {
                ~ z + group
            } else {
                ~ group
            }
        )
        dds <- DESeq2::DESeq(
            dds,
            test = "Wald",
            fitType = "parametric",
            sfType = "poscounts",
            betaPrior = FALSE,
            quiet = TRUE
        )
        coefficient <- grep(
            "group.*case.*control|group_case_vs_control",
            DESeq2::resultsNames(dds), value = TRUE, ignore.case = TRUE
        )
        if (length(coefficient) != 1L) {
            stop("Could not identify the DESeq2 group coefficient.")
        }
        result <- DESeq2::results(
            dds,
            name = coefficient,
            alpha = 0.05,
            independentFiltering = TRUE,
            cooksCutoff = TRUE
        )
        as.data.frame(result)
    })
    output <- method_result_template(
        taxa, "DESeq2", "general_abundance", "unavailable", captured$elapsed
    )
    output$warning <- collapse_text(captured$warnings)
    if (is_sim_error(captured$value)) {
        output$status <- paste0("error: ", captured$value$message)
        return(output)
    }
    table <- captured$value
    matched <- match(taxa, rownames(table))
    present <- !is.na(matched)
    output$p_value[present] <- suppressWarnings(as.numeric(
        table$pvalue[matched[present]]
    ))
    output$package_q_value[present] <- suppressWarnings(as.numeric(
        table$padj[matched[present]]
    ))
    output$estimate[present] <- suppressWarnings(as.numeric(
        table$log2FoldChange[matched[present]]
    ))
    output$standard_error[present] <- suppressWarnings(as.numeric(
        table$lfcSE[matched[present]]
    ))
    output$statistic[present] <- suppressWarnings(as.numeric(
        table$stat[matched[present]]
    ))
    output$available <- valid_p(output$p_value)
    output$status <- ifelse(
        output$available, "ok", "independent_filter_or_nonfinite_p"
    )
    output
}

find_ancom_column <- function(names_vector, prefix, term_pattern) {
    normalized <- tolower(names_vector)
    prefix_pattern <- paste0("^", tolower(prefix), "[_\\.]")
    candidates <- which(
        grepl(prefix_pattern, normalized) & grepl(term_pattern, normalized)
    )
    if (!length(candidates)) return(NA_integer_)
    candidates[[1L]]
}

run_ancombc2 <- function(simulation) {
    taxa <- simulation$evaluation_taxa
    captured <- safe_capture({
        arguments <- list(
            data = simulation$counts,
            taxa_are_rows = TRUE,
            assay_name = "counts",
            tax_level = NULL,
            aggregate_data = NULL,
            meta_data = simulation$metadata,
            fix_formula = analysis_formula_text(simulation, include_tilde = FALSE),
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
            trend = FALSE
        )
        available_arguments <- names(formals(ANCOMBC::ancombc2))
        arguments <- arguments[names(arguments) %in% available_arguments]
        fit <- suppressMessages(do.call(ANCOMBC::ancombc2, arguments))
        list(result = as.data.frame(fit$res), zeros = fit$zero_ind)
    })
    output <- method_result_template(
        taxa, "ANCOM-BC2", "general_abundance", "unavailable",
        captured$elapsed
    )
    output$warning <- collapse_text(captured$warnings)
    if (is_sim_error(captured$value)) {
        output$status <- paste0("error: ", captured$value$message)
        return(output)
    }

    zeros <- captured$value$zeros
    if (!is.null(zeros) && nrow(zeros)) {
        zero_taxa <- if ("taxon" %in% names(zeros)) zeros$taxon else rownames(zeros)
        zero_index <- match(taxa, zero_taxa)
        for (group in c("control", "case")) {
            zero_column <- paste0("structural_zero (group = ", group, ")")
            if (zero_column %in% names(zeros)) {
                output[[paste0("structural_zero_", group)]] <-
                    as.logical(zeros[[zero_column]][zero_index])
            }
        }
    }
    table <- captured$value$result
    taxon_column <- first_existing_column(
        table, c("taxon", "feature", "otu")
    )
    table_taxa <- if (is.null(taxon_column)) {
        rownames(table)
    } else {
        as.character(table[[taxon_column]])
    }
    matched <- match(taxa, table_taxa)
    present <- !is.na(matched)
    term_pattern <- "group.*case|case.*group"
    p_col <- find_ancom_column(names(table), "p", term_pattern)
    q_col <- find_ancom_column(names(table), "q", term_pattern)
    lfc_col <- find_ancom_column(names(table), "lfc", term_pattern)
    se_col <- find_ancom_column(names(table), "se", term_pattern)
    w_col <- find_ancom_column(names(table), "w", term_pattern)
    sensitivity_col <- find_ancom_column(
        names(table), "passed_ss", term_pattern
    )

    if (is.na(p_col)) {
        output$status <- "group_p_value_column_unavailable"
        return(output)
    }

    raw_p <- rep(NA_real_, length(taxa))
    raw_p[present] <- suppressWarnings(as.numeric(
        table[matched[present], p_col]
    ))
    output$p_value <- raw_p

    if (!is.na(sensitivity_col)) {
        passed <- rep(NA, length(taxa))
        passed[present] <- as.logical(
            table[matched[present], sensitivity_col]
        )
        output$passed_sensitivity <- passed
    } else {
        output$method_detail[present] <-
            "pseudocount_sensitivity_column_not_returned"
    }

    if (!is.na(q_col)) {
        output$package_q_value[present] <- suppressWarnings(as.numeric(
            table[matched[present], q_col]
        ))
    }
    if (!is.na(lfc_col)) {
        output$estimate[present] <- suppressWarnings(as.numeric(
            table[matched[present], lfc_col]
        ))
    }
    if (!is.na(se_col)) {
        output$standard_error[present] <- suppressWarnings(as.numeric(
            table[matched[present], se_col]
        ))
    }
    if (!is.na(w_col)) {
        output$statistic[present] <- suppressWarnings(as.numeric(
            table[matched[present], w_col]
        ))
    }

    output$available <- valid_p(output$p_value)
    output$status <- ifelse(output$available, "ok", "nonfinite_p_value")
    structural_zero <- (output$structural_zero_control %in% TRUE) |
        (output$structural_zero_case %in% TRUE)
    output$status[structural_zero & !output$available] <- "structural_zero"
    output
}

run_linda <- function(simulation) {
    taxa <- simulation$evaluation_taxa
    linda_formals <- names(formals(MicrobiomeStat::linda))

    arguments <- if ("feature.dat" %in% linda_formals) {
        list(
            feature.dat = simulation$counts,
            meta.dat = simulation$metadata[, analysis_terms(simulation), drop = FALSE],
            formula = analysis_formula_text(simulation),
            feature.dat.type = "count",
            prev.filter = 0,
            mean.abund.filter = 0,
            max.abund.filter = 0,
            adaptive = TRUE,
            p.adj.method = "BH",
            alpha = 0.05,
            n.cores = 1,
            verbose = FALSE
        )
    } else {
        list(
            otu.tab = simulation$counts,
            meta = simulation$metadata[, analysis_terms(simulation), drop = FALSE],
            formula = analysis_formula_text(simulation),
            type = "count",
            adaptive = TRUE,
            p.adj.method = "BH",
            alpha = 0.05,
            prev.cut = 0,
            lib.cut = 0,
            n.cores = 1
        )
    }
    arguments <- arguments[names(arguments) %in% linda_formals]

    captured <- safe_capture(
        suppressMessages(do.call(MicrobiomeStat::linda, arguments))
    )
    output <- method_result_template(
        taxa, "LinDA", "general_abundance", "unavailable",
        captured$elapsed
    )
    output$warning <- collapse_text(captured$warnings)
    if (is_sim_error(captured$value)) {
        output$status <- paste0("error: ", captured$value$message)
        return(output)
    }

    fit <- captured$value
    if (is.null(fit$output) || !is.list(fit$output)) {
        output$status <- "output_list_unavailable"
        return(output)
    }
    output_names <- names(fit$output)
    coefficient_name <- output_names[
        grepl("group.*case|case.*group", output_names, ignore.case = TRUE)
    ]
    if (length(coefficient_name) > 1L) {
        normalized <- gsub(
            "[^a-z0-9]", "", tolower(coefficient_name)
        )
        exact <- which(normalized %in% c("groupcase", "groupcasevscontrol"))
        if (length(exact)) coefficient_name <- coefficient_name[exact[1L]]
    }
    if (length(coefficient_name) != 1L) {
        output$status <- "group_output_unavailable"
        return(output)
    }

    table <- as.data.frame(fit$output[[coefficient_name]])
    matched <- match(taxa, rownames(table))
    present <- !is.na(matched)
    selected <- table[matched[present], , drop = FALSE]
    output$p_value[present] <- as_numeric_column(
        selected, c("pvalue", "p_value", "p.value")
    )
    output$package_q_value[present] <- as_numeric_column(
        selected, c("padj", "qvalue", "q_value", "adj.p")
    )
    output$estimate[present] <- as_numeric_column(
        selected, c("log2FoldChange", "coef", "estimate")
    )
    output$standard_error[present] <- as_numeric_column(
        selected, c("lfcSE", "se", "stderr", "standard_error")
    )
    output$statistic[present] <- as_numeric_column(
        selected, c("stat", "t", "z")
    )
    output$available <- valid_p(output$p_value)
    output$status <- ifelse(
        output$available, "ok", "nonfinite_p_value"
    )
    output
}

run_corncob <- function(simulation) {
    taxa <- simulation$evaluation_taxa
    rows <- vector("list", length(taxa))
    started <- proc.time()[["elapsed"]]
    for (j in seq_along(taxa)) {
        data <- data.frame(
            W = as.numeric(simulation$counts[taxa[j], ]),
            M = as.numeric(simulation$depth),
            group = simulation$metadata$group,
            z = if (isTRUE(simulation$setting$with_covariate)) simulation$metadata$z else 0
        )
        captured <- safe_capture(
            corncob::bbdml(
                formula = analysis_formula(simulation, "cbind(W, M - W)"),
                phi.formula = analysis_formula(simulation),
                data = data,
                method = "trust",
                robust = TRUE
            )
        )
        row <- method_result_template(
            taxa[j], "corncob", "general_abundance", "unavailable",
            captured$elapsed
        )
        row$warning <- collapse_text(captured$warnings)
        if (is_sim_error(captured$value)) {
            row$status <- paste0("error: ", captured$value$message)
            rows[[j]] <- row
            next
        }
        fit <- captured$value
        summary_fit <- tryCatch(summary(fit), error = function(e) NULL)
        coefficient_table <- if (is.null(summary_fit)) NULL else summary_fit$coefficients
        if (is.null(coefficient_table) || !is.matrix(coefficient_table)) {
            row$status <- "coefficient_table_unavailable"
            rows[[j]] <- row
            next
        }
        abundance_table <- coefficient_table[
            seq_len(min(fit$np.mu, nrow(coefficient_table))), , drop = FALSE
        ]
        coefficient_row <- grep(
            "group.*case|case.*group", rownames(abundance_table),
            ignore.case = TRUE
        )
        if (length(coefficient_row) != 1L) {
            row$status <- "group_coefficient_unavailable"
            rows[[j]] <- row
            next
        }
        columns <- colnames(abundance_table)
        estimate_col <- grep("estimate", columns, ignore.case = TRUE)[1L]
        se_col <- grep("std.*error|standard.*error", columns, ignore.case = TRUE)[1L]
        stat_col <- grep("t value|z value|stat", columns, ignore.case = TRUE)[1L]
        p_col <- grep("pr\\(|p.value|p value", columns, ignore.case = TRUE)[1L]
        if (is.na(p_col)) {
            row$status <- "group_p_value_unavailable"
            rows[[j]] <- row
            next
        }
        row$p_value <- suppressWarnings(as.numeric(
            abundance_table[coefficient_row, p_col]
        ))
        if (!is.na(estimate_col)) {
            row$estimate <- suppressWarnings(as.numeric(
                abundance_table[coefficient_row, estimate_col]
            ))
        }
        if (!is.na(se_col)) {
            row$standard_error <- suppressWarnings(as.numeric(
                abundance_table[coefficient_row, se_col]
            ))
        }
        if (!is.na(stat_col)) {
            row$statistic <- suppressWarnings(as.numeric(
                abundance_table[coefficient_row, stat_col]
            ))
        }
        row$available <- valid_p(row$p_value)
        row$status <- ifelse(row$available, "ok", "nonfinite_p_value")
        rows[[j]] <- row
    }
    output <- do.call(rbind, rows)
    output$runtime_seconds_total_setting <- proc.time()[["elapsed"]] - started
    output
}

run_metagenomeseq <- function(simulation) {
    taxa <- simulation$evaluation_taxa
    captured <- safe_capture({
        pheno <- Biobase::AnnotatedDataFrame(
            simulation$metadata[, analysis_terms(simulation), drop = FALSE]
        )
        object <- metagenomeSeq::newMRexperiment(
            counts = simulation$counts,
            phenoData = pheno
        )
        percentile <- metagenomeSeq::cumNormStatFast(
            object, pFlag = FALSE
        )
        object <- metagenomeSeq::cumNorm(object, p = percentile)
        design <- stats::model.matrix(
            analysis_formula(simulation), data = simulation$metadata
        )
        coefficient <- grep("^group", colnames(design))
        if (length(coefficient) != 1L) {
            stop("Could not identify the metagenomeSeq group coefficient.")
        }
        coefficient_name <- colnames(design)[coefficient]
        control <- metagenomeSeq::zigControl(
            maxit = 10L,
            verbose = FALSE
        )
        fit <- metagenomeSeq::fitZig(
            obj = object, mod = design, control = control
        )

        table <- tryCatch(
            metagenomeSeq::MRcoefs(
                fit,
                by = coefficient_name,
                coef = coefficient_name,
                number = Inf,
                group = 4,
                adjustMethod = "BH",
                eff = 0,
                counts = 0
            ),
            error = function(e) NULL
        )
        if (is.null(table)) {
            fit_slot <- methods::slot(fit, "fit")
            table <- limma::topTable(
                fit_slot,
                coef = coefficient,
                number = Inf,
                sort.by = "none",
                adjust.method = "BH"
            )
        }
        list(
            table = as.data.frame(table),
            coefficient_name = coefficient_name
        )
    })
    output <- method_result_template(
        taxa, "metagenomeSeq", "general_abundance", "unavailable",
        captured$elapsed
    )
    output$warning <- collapse_text(captured$warnings)
    if (is_sim_error(captured$value)) {
        output$status <- paste0("error: ", captured$value$message)
        return(output)
    }

    table <- captured$value$table
    coefficient_name <- captured$value$coefficient_name
    taxon_column <- first_existing_column(
        table, c("taxon", "feature", "otu")
    )
    table_taxa <- if (is.null(taxon_column)) {
        rownames(table)
    } else {
        as.character(table[[taxon_column]])
    }
    matched <- match(taxa, table_taxa)
    present <- !is.na(matched)
    selected <- table[matched[present], , drop = FALSE]

    output$p_value[present] <- as_numeric_column(
        selected, c("pvalues", "P.Value", "pvalue", "p_value")
    )
    output$package_q_value[present] <- as_numeric_column(
        selected, c("adjPvalues", "adj.P.Val", "padj", "q_value")
    )
    estimate_candidates <- c(
        "logFC", "coef", "coefficient", "estimate"
    )
    if (!is.null(first_existing_column(selected, coefficient_name))) {
        estimate_candidates <- c(coefficient_name, estimate_candidates)
    }
    output$estimate[present] <- as_numeric_column(
        selected, estimate_candidates
    )
    output$standard_error[present] <- as_numeric_column(
        selected, c("se", "SE", "stderr", "standard_error")
    )
    output$statistic[present] <- as_numeric_column(
        selected, c("t", "stat", "z")
    )
    output$available <- valid_p(output$p_value)
    output$status <- ifelse(
        output$available, "ok", "nonfinite_p_value"
    )
    output
}

run_generic_abundance_methods <- function(simulation) {
    rbind(
        run_edger(simulation),
        run_deseq2(simulation),
        run_ancombc2(simulation),
        run_linda(simulation),
        run_corncob(simulation),
        run_metagenomeseq(simulation)
    )
}

zinq_quantiles <- c(0.25, 0.50, 0.75)

run_zinq <- function(simulation, replication_id) {
    taxa <- simulation$evaluation_taxa
    count <- simulation$counts[taxa, , drop = FALSE]
    relative_abundance <- sweep(count, 2L, simulation$depth, "/")
    prevalence_rows <- vector("list", length(taxa))
    abundance_rows <- vector("list", length(taxa))
    joint_rows <- vector("list", length(taxa))
    tau_weights <- pmin(zinq_quantiles, 1 - zinq_quantiles)
    tau_weights <- tau_weights / sum(tau_weights)

    started_all <- proc.time()[["elapsed"]]
    for (j in seq_along(taxa)) {
        data <- data.frame(
            y = as.numeric(relative_abundance[j, ]),
            group_num = simulation$metadata$group_num,
            z = if (isTRUE(simulation$setting$with_covariate)) simulation$metadata$z else 0,
            log_depth = simulation$metadata$log_depth
        )
        set.seed(
            202608190L + replication_id * 100003L +
                simulation$setting$setting_index * 1009L + j
        )
        captured <- safe_capture(
            ZINQ::ZINQ_tests(
                formula.logistic = analysis_formula(
                    simulation, "y", "group_num", depth = TRUE
                ),
                formula.quantile = analysis_formula(
                    simulation, "y", "group_num", depth = TRUE
                ),
                C = "group_num",
                y_CorD = "C",
                data = data,
                taus = zinq_quantiles,
                seed = 202608190L + replication_id * 1009L + j
            )
        )

        prevalence <- method_result_template(
            taxa[j], "ZINQ", "observed_prevalence", "unavailable", captured$elapsed
        )
        abundance <- method_result_template(
            taxa[j], "ZINQ", "detected_quantile_abundance", "unavailable", captured$elapsed
        )
        joint <- method_result_template(
            taxa[j], "ZINQ", "native_joint", "unavailable", captured$elapsed
        )
        warning_text <- collapse_text(captured$warnings)
        prevalence$warning <- abundance$warning <- joint$warning <- warning_text
        native_joint <- NULL

        if (is_sim_error(captured$value)) {
            status <- paste0("error: ", captured$value$message)
            prevalence$status <- abundance$status <- joint$status <- status
        } else {
            fit <- captured$value
            prevalence$p_value <- suppressWarnings(as.numeric(fit$pvalue.logistic)[1L])
            prevalence$available <- valid_p(prevalence$p_value)
            prevalence$status <- ifelse(
                prevalence$available, "ok", "nonfinite_prevalence_p_value"
            )
            quantile_p <- suppressWarnings(as.numeric(fit$pvalue.quantile))
            if (length(quantile_p) == length(zinq_quantiles)) {
                abundance$p_tau_025 <- quantile_p[1L]
                abundance$p_tau_050 <- quantile_p[2L]
                abundance$p_tau_075 <- quantile_p[3L]
                if (all(valid_p(quantile_p))) {
                    abundance$p_value <- cauchy_combine(quantile_p, tau_weights)
                }
            }
            abundance$available <- valid_p(abundance$p_value)
            abundance$status <- ifelse(
                abundance$available, "ok", "quantile_component_unavailable"
            )

            # Combine prevalence and quantile evidence using the package's test.
            native_joint <- safe_capture(ZINQ::ZINQ_combination(
                fit, method = "Cauchy", taus = zinq_quantiles
            ))
            joint$runtime_seconds <- captured$elapsed + native_joint$elapsed
            joint$warning <- collapse_text(c(captured$warnings, native_joint$warnings))
            if (is_sim_error(native_joint$value)) {
                joint$status <- paste0("error: ", native_joint$value$message)
            } else {
                joint$p_value <- as.numeric(native_joint$value)[1L]
                joint$available <- valid_p(joint$p_value)
                joint$status <- ifelse(joint$available, "ok", "nonfinite_native_joint_p_value")
            }
        }
        prevalence_rows[[j]] <- prevalence
        abundance_rows[[j]] <- abundance
        joint_rows[[j]] <- joint
    }
    output <- rbind(do.call(rbind, prevalence_rows), do.call(rbind, abundance_rows),
                    do.call(rbind, joint_rows))
    output$runtime_seconds_total_setting <- proc.time()[["elapsed"]] - started_all
    output
}

extract_maaslin_native_joint <- function(abundance_data, prevalence_data, taxa,
                                         elapsed, warnings) {
    output <- method_result_template(
        taxa, "MaAsLin 3", "native_joint", "row_unavailable", elapsed
    )
    output$warning <- collapse_text(warnings)
    for (j in seq_along(taxa)) {
        abundance <- select_maaslin_row(abundance_data, taxa[j], "abundance")
        prevalence <- select_maaslin_row(prevalence_data, taxa[j], "prevalence")
        candidates <- Filter(function(row) {
            !is.null(row) && "pval_joint" %in% names(row)
        }, list(abundance, prevalence))
        if (!length(candidates)) {
            output$status[j] <- "package_native_joint_row_unavailable"
            next
        }
        # Both component tables carry the package's joint p-value.
        if (length(candidates) == 2L &&
            !identical(as.numeric(candidates[[1L]]$pval_joint),
                       as.numeric(candidates[[2L]]$pval_joint))) {
            output$status[j] <- "package_native_joint_component_mismatch"
            next
        }
        row <- candidates[[1L]]
        output$p_value[j] <- as.numeric(row$pval_joint)[1L]
        if ("qval_joint" %in% names(row)) {
            output$package_q_value[j] <- as.numeric(row$qval_joint)[1L]
        }
        errors <- unlist(lapply(list(abundance, prevalence), function(part) {
            if (!is.null(part) && "error" %in% names(part)) as.character(part$error)
        }), use.names = FALSE)
        output$method_detail[j] <- collapse_text(errors)
        output$available[j] <- valid_p(output$p_value[j])
        output$status[j] <- if (output$available[j]) "ok" else "nonfinite_native_joint_p_value"
    }
    output
}

run_maaslin3 <- function(simulation, replication_id, temporary_root) {
    taxa <- simulation$evaluation_taxa
    output_dir <- tempfile("maaslin3_", tmpdir = temporary_root)
    safe_dir_create(output_dir)
    on.exit({
        try(maaslin3::maaslin_log_reset(), silent = TRUE)
        unlink(output_dir, recursive = TRUE, force = TRUE)
    }, add = TRUE)

    input_data <- as.data.frame(t(simulation$counts))
    terms <- c(analysis_terms(simulation), if (simulation$setting$depth_design == "cdi") "reads")
    metadata <- simulation$metadata[, terms, drop = FALSE]
    arguments <- list(
        input_data = input_data, input_metadata = metadata, output = output_dir,
        formula = paste("~", paste(terms, collapse = " + ")),
        min_abundance = 0, min_prevalence = 0, max_prevalence = 1.01,
        zero_threshold = 0, min_variance = 0, normalization = "TSS", transform = "LOG",
        correction = "BH", standardize = TRUE, median_comparison_abundance = TRUE,
        median_comparison_prevalence = FALSE,
        warn_prevalence = TRUE, augment = TRUE,
        evaluate_only = NULL, plot_summary_plot = FALSE, plot_associations = FALSE,
        max_pngs = 1, cores = 1, save_models = FALSE, save_plots_rds = FALSE,
        verbosity = "ERROR", reference = "group,control"
    )
    available <- names(formals(maaslin3::maaslin3))
    arguments <- arguments[names(arguments) %in% available]
    set.seed(
        202608190L + replication_id * 100003L +
            simulation$setting$setting_index * 4001L
    )
    try(maaslin3::maaslin_log_reset(), silent = TRUE)
    captured <- safe_capture({
        invisible(capture.output(
            fit_value <- suppressMessages(do.call(maaslin3::maaslin3, arguments))
        ))
        fit_value
    })
    if (is_sim_error(captured$value)) {
        status <- paste0("error: ", captured$value$message)
        return(rbind(
            method_result_template(taxa, "MaAsLin 3", "observed_prevalence", status, captured$elapsed),
            method_result_template(taxa, "MaAsLin 3", "detected_log_abundance", status, captured$elapsed),
            method_result_template(taxa, "MaAsLin 3", "native_joint", status, captured$elapsed)
        ))
    }
    abundance_data <- maaslin_result_frame(captured$value, "abundance", output_dir)
    prevalence_data <- maaslin_result_frame(captured$value, "prevalence", output_dir)
    rbind(
        extract_maaslin_component(prevalence_data, taxa, "prevalence",
                                 captured$elapsed, captured$warnings),
        extract_maaslin_component(abundance_data, taxa, "abundance",
                                 captured$elapsed, captured$warnings),
        extract_maaslin_native_joint(abundance_data, prevalence_data, taxa,
                                    captured$elapsed, captured$warnings)
    )
}


fit_methods <- function(sim, rep_id, workdir = tempdir()) {
    output <- rbind(
        run_sacat(sim), run_zinq(sim, rep_id),
        run_maaslin3(sim, rep_id, workdir), run_generic_abundance_methods(sim)
    )
    component_names <- c(
        structural_absence = "SA", present_conditional_abundance = "RA", omnibus = "joint",
        observed_prevalence = "prevalence", detected_quantile_abundance = "abundance",
        detected_log_abundance = "abundance", native_joint = "joint",
        general_abundance = "abundance"
    )
    output$component <- unname(component_names[output$component])
    stopifnot(!anyNA(output$component), !anyNA(output$available),
              !anyDuplicated(output[c("taxon", "method", "component")]),
              all(valid_p(output$p_value[output$available])))
    rownames(output) <- NULL
    output
}

# Per-replication discoveries and operating characteristics

add_decisions <- function(tests, global_null, supplied_p = NULL) {
    x <- data.table::copy(data.table::as.data.table(tests))
    p <- if (is.null(supplied_p)) x$p_value else supplied_p
    stopifnot(length(p) == nrow(x), all(valid_p(p[x$available])))
    passes_filter <- x$method != "ANCOM-BC2" | x$passed_sensitivity %in% TRUE
    x[, raw_reject := available & valid_p(p_value) & p_value < 0.05]
    if (global_null) x[, raw_reject := raw_reject & passes_filter]
    x[, decision_p := ifelse(available, p, 1)]
    x[, bh_p := stats::p.adjust(decision_p, method = "BH"),
      by = .(replication, method, component)]
    x[, discovered := available & bh_p < 0.05 & passes_filter]
    x[, decision_p := NULL]
    x
}

rep_metrics <- function(tests, truth, setting) {
    x <- data.table::as.data.table(tests)[,
        .(replication, taxon, method, component, available, raw_reject, discovered)]
    h <- data.table::as.data.table(truth)[,
        .(replication, taxon, designated, sa_effect, ra_effect)]
    x[h, on = .(replication, taxon),
      `:=`(designated = i.designated, sa_effect = i.sa_effect, ra_effect = i.ra_effect)]
    stopifnot(!anyNA(x$designated))
    # For other methods, recovery is measured against the perturbed taxa.
    x[, truth_basis := "perturbed taxa"]
    x[method == "SACAT" & component == "SA", truth_basis := "SA effect"]
    x[method == "SACAT" & component == "RA", truth_basis := "RA effect"]
    x[method == "SACAT" & component == "joint", truth_basis := "SA or RA effect"]
    x[, target := designated]
    x[truth_basis == "SA effect", target := sa_effect]
    x[truth_basis == "RA effect", target := ra_effect]

    x[, {
        nd <- sum(discovered)
        matched_prevalence <- setting$scenario == "b" &&
            method[1L] %in% c("ZINQ", "MaAsLin 3") && component[1L] == "prevalence"

        list(availability = mean(available),
             target_availability = if (any(designated)) mean(available[designated]) else NA_real_,
             raw_type1 = if (setting$scenario == "null") mean(raw_reject) else NA_real_,
             raw_target_rejection = if (any(designated)) mean(raw_reject[designated]) else NA_real_,
             n_discoveries = nd,
             target_recovery = if (any(designated)) mean(discovered[designated]) else NA_real_,
             off_target_fdp = if (any(designated)) sum(discovered & !designated) / max(1L, nd) else NA_real_,
             power = if (any(target) && !matched_prevalence) mean(discovered[target]) else NA_real_,
             fdp = if (setting$scenario != "null" && !matched_prevalence) sum(discovered & !target) / max(1L, nd) else NA_real_)
    }, by = .(replication, method, component, truth_basis)]
}

study_replication <- function(setting, rep_id, workdir) {
    sim <- simulate_dataset(setting, rep_id)
    tests <- data.table::as.data.table(fit_methods(sim, rep_id, workdir))
    tests[, replication := rep_id]
    expected <- c(SACAT = 3L, "MaAsLin 3" = 3L, ZINQ = 3L, edgeR = 1L, DESeq2 = 1L,
                  "ANCOM-BC2" = 1L, LinDA = 1L, corncob = 1L, metagenomeSeq = 1L)
    sizes <- tests[, .(n_taxa = .N, correct_taxa = setequal(taxon, sim$evaluation_taxa)),
                   by = .(method, component)]
    counts <- table(factor(sizes$method, levels = names(expected)))
    stopifnot(nrow(sizes) == sum(expected), all(sizes$n_taxa == 50L),
              all(sizes$correct_taxa), identical(as.integer(counts), unname(expected)))
    tests <- add_decisions(tests, global_null = setting$scenario == "null")
    truth <- data.table::as.data.table(sim$truth)
    truth[, replication := rep_id]
    depth_summary <- data.table::data.table(group = sim$metadata$group, reads = sim$depth)[,
        .(n = .N, median_reads = median(reads), min_reads = min(reads), max_reads = max(reads)),
        by = group]
    depth_summary[, replication := rep_id]
    list(tests = tests, truth = truth, metrics = rep_metrics(tests, truth, setting),
         depth_summary = depth_summary)
}

# Ten replications per file. An array task resumes from its first unfinished file.
block_path <- function(root, setting, block) {
    file.path(root, "results", setting$setting_id, sprintf("block_%02d.rds", block))
}

block_schedule <- function(grid, tasks = 200L, block_size = 10L) {
    stopifnot(all(grid$n_replications %% block_size == 0L))
    set.seed(345021L)
    blocks <- seq_len(max(grid$n_replications) %/% block_size)
    plan <- do.call(rbind, lapply(blocks, function(b) {
        ids <- grid$setting_index[grid$n_replications >= b * block_size]
        data.frame(setting_index = ids[sample.int(length(ids))], block = b)
    }))
    plan$task <- (seq_len(nrow(plan)) - 1L) %% tasks + 1L
    plan
}

installed_versions <- function() {
    packages <- c("SACAT", "maaslin3", "ZINQ", "corncob", "DESeq2", "edgeR",
                  "metagenomeSeq", "MicrobiomeStat", "ANCOMBC", "limma", "Biobase", "data.table")
    versions <- vapply(packages, function(name) {
        loadNamespace(name)
        as.character(utils::packageVersion(name))
    }, character(1L))
    if (utils::packageVersion("SACAT") < "0.7.1") stop("SACAT 0.7.1 or later is required.")
    c(R = as.character(getRversion()), versions)
}

write_block <- function(root, setting, block, versions, block_size = 10L) {
    path <- block_path(root, setting, block)
    if (file.exists(path)) return(invisible(FALSE))
    safe_dir_create(dirname(path))
    reps <- seq.int((block - 1L) * block_size + 1L, min(block * block_size, setting$n_replications))
    runs <- lapply(reps, function(r) study_replication(setting, r, tempdir()))
    combine <- function(name) data.table::rbindlist(lapply(runs, "[[", name), use.names = TRUE)
    out <- list(setting = setting, replications = reps, package_versions = versions,
                tests = combine("tests"), truth = combine("truth"), metrics = combine("metrics"),
                depth_summary = combine("depth_summary"))
    tmp <- tempfile("block-", tmpdir = dirname(path))
    on.exit(unlink(tmp), add = TRUE)
    saveRDS(out, tmp, compress = "gzip")
    if (!file.rename(tmp, path)) stop("Could not save ", path)
    message(sprintf("%s | replications %d-%d", setting$setting_id, min(reps), max(reps)))
    invisible(TRUE)
}

read_summary_setting <- function(root, setting, block_size) {
    n <- setting$n_replications
    pieces <- lapply(seq_len(ceiling(n / block_size)), function(b) {
        file <- block_path(root, setting, b)
        x <- readRDS(file)
        ids <- seq.int((b - 1L) * block_size + 1L, min(b * block_size, n))
        if (!identical(x$setting$setting_id, setting$setting_id) ||
            !identical(as.integer(x$replications), ids) ||
            !setequal(x$tests$replication, ids)) {
            stop("Unexpected setting or replications in ", file)
        }
        x
    })
    collect <- function(name) data.table::rbindlist(lapply(pieces, "[[", name), use.names = TRUE)
    tests <- collect("tests")
    families <- tests[, .N, by = .(method, component, replication)]
    if (nrow(families) != 15L * n || any(families$N != 50L) ||
        anyDuplicated(tests, by = c("replication", "method", "component", "taxon"))) {
        stop("Incomplete taxon tests in ", setting$setting_id)
    }
    versions <- unique(data.table::rbindlist(lapply(pieces, function(x) {
        data.table::as.data.table(as.list(x$package_versions))
    })))
    list(tests = tests, truth = collect("truth"), metrics = collect("metrics"),
         depth = collect("depth_summary"), versions = versions)
}

null_reference <- function(tests) {
    family <- paste(tests$method, tests$component, sep = "|")
    lapply(split(seq_len(nrow(tests)), family), function(i) {
        p <- ifelse(tests$available[i], tests$p_value[i], 1)
        stopifnot(all(is.finite(p)), all(p >= 0 & p <= 1))
        list(pooled = sort(p), per_rep = lapply(split(p, tests$replication[i]), sort))
    })
}

calibrate_to_null <- function(tests, reference) {
    family <- paste(tests$method, tests$component, sep = "|")
    calibrated <- numeric(nrow(tests))
    for (name in names(reference)) {
        i <- which(family == name)
        basis <- reference[[name]]
        p <- ifelse(tests$available[i], tests$p_value[i], 1)
        ranks <- findInterval(p, basis$pooled)
        by_rep <- split(seq_along(i), tests$replication[i])
        for (r in names(by_rep)) {
            rows <- by_rep[[r]]
            held_out <- basis$per_rep[[r]]
            # Paired null and alternative runs share the same biological draw.
            retained <- length(basis$pooled) - length(held_out)
            ranks_r <- ranks[rows] - findInterval(p[rows], held_out)
            calibrated[i[rows]] <- (1 + ranks_r) / (1 + retained)
        }
    }
    stopifnot(all(calibrated > 0 & calibrated <= 1), all(calibrated[!tests$available] == 1))
    calibrated
}

summarize_study <- function(root, grid, block_size = 10L) {
    grid <- as.data.frame(grid)
    stage <- tempfile("summary-", tmpdir = root)
    if (!dir.create(stage)) stop("Could not create summary directory.")
    on.exit(unlink(stage, recursive = TRUE), add = TRUE)
    output <- function(name) file.path(stage, name)
    p_dir <- output("p_values")
    safe_dir_create(p_dir)
    rep_file <- output("replications.csv")
    averages_file <- output("by_setting.csv")
    depth_file <- output("sequencing_depth.csv")
    detection_file <- output("standardized_detection.csv")
    detection_written <- FALSE
    direction_file <- output("recovery_by_direction.csv")
    direction_written <- FALSE
    versions <- vector("list", nrow(grid))
    processed <- 0L
    design <- interaction(grid$n_control, grid$n_case, grid$depth_design, grid$z_strength, drop = TRUE)
    measures <- c("availability", "target_availability", "raw_type1", "raw_target_rejection",
                  "n_discoveries", "target_recovery", "off_target_fdp", "power", "fdp")
    for (indices in split(seq_len(nrow(grid)), design)) {
        null <- indices[grid$scenario[indices] == "null"]
        if (length(null) != 1L || grid$n_replications[null] < 2L ||
            any(grid$n_replications[indices] != grid$n_replications[null])) {
            stop("Each design needs one matched global null and equal replication counts.")
        }
        for (i in c(null, setdiff(indices, null))) {
            setting <- grid[i, , drop = FALSE]
            x <- read_summary_setting(root, setting, block_size)
            if (i == null) {
                x$tests <- add_decisions(x$tests, global_null = TRUE)
                x$metrics <- rep_metrics(x$tests, x$truth, setting)
                ref <- null_reference(x$tests)
            }
            calibrated <- calibrate_to_null(x$tests, ref)
            results <- add_decisions(x$tests, global_null = i == null, supplied_p = calibrated)
            per_taxon <- data.table::copy(x$tests)
            data.table::setnames(per_taxon, c("bh_p", "discovered"), c("raw_bh_p", "raw_bh_discovered"))
            per_taxon[, `:=`(calibrated_p = calibrated, calibrated_bh_p = results$bh_p,
                             calibrated_bh_discovered = results$discovered)]
            per_taxon[x$truth, on = .(replication, taxon),
                      `:=`(designated = i.designated, sa_effect = i.sa_effect, ra_effect = i.ra_effect,
                           delta = i.delta, zeta = i.zeta)]
            saveRDS(per_taxon, file.path(p_dir, paste0(setting$setting_id, ".rds")))
            cal_metrics <- rep_metrics(results, x$truth, setting)
            runs <- data.table::rbindlist(list(raw_p_BH = x$metrics, calibrated_p_BH = cal_metrics),
                                          use.names = TRUE, idcol = "procedure")
            runs[, setting_index := setting$setting_index]
            if (nrow(runs) != 30L * setting$n_replications ||
                anyDuplicated(runs, by = c("procedure", "replication", "method", "component"))) {
                stop("Incomplete replication statistics in ", setting$setting_id)
            }
            data.table::setcolorder(runs, c("setting_index", "replication", "method", "component",
                                            "procedure", "truth_basis"))
            data.table::fwrite(runs, rep_file, append = processed > 0L)
            runs[, n_discoveries := as.numeric(n_discoveries)]
            long <- data.table::melt(runs, id.vars = c("procedure", "method", "component", "truth_basis"),
                                     measure.vars = measures, variable.name = "metric",
                                     variable.factor = FALSE, na.rm = TRUE)
            estimates <- long[, .(replications = .N, mean = mean(value), mcse = stats::sd(value) / sqrt(.N)),
                              by = .(procedure, method, component, truth_basis, metric)]
            estimates[metric == "fdp", metric := "fdr"]
            estimates[metric == "off_target_fdp", metric := "off_target_fdr"]
            estimates <- cbind(setting[rep(1L, nrow(estimates)), , drop = FALSE], estimates)
            data.table::fwrite(estimates, averages_file, append = processed > 0L)
            if (setting$scenario != "null") {
                detection <- x$truth[designated == TRUE,
                    .(replication, taxon, alpha0, template_eta, eta0, delta, zeta,
                      detection_control, detection_case)]
                detection[, detection_gap := detection_case - detection_control]
                stopifnot(nrow(detection) == setting$K * setting$n_replications)
                if (setting$scenario %in% c("a", "b")) {
                    stopifnot(all(abs(detection$detection_gap - setting$detection_gap_target) < 1e-8))
                }
                detection[, setting_index := setting$setting_index]
                data.table::setcolorder(detection, "setting_index")
                data.table::fwrite(detection, detection_file, append = detection_written)
                detection_written <- TRUE
            }
            if (setting$scenario %in% c("c", "d")) {
                # Recovery among the five increasing and five decreasing targets.
                directions <- x$truth[designated == TRUE,
                    .(replication, taxon, direction = ifelse(zeta > 0, "increase", "decrease"))]
                recover <- function(tests) {
                    targets <- tests[directions, on = .(replication, taxon), nomatch = 0L]
                    targets[, .(n_targets = .N, n_available = sum(available),
                                n_discovered = sum(discovered), target_recovery = mean(discovered)),
                            by = .(replication, method, component, direction)]
                }
                directional <- data.table::rbindlist(
                    list(raw_p_BH = recover(x$tests), calibrated_p_BH = recover(results)),
                    idcol = "procedure")
                stopifnot(nrow(directional) == 60L * setting$n_replications,
                          all(directional$n_targets == 5L))
                directional[, setting_index := setting$setting_index]
                data.table::setcolorder(directional, "setting_index")
                data.table::fwrite(directional, direction_file, append = direction_written)
                direction_written <- TRUE
            }
            x$depth[, setting_index := setting$setting_index]
            data.table::fwrite(x$depth, depth_file, append = processed > 0L)
            versions[[i]] <- x$versions[, setting_index := setting$setting_index]
            processed <- processed + 1L
        }
    }
    data.table::fwrite(grid, output("settings.csv"))
    data.table::fwrite(data.table::rbindlist(versions), output("package_versions.csv"))
    for (f in c(rep_file, depth_file, if (detection_written) detection_file,
                if (direction_written) direction_file)) {
        if (system2("gzip", c("-f", shQuote(f))) != 0L) stop("Could not compress ", f)
    }
    destination <- file.path(root, "summary")
    previous <- tempfile("summary-previous-", tmpdir = root)
    if (dir.exists(destination) && !file.rename(destination, previous)) {
        stop("Could not replace ", destination)
    }
    if (!file.rename(stage, destination)) {
        if (dir.exists(previous)) file.rename(previous, destination)
        stop("Could not publish the summary.")
    }
    if (dir.exists(previous)) unlink(previous, recursive = TRUE)
    message("Summary written to ", destination)
    invisible(destination)
}

run_study <- function(args = commandArgs(trailingOnly = TRUE)) {
    grid <- simulation_grid()
    stopifnot(nrow(grid) == 672L, sum(grid$n_replications) == 67200L,
              !anyDuplicated(grid$setting_id))
    data.table::setDTthreads(1L)
    root <- getwd()
    if (identical(args, "summarize")) return(summarize_study(root, grid))
    if (length(args) != 2L || args[1L] != "run" ||
        !args[2L] %in% as.character(seq_len(200L))) {
        stop("Use run <array task 1-200> or summarize.", call. = FALSE)
    }
    versions <- installed_versions()
    setwd(tempdir())
    on.exit(setwd(root), add = TRUE)
    plan <- block_schedule(grid)
    rows <- plan[plan$task == as.integer(args[2L]), ]
    for (i in seq_len(nrow(rows))) {
        write_block(root, grid[rows$setting_index[i], , drop = FALSE], rows$block[i], versions)
    }
}
if (sys.nframe() == 0L) run_study()
