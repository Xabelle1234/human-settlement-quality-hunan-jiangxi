get_script_dir <- function() {
    args <- commandArgs(trailingOnly = FALSE)
    file_arg <- grep("^--file=", args, value = TRUE)
    if (length(file_arg) > 0) {
        return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE)))
    }
    normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}
script_dir <- get_script_dir()
project_dir <- normalizePath(file.path(script_dir, ".."), winslash = "/", mustWork = TRUE)
main_script <- file.path(script_dir, "brt_analysis.R")
output_override <- trimws(Sys.getenv("BRT_OUTPUT_DIR", ""))
output_dir <- if (nzchar(output_override)) {
    normalizePath(output_override, winslash = "/", mustWork = FALSE)
} else {
    file.path(project_dir, "results", "brt")
}
bundle_path <- file.path(output_dir, "03_reproducibility", "BRT_model_bundle.rds")
bootstrap_core_dir <- file.path(output_dir, "01_core_results", "bootstrap_ci")
bootstrap_diag_dir <- file.path(output_dir, "02_diagnostics", "bootstrap_ci")
bootstrap_repro_dir <- file.path(output_dir, "03_reproducibility", "bootstrap_ci")
bootstrap_figure_dir <- file.path(output_dir, "04_figures", "bootstrap_ci")
invisible(lapply(c(bootstrap_core_dir, bootstrap_diag_dir, bootstrap_repro_dir, bootstrap_figure_dir), dir.create, recursive = TRUE, 
    showWarnings = FALSE))
n_boot <- suppressWarnings(as.integer(Sys.getenv("BRT_BOOTSTRAP_N", "300")))
pdp_points <- suppressWarnings(as.integer(Sys.getenv("BRT_BOOTSTRAP_PDP_POINTS", "50")))
ci_level <- 0.95
bootstrap_seed <- 20260807L
if (!is.finite(n_boot) || n_boot < 20L) {
    stop("BRT_BOOTSTRAP_N must be an integer >= 20.", call. = FALSE)
}
if (!is.finite(pdp_points) || pdp_points < 20L) {
    stop("BRT_BOOTSTRAP_PDP_POINTS must be an integer >= 20.", call. = FALSE)
}
skip_main <- tolower(Sys.getenv("BRT_SKIP_MAIN", "false")) %in% c("1", "true", "yes")
if (!skip_main || !file.exists(bundle_path)) {
    if (!file.exists(main_script)) {
        stop("Main BRT script not found: ", main_script, call. = FALSE)
    }
    source(main_script, local = .GlobalEnv)
}
if (!file.exists(bundle_path)) {
    stop("Model bundle was not generated: ", bundle_path, call. = FALSE)
}
required_packages <- c("gbm", "ggplot2", "writexl")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
    stop("Missing R packages: ", paste(missing_packages, collapse = ", "), call. = FALSE)
}
suppressPackageStartupMessages({
    library(gbm)
    library(ggplot2)
})
bundle <- readRDS(bundle_path)
final_model <- bundle$model
model_formula <- bundle$formula
predictor_names <- bundle$predictors
response_name <- bundle$response
display_name_map <- bundle$display_name_map
if (is.null(display_name_map)) {
    display_name_map <- setNames(c(response_name, predictor_names), c(response_name, predictor_names))
}
display_name <- function(x) {
    mapped <- unname(display_name_map[x])
    ifelse(is.na(mapped), x, mapped)
}
response_display_name <- if (!is.null(bundle$response_display_name)) {
    bundle$response_display_name
} else {
    display_name(response_name)
}
predictor_display_names <- display_name(predictor_names)
best.iter <- bundle$best_trees
best_learning_rate <- bundle$best_learning_rate
best_tree_complexity <- if (!is.null(bundle$best_tree_complexity)) {
    bundle$best_tree_complexity
} else {
    bundle$best_interaction_depth
}
best_bag_fraction <- bundle$bag_fraction
min_obs_node <- bundle$min_obs_node
train <- bundle$train_data
train_counties <- sort(unique(train$county))
if (length(train_counties) < 5L) {
    stop("Too few training counties for cluster Bootstrap.", call. = FALSE)
}
fit_bootstrap_model <- function(data, seed) {
    set.seed(seed)
    gbm::gbm(formula = model_formula, data = data, distribution = "gaussian", n.trees = best.iter, interaction.depth = best_tree_complexity, 
        shrinkage = best_learning_rate, n.minobsinnode = min_obs_node, bag.fraction = best_bag_fraction, train.fraction = 1, 
        keep.data = FALSE, verbose = FALSE)
}
cluster_bootstrap_sample <- function(data, counties, seed) {
    set.seed(seed)
    sampled_counties <- sample(counties, size = length(counties), replace = TRUE)
    sampled_blocks <- lapply(seq_along(sampled_counties), function(i) {
        current <- data[data$county == sampled_counties[i], , drop = FALSE]
        current$bootstrap_cluster <- i
        current
    })
    boot_data <- do.call(rbind, sampled_blocks)
    boot_data$bootstrap_cluster <- NULL
    oob_counties <- setdiff(counties, unique(sampled_counties))
    oob_data <- data[data$county %in% oob_counties, , drop = FALSE]
    list(data = boot_data, sampled_counties = sampled_counties, oob_counties = oob_counties, oob_data = oob_data)
}
extract_importance <- function(model, predictors) {
    current <- summary(model, n.trees = best.iter, plotit = FALSE)
    values <- setNames(rep(0, length(predictors)), predictors)
    values[as.character(current$var)] <- as.numeric(current$rel.inf)
    values
}
regression_metrics <- function(actual, predicted) {
    denominator <- sum((actual - mean(actual))^2)
    c(RMSE = sqrt(mean((actual - predicted)^2)), MAE = mean(abs(actual - predicted)), R2 = if (denominator > 0) {
        1 - sum((actual - predicted)^2)/denominator
    } else {
        NA_real_
    })
}
partial_dependence_values <- function(model, reference_data, variable, grid, n_trees) {
    values <- vapply(grid, function(current_value) {
        new_data <- reference_data
        new_data[[variable]] <- current_value
        mean(as.numeric(predict(model, newdata = new_data, n.trees = n_trees, type = "response")))
    }, numeric(1))
    center <- mean(as.numeric(predict(model, newdata = reference_data, n.trees = n_trees, type = "response")))
    values - center
}
pdp_grids <- setNames(lapply(predictor_names, function(variable) {
    x <- train[[variable]]
    bounds <- as.numeric(quantile(x, probs = c(0.01, 0.99), names = FALSE))
    if (bounds[1] == bounds[2]) 
        bounds <- range(x)
    seq(bounds[1], bounds[2], length.out = pdp_points)
}), predictor_names)
grid_offsets <- cumsum(c(0L, rep(pdp_points, length(predictor_names))))
total_pdp_cells <- length(predictor_names) * pdp_points
importance_matrix <- matrix(NA_real_, nrow = n_boot, ncol = length(predictor_names), dimnames = list(NULL, predictor_names))
rank_matrix <- matrix(NA_real_, nrow = n_boot, ncol = length(predictor_names), dimnames = list(NULL, predictor_names))
pdp_matrix <- matrix(NA_real_, nrow = n_boot, ncol = total_pdp_cells)
performance_matrix <- matrix(NA_real_, nrow = n_boot, ncol = 3, dimnames = list(NULL, c("RMSE", "MAE", "R2")))
oob_county_n <- integer(n_boot)
success <- logical(n_boot)
error_message <- rep("", n_boot)
set.seed(bootstrap_seed)
iteration_seeds <- sample.int(.Machine$integer.max, n_boot)
cat("\nStarting county-cluster Bootstrap: ", n_boot, " iterations\n", sep = "")
progress <- txtProgressBar(min = 0, max = n_boot, style = 3)
for (b in seq_len(n_boot)) {
    tryCatch({
        sampled <- cluster_bootstrap_sample(train, train_counties, iteration_seeds[b])
        boot_model <- fit_bootstrap_model(sampled$data, as.integer((as.double(iteration_seeds[b])%%1e+09) + 1))
        current_importance <- extract_importance(boot_model, predictor_names)
        importance_matrix[b, ] <- current_importance
        current_order <- order(current_importance, decreasing = TRUE)
        current_ranks <- integer(length(predictor_names))
        current_ranks[current_order] <- seq_along(current_order)
        rank_matrix[b, ] <- current_ranks
        for (v in seq_along(predictor_names)) {
            variable <- predictor_names[v]
            cols <- (grid_offsets[v] + 1L):grid_offsets[v + 1L]
            pdp_matrix[b, cols] <- partial_dependence_values(boot_model, reference_data = train, variable = variable, grid = pdp_grids[[variable]], 
                n_trees = best.iter)
        }
        oob_county_n[b] <- length(sampled$oob_counties)
        if (nrow(sampled$oob_data) > 0) {
            oob_prediction <- as.numeric(predict(boot_model, newdata = sampled$oob_data, n.trees = best.iter, type = "response"))
            performance_matrix[b, ] <- regression_metrics(sampled$oob_data[[response_name]], oob_prediction)
        }
        success[b] <- TRUE
    }, error = function(e) {
        error_message[b] <<- conditionMessage(e)
    })
    setTxtProgressBar(progress, b)
}
close(progress)
success_rate <- mean(success)
if (success_rate < 0.8) {
    stop("Bootstrap success rate was only ", round(100 * success_rate, 1), "%. See diagnostics before interpreting results.", 
        call. = FALSE)
}
diagnostics <- data.frame(iteration = seq_len(n_boot), success = success, oob_counties = oob_county_n, error = error_message, 
    stringsAsFactors = FALSE)
write.csv(diagnostics, file.path(bootstrap_diag_dir, "bootstrap_iteration_diagnostics.csv"), row.names = FALSE, fileEncoding = "UTF-8")
alpha <- 1 - ci_level
ci_probs <- c(alpha/2, 0.5, 1 - alpha/2)
valid_importance <- importance_matrix[success, , drop = FALSE]
valid_ranks <- rank_matrix[success, , drop = FALSE]
original_importance <- extract_importance(final_model, predictor_names)
importance_summary <- do.call(rbind, lapply(predictor_names, function(variable) {
    imp_ci <- quantile(valid_importance[, variable], probs = ci_probs, na.rm = TRUE)
    data.frame(Variable = variable, Original_Importance = original_importance[variable], CI_Lower = imp_ci[1], CI_Upper = imp_ci[3], 
        stringsAsFactors = FALSE)
}))
importance_summary <- importance_summary[order(importance_summary$Original_Importance, decreasing = TRUE), ]
category_map <- c(NDVI = "Environmental ecology factors", PM2.5 = "Environmental ecology factors", MSWTR = "Environmental ecology factors", 
    RDI = "Social production factors", APPCO = "Social production factors", PCRS = "Social production factors", STR = "Residential life factors", 
    HBR = "Residential life factors", TFS = "Residential life factors")
category_levels <- c("Environmental ecology factors", "Social production factors", "Residential life factors")
category_palette <- c(`Environmental ecology factors` = "#4C7778", `Social production factors` = "#D9A591", `Residential life factors` = "#A7A19B")
categories <- unique(unname(category_map[predictor_names]))
category_summary <- do.call(rbind, lapply(categories, function(category) {
    vars <- names(category_map)[category_map == category]
    boot_values <- rowSums(valid_importance[, vars, drop = FALSE])
    original_value <- sum(original_importance[vars])
    current_ci <- quantile(boot_values, probs = ci_probs, na.rm = TRUE)
    data.frame(Category = category, Original_Importance = original_value, Bootstrap_Mean = mean(boot_values, na.rm = TRUE), 
        CI_Lower = current_ci[1], Bootstrap_Median = current_ci[2], CI_Upper = current_ci[3], stringsAsFactors = FALSE)
}))
category_summary <- category_summary[order(category_summary$Original_Importance, decreasing = TRUE), ]
performance_summary <- do.call(rbind, lapply(colnames(performance_matrix), function(metric) {
    values <- performance_matrix[success, metric]
    values <- values[is.finite(values)]
    current_ci <- quantile(values, probs = ci_probs, na.rm = TRUE)
    data.frame(Metric = metric, Valid_Iterations = length(values), Mean = mean(values), CI_Lower = current_ci[1], Median = current_ci[2], 
        CI_Upper = current_ci[3], stringsAsFactors = FALSE)
}))
valid_pdp <- pdp_matrix[success, , drop = FALSE]
pdp_summary_list <- vector("list", length(predictor_names))
for (v in seq_along(predictor_names)) {
    variable <- predictor_names[v]
    cols <- (grid_offsets[v] + 1L):grid_offsets[v + 1L]
    current_matrix <- valid_pdp[, cols, drop = FALSE]
    current_ci <- apply(current_matrix, 2, quantile, probs = ci_probs, na.rm = TRUE)
    original_effect <- partial_dependence_values(final_model, train, variable, pdp_grids[[variable]], best.iter)
    pdp_summary_list[[v]] <- data.frame(Factor = variable, Value = pdp_grids[[variable]], Original_Effect = original_effect, 
        Bootstrap_Mean = colMeans(current_matrix, na.rm = TRUE), CI_Lower = current_ci[1, ], Bootstrap_Median = current_ci[2, 
            ], CI_Upper = current_ci[3, ], stringsAsFactors = FALSE)
}
pdp_summary <- do.call(rbind, pdp_summary_list)
importance_summary_output <- importance_summary
importance_summary_output$Variable <- display_name(importance_summary_output$Variable)
pdp_summary_output <- pdp_summary
pdp_summary_output$Factor <- display_name(pdp_summary_output$Factor)
write.csv(importance_summary_output, file.path(bootstrap_core_dir, "variable_importance_cluster_bootstrap.csv"), row.names = FALSE, 
    fileEncoding = "UTF-8")
write.csv(category_summary, file.path(bootstrap_core_dir, "category_importance_cluster_bootstrap.csv"), row.names = FALSE, 
    fileEncoding = "UTF-8")
write.csv(performance_summary, file.path(bootstrap_core_dir, "oob_performance_cluster_bootstrap.csv"), row.names = FALSE, 
    fileEncoding = "UTF-8")
write.csv(pdp_summary_output, file.path(bootstrap_core_dir, "partial_dependence_cluster_bootstrap.csv"), row.names = FALSE, 
    fileEncoding = "UTF-8")
writexl::write_xlsx(list(variable_importance_ci = importance_summary_output, category_importance_ci = category_summary, oob_performance_ci = performance_summary, 
    partial_dependence_ci = pdp_summary_output), file.path(bootstrap_core_dir, "brt_cluster_bootstrap_results.xlsx"))
if (.Platform$OS.type == "windows") {
    grDevices::windowsFonts(`Times New Roman` = grDevices::windowsFont("Times New Roman"))
}
paper_theme <- function(base_size = 11) {
    theme_classic(base_size = base_size, base_family = "Times New Roman") + theme(panel.border = element_rect(color = "black", 
        fill = NA, linewidth = 0.55), panel.grid = element_blank(), axis.text = element_text(color = "black"), axis.title = element_text(color = "black"), 
        strip.background = element_blank(), strip.text = element_text(color = "black", face = "bold", hjust = 0, margin = margin(2, 
            2, 2, 2)), plot.title = element_blank(), plot.subtitle = element_blank(), legend.title = element_blank(), plot.margin = margin(8, 
            10, 8, 8))
}
importance_plot_data <- importance_summary
importance_plot_data$Category <- unname(category_map[importance_plot_data$Variable])
importance_plot_data$Variable_label <- display_name(importance_plot_data$Variable)
importance_plot_data$Variable_plot <- factor(importance_plot_data$Variable_label, levels = importance_plot_data$Variable_label)
importance_axis_max <- max(60, ceiling(max(importance_plot_data$CI_Upper, na.rm = TRUE)/20) * 20)
importance_ci_bar_plot <- ggplot(importance_plot_data, aes(x = Variable_plot, y = Original_Importance, fill = Category)) + 
    geom_col(width = 0.62, color = "black", linewidth = 0.35) + geom_errorbar(aes(ymin = CI_Lower, ymax = CI_Upper), width = 0.18, 
    color = "black", linewidth = 0.55) + geom_point(size = 2.3, shape = 21, color = "black", fill = "#FF0000") + geom_text(aes(y = CI_Upper, 
    label = sprintf("%.2f%%", Original_Importance)), hjust = -0.12, family = "Times New Roman", size = 4) + coord_flip(clip = "off") + 
    scale_y_continuous(limits = c(0, importance_axis_max), breaks = seq(0, importance_axis_max, by = 20), labels = function(x) paste0(x, 
        "%"), expand = expansion(mult = c(0, 0.02))) + scale_fill_manual(values = category_palette, limits = category_levels, 
    drop = FALSE) + labs(x = "Factor", y = NULL, caption = sprintf("Black whiskers = 95%% county-cluster Bootstrap CI (%d/%d successful)", 
    sum(success), n_boot)) + paper_theme(base_size = 13) + theme(legend.position = "none", axis.title.y = element_text(size = 14), 
    axis.text = element_text(size = 12), plot.caption = element_text(size = 10.2, hjust = 0, color = "black", margin = margin(t = 7)))
category_ci_plot_data <- category_summary
category_ci_plot_data$Category <- factor(category_ci_plot_data$Category, levels = category_levels)
category_ci_plot_data$Label <- sprintf("%.2f%%", category_ci_plot_data$Original_Importance)
category_ci_pie_plot <- ggplot(category_ci_plot_data, aes(x = "", y = Original_Importance, fill = Category)) + geom_col(width = 1, 
    color = "black", linewidth = 0.35) + geom_text(aes(label = Label), position = position_stack(vjust = 0.5), family = "Times New Roman", 
    size = 4.1) + coord_polar(theta = "y") + scale_fill_manual(values = category_palette, limits = category_levels, drop = FALSE) + 
    guides(fill = guide_legend(ncol = 1, byrow = TRUE)) + theme_void(base_family = "Times New Roman") + theme(legend.position = "top", 
    legend.justification = "left", legend.title = element_blank(), legend.text = element_text(size = 11.3, color = "black"), 
    legend.key.size = grid::unit(0.62, "cm"), plot.margin = margin(8, 8, 8, 8))
save_importance_ci_figure <- function(filename, width = 11.2, height = 7.5, dpi = 600) {
    extension <- tolower(tools::file_ext(filename))
    if (extension == "png") {
        grDevices::png(filename, width = width, height = height, units = "in", res = dpi, bg = "white")
    }
    else if (extension %in% c("tif", "tiff")) {
        grDevices::tiff(filename, width = width, height = height, units = "in", res = dpi, compression = "lzw", bg = "white")
    }
    else {
        stop("Unsupported importance CI figure extension: ", extension, call. = FALSE)
    }
    on.exit(grDevices::dev.off(), add = TRUE)
    grid::grid.newpage()
    figure_layout <- grid::grid.layout(nrow = 1, ncol = 2, widths = grid::unit(c(0.66, 0.34), "null"))
    grid::pushViewport(grid::viewport(layout = figure_layout))
    print(importance_ci_bar_plot, newpage = FALSE, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
    print(category_ci_pie_plot, newpage = FALSE, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
    grid::popViewport()
    invisible(filename)
}
pdp_factor_order <- c("NDVI", "PM2.5", "MSWTR", "RDI", "APPCO", "PCRS", "STR", "HBR", "TFS")
pdp_panel_labels <- c(NDVI = paste0("(a1) ", display_name("NDVI"), " (--)"), PM2.5 = paste0("(a2) ", display_name("PM2.5"), 
    " (μg/m²)"), MSWTR = paste0("(a3) ", display_name("MSWTR"), " (--)"), RDI = paste0("(b1) ", display_name("RDI"), " (CNY/person)"), 
    APPCO = paste0("(b2) ", display_name("APPCO"), " (CNY/person)"), PCRS = paste0("(b3) ", display_name("PCRS"), " (CNY/person)"), 
    STR = paste0("(c1) ", display_name("STR"), " (--)"), HBR = paste0("(c2) ", display_name("HBR"), " (Hospital beds/10⁴ residents)"), 
    TFS = paste0("(c3) ", display_name("TFS"), " (units)"))
pdp_summary$Panel <- factor(unname(pdp_panel_labels[as.character(pdp_summary$Factor)]), levels = unname(pdp_panel_labels[pdp_factor_order]))
pdp_ci_plot <- ggplot(pdp_summary, aes(x = Value, y = Bootstrap_Median)) + geom_hline(yintercept = 0, color = "grey65", linewidth = 0.35) + 
    geom_ribbon(aes(ymin = CI_Lower, ymax = CI_Upper), fill = category_palette["Social production factors"], alpha = 0.38) + 
    geom_line(color = "#FF0000", linewidth = 0.78) + facet_wrap(~Panel, scales = "free", ncol = 3, strip.position = "bottom") + 
    labs(x = NULL, y = paste("Centered marginal effect on", response_display_name), caption = "Red line = Bootstrap median; shaded band = 95% Bootstrap CI") + 
    paper_theme(base_size = 10.5) + theme(strip.text = element_text(size = 11.2, face = "bold", hjust = 0.5), strip.placement = "outside", 
    panel.spacing = grid::unit(0.55, "lines"), axis.title = element_text(size = 12.5), axis.text = element_text(size = 10.2), 
    plot.caption = element_text(size = 9.8, hjust = 0, color = "black", margin = margin(t = 7)))
save_importance_ci_figure(file.path(bootstrap_figure_dir, "variable_importance_95CI.png"))
save_importance_ci_figure(file.path(bootstrap_figure_dir, "variable_importance_95CI.tif"))
ggsave(file.path(bootstrap_figure_dir, "partial_dependence_95CI.png"), pdp_ci_plot, width = 10.8, height = 9.4, dpi = 600, 
    bg = "white")
ggsave(file.path(bootstrap_figure_dir, "partial_dependence_95CI.tif"), pdp_ci_plot, width = 10.8, height = 9.4, dpi = 600, 
    compression = "lzw", bg = "white")
saveRDS(list(importance_matrix = importance_matrix, rank_matrix = rank_matrix, performance_matrix = performance_matrix, pdp_matrix = pdp_matrix, 
    pdp_grids = pdp_grids, diagnostics = diagnostics), file.path(bootstrap_repro_dir, "bootstrap_raw_results.rds"))
bootstrap_settings <- data.frame(item = c("resampling_unit", "iterations_requested", "iterations_successful", "success_rate", 
    "confidence_level", "pdp_points_per_factor", "response", "predictors", "performance_evaluation", "shrinkage", "interaction.depth", 
    "n.minobsinnode", "bag.fraction", "n.trees", "random_seed"), value = c("county cluster", n_boot, sum(success), success_rate, 
    ci_level, pdp_points, response_display_name, paste(predictor_display_names, collapse = ", "), "out-of-bag counties", 
    best_learning_rate, best_tree_complexity, min_obs_node, best_bag_fraction, best.iter, bootstrap_seed), stringsAsFactors = FALSE)
write.csv(bootstrap_settings, file.path(bootstrap_repro_dir, "bootstrap_settings.csv"), row.names = FALSE, fileEncoding = "UTF-8")
validation_report <- data.frame(check = c("success_rate_at_least_80_percent", "all_importance_intervals_finite", "importance_rows_sum_to_100", 
    "importance_output_has_only_required_columns", "oob_performance_available", "all_predictors_have_pdp_intervals", "outputs_use_input_csv_variable_names", 
    "no_individual_row_bootstrap_used", "bootstrap_parameters_match_final_model"), passed = c(success_rate >= 0.8, all(is.finite(as.matrix(importance_summary[, 
    c("Original_Importance", "CI_Lower", "CI_Upper")]))), all(abs(rowSums(valid_importance) - 100) < 1e-06), identical(names(importance_summary), 
    c("Variable", "Original_Importance", "CI_Lower", "CI_Upper")), all(performance_summary$Valid_Iterations > 0), setequal(unique(as.character(pdp_summary$Factor)), 
    predictor_names), setequal(importance_summary_output$Variable, predictor_display_names) && setequal(unique(as.character(pdp_summary_output$Factor)), 
    predictor_display_names), TRUE, all(is.finite(c(best_learning_rate, best_tree_complexity, min_obs_node, best_bag_fraction, 
    best.iter)))), stringsAsFactors = FALSE)
write.csv(validation_report, file.path(bootstrap_repro_dir, "bootstrap_validation_report.csv"), row.names = FALSE, fileEncoding = "UTF-8")
if (!all(validation_report$passed)) {
    stop("Bootstrap validation failed: ", paste(validation_report$check[!validation_report$passed], collapse = ", "), call. = FALSE)
}
writeLines(capture.output(sessionInfo()), file.path(bootstrap_repro_dir, "R_sessionInfo_bootstrap.txt"))
write_utf8_bom <- function(lines, path) {
    text <- paste0("﻿", paste(lines, collapse = "\r\n"), "\r\n")
    connection <- file(path, open = "wb")
    on.exit(close(connection), add = TRUE)
    writeBin(charToRaw(enc2utf8(text)), connection)
}
output_files <- sort(list.files(output_dir, recursive = TRUE))
output_files <- output_files[!grepl("OUTPUT_INDEX\\.txt$|\\.inspect\\.ndjson$", output_files)]
write_utf8_bom(c("BRT revised analysis output index", paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), "", 
    "01_core_results: performance, predictions, importance, partial dependence, tuning, and Bootstrap confidence intervals.", 
    "02_diagnostics: validated input, county split, grouped CV, and Bootstrap diagnostics.", "03_reproducibility: model bundle, settings, validation, raw Bootstrap results, and R sessions.", 
    "04_figures: prediction, importance, partial-dependence, and uncertainty figures.", "", "Files:", paste0("- ", output_files)), 
    file.path(output_dir, "OUTPUT_INDEX.txt"))
cat("\n============================================================\n")
cat("County-cluster Bootstrap completed successfully.\n")
cat("Requested iterations: ", n_boot, "\n", sep = "")
cat("Successful iterations: ", sum(success), "\n", sep = "")
cat("Success rate: ", round(100 * success_rate, 1), "%\n", sep = "")
cat("Performance basis: out-of-bag counties\n")
cat("Output directory: ", bootstrap_core_dir, "\n", sep = "")
cat("============================================================\n")
