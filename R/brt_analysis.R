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
input_override <- trimws(Sys.getenv("BRT_INPUT_FILE", ""))
input_file <- if (nzchar(input_override)) {
    normalizePath(input_override, winslash = "/", mustWork = TRUE)
} else {
    file.path(project_dir, "data", "brt_2010_2022_example.csv")
}
shape_override <- trimws(Sys.getenv("BRT_SHAPE_FILE", ""))
shape_path <- if (nzchar(shape_override)) {
    normalizePath(shape_override, winslash = "/", mustWork = TRUE)
} else {
    file.path(project_dir, "data", "county_boundaries_example.geojson")
}
output_override <- trimws(Sys.getenv("BRT_OUTPUT_DIR", ""))
output_dir <- if (nzchar(output_override)) {
    normalizePath(output_override, winslash = "/", mustWork = FALSE)
} else {
    file.path(project_dir, "results", "brt")
}
core_dir <- file.path(output_dir, "01_core_results")
diagnostic_dir <- file.path(output_dir, "02_diagnostics")
repro_dir <- file.path(output_dir, "03_reproducibility")
figure_dir <- file.path(output_dir, "04_figures")
invisible(lapply(c(output_dir, core_dir, diagnostic_dir, repro_dir, figure_dir), dir.create, recursive = TRUE, showWarnings = FALSE))
random_seed <- 123L
train_fraction <- 0.7
cv_folds <- 10L
initial_n_trees <- 3000L
max_trees <- initial_n_trees
tree_grid <- seq(100L, max_trees, by = 100L)
learning_rates <- c(0.005, 0.01, 0.05)
interaction_depths <- c(3L, 5L)
bag_fractions <- c(0.5, 0.75)
min_obs_node <- 10L
pdp_points <- 100L
response_name <- "HEQ"
predictor_names <- c("NDVI", "PM2.5", "MSWTR", "RDI", "APPCO", "PCRS", "STR", "HBR", "TFS")
required_packages <- c("gbm", "ggplot2", "writexl", "sf", "spdep")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
    stop("Missing R packages: ", paste(missing_packages, collapse = ", "), ". Install them with install.packages(c(", paste(sprintf("'%s'", 
        missing_packages), collapse = ", "), ")).", call. = FALSE)
}
suppressPackageStartupMessages({
    library(gbm)
    library(ggplot2)
})
if (!file.exists(input_file)) {
    stop("Input file not found: ", input_file, call. = FALSE)
}
raw_data <- read.csv(input_file, fileEncoding = "UTF-8", check.names = FALSE, stringsAsFactors = FALSE)
response_source_col <- "Habitat environmental quality index"
original_source_names <- names(raw_data)
display_name_map <- c(HEQ = if ("HSQ" %in% original_source_names) "HSQ" else response_source_col, NDVI = "NDVI", PM2.5 = "PM2.5", 
    MSWTR = if ("Waste" %in% original_source_names) "Waste" else "MSWTR", RDI = if ("Inco" %in% original_source_names) "Inco" else "RDI", 
    APPCO = if ("Agri" %in% original_source_names) "Agri" else "APPCO", PCRS = if ("Reta" %in% original_source_names) "Reta" else "PCRS", 
    STR = if ("Teach" %in% original_source_names) "Teach" else "STR", HBR = if ("Medi" %in% original_source_names) "Medi" else "HBR", 
    TFS = if ("Tran" %in% original_source_names) "Tran" else "TFS")
display_name <- function(x) {
    mapped <- unname(display_name_map[x])
    ifelse(is.na(mapped), x, mapped)
}
response_display_name <- display_name(response_name)
predictor_display_names <- display_name(predictor_names)
source_aliases <- c(HSQ = response_source_col, Waste = "MSWTR", Inco = "RDI", Agri = "APPCO", Reta = "PCRS", Teach = "STR", 
    Medi = "HBR", Tran = "TFS")
for (alias_name in names(source_aliases)) {
    canonical_name <- unname(source_aliases[[alias_name]])
    if (!(canonical_name %in% names(raw_data)) && alias_name %in% names(raw_data)) {
        names(raw_data)[names(raw_data) == alias_name] <- canonical_name
    }
}
required_source_cols <- c("year", "county", response_source_col, predictor_names)
missing_cols <- setdiff(required_source_cols, names(raw_data))
if (length(missing_cols) > 0) {
    stop("Input data are missing columns: ", paste(missing_cols, collapse = ", "), "\nActual columns: ", paste(names(raw_data), 
        collapse = " | "), call. = FALSE)
}
names(raw_data)[names(raw_data) == response_source_col] <- response_name
model_data <- raw_data[, c("year", "county", response_name, predictor_names)]
model_data$county <- trimws(as.character(model_data$county))
numeric_cols <- c("year", response_name, predictor_names)
for (nm in numeric_cols) {
    original <- model_data[[nm]]
    converted <- suppressWarnings(as.numeric(original))
    if (any(is.na(converted) & !is.na(original))) {
        stop("Column '", nm, "' contains non-numeric values.", call. = FALSE)
    }
    model_data[[nm]] <- converted
}
if (anyNA(model_data)) {
    stop("Input data contain missing values.", call. = FALSE)
}
if (anyDuplicated(model_data[c("county", "year")])) {
    stop("Duplicated county-year records were found.", call. = FALSE)
}
if (length(unique(model_data$county)) < 10) {
    stop("Too few counties for grouped validation.", call. = FALSE)
}
if (any(!vapply(model_data[predictor_names], function(x) sd(x) > 0, logical(1)))) {
    stop("At least one predictor has zero variance.", call. = FALSE)
}
model_data_output <- model_data
names(model_data_output) <- display_name(names(model_data_output))
write.csv(model_data_output, file.path(diagnostic_dir, "model_input_validated.csv"), row.names = FALSE, fileEncoding = "UTF-8")
counties <- sort(unique(model_data$county))
set.seed(random_seed)
train_county_n <- max(2L, min(length(counties) - 1L, round(length(counties) * train_fraction)))
train_counties <- sort(sample(counties, train_county_n, replace = FALSE))
test_counties <- sort(setdiff(counties, train_counties))
train <- model_data[model_data$county %in% train_counties, , drop = FALSE]
test <- model_data[model_data$county %in% test_counties, , drop = FALSE]
county_overlap <- intersect(unique(train$county), unique(test$county))
if (length(county_overlap) > 0) {
    stop("County leakage detected between training and test sets.", call. = FALSE)
}
split_assignment <- data.frame(county = counties, split = ifelse(counties %in% train_counties, "train", "test"), stringsAsFactors = FALSE)
write.csv(split_assignment, file.path(diagnostic_dir, "county_train_test_split.csv"), row.names = FALSE, fileEncoding = "UTF-8")
make_group_folds <- function(group_ids, k, seed) {
    unique_groups <- sort(unique(group_ids))
    k <- min(as.integer(k), length(unique_groups))
    set.seed(seed)
    shuffled <- sample(unique_groups, length(unique_groups), replace = FALSE)
    fold_id <- rep(seq_len(k), length.out = length(shuffled))
    split(shuffled, fold_id)
}
cv_county_folds <- make_group_folds(train$county, cv_folds, random_seed + 1L)
cv_assignment <- data.frame(county = unlist(cv_county_folds, use.names = FALSE), fold = rep(seq_along(cv_county_folds), lengths(cv_county_folds)), 
    stringsAsFactors = FALSE)
cv_assignment <- cv_assignment[order(cv_assignment$county), ]
write.csv(cv_assignment, file.path(diagnostic_dir, "county_cv_folds.csv"), row.names = FALSE, fileEncoding = "UTF-8")
model_formula <- as.formula(paste(response_name, "~", paste(predictor_names, collapse = " + ")))
parameter_grid <- expand.grid(learning_rate = learning_rates, tree_complexity = interaction_depths, bag_fraction = bag_fractions, 
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
fit_gbm <- function(data, learning_rate, tree_complexity, bag_fraction, n_trees, seed) {
    set.seed(seed)
    gbm::gbm(formula = model_formula, data = data, distribution = "gaussian", n.trees = as.integer(n_trees), interaction.depth = as.integer(tree_complexity), 
        shrinkage = learning_rate, n.minobsinnode = min_obs_node, bag.fraction = bag_fraction, train.fraction = 1, keep.data = FALSE, 
        verbose = FALSE)
}
cv_rows <- vector("list", nrow(parameter_grid) * length(cv_county_folds))
row_index <- 1L
for (candidate_index in seq_len(nrow(parameter_grid))) {
    pars <- parameter_grid[candidate_index, ]
    for (fold_index in seq_along(cv_county_folds)) {
        validation_counties <- cv_county_folds[[fold_index]]
        fold_train <- train[!train$county %in% validation_counties, , drop = FALSE]
        fold_validation <- train[train$county %in% validation_counties, , drop = FALSE]
        fold_model <- fit_gbm(fold_train, learning_rate = pars$learning_rate, tree_complexity = pars$tree_complexity, bag_fraction = pars$bag_fraction, 
            n_trees = max_trees, seed = random_seed + candidate_index * 100L + fold_index)
        fold_predictions <- predict(fold_model, newdata = fold_validation, n.trees = tree_grid, type = "response")
        if (is.null(dim(fold_predictions))) {
            fold_predictions <- matrix(fold_predictions, ncol = 1L)
        }
        if (nrow(fold_predictions) != nrow(fold_validation)) {
            fold_predictions <- t(fold_predictions)
        }
        squared_errors <- vapply(seq_along(tree_grid), function(j) sum((fold_validation[[response_name]] - fold_predictions[, 
            j])^2), numeric(1))
        cv_rows[[row_index]] <- data.frame(candidate = candidate_index, fold = fold_index, learning_rate = pars$learning_rate, 
            tree_complexity = pars$tree_complexity, bag_fraction = pars$bag_fraction, n_trees = tree_grid, squared_error = squared_errors, 
            n_validation = nrow(fold_validation))
        row_index <- row_index + 1L
    }
}
cv_long <- do.call(rbind, cv_rows)
cv_tree_summary <- aggregate(cbind(squared_error, n_validation) ~ candidate + learning_rate + tree_complexity + bag_fraction + 
    n_trees, data = cv_long, FUN = sum)
cv_tree_summary$CV_error <- sqrt(cv_tree_summary$squared_error/cv_tree_summary$n_validation)
tuning_results <- do.call(rbind, lapply(split(cv_tree_summary, cv_tree_summary$candidate), function(current) {
    current <- current[order(current$CV_error, current$n_trees), ]
    data.frame(candidate = current$candidate[1], learning_rate = current$learning_rate[1], tree_complexity = as.integer(current$tree_complexity[1]), 
        bag_fraction = current$bag_fraction[1], CV_error = current$CV_error[1], best_trees = as.integer(current$n_trees[1]), 
        stringsAsFactors = FALSE)
}))
row.names(tuning_results) <- NULL
tuning_results <- tuning_results[order(tuning_results$CV_error, tuning_results$best_trees), ]
best_parameters <- tuning_results[1, ]
write.csv(cv_long, file.path(diagnostic_dir, "grouped_cv_fold_results.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(tuning_results, file.path(core_dir, "hyperparameter_tuning_summary.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(tuning_results, file.path(core_dir, "BRT_hyperparameter_tuning.csv"), row.names = FALSE, fileEncoding = "UTF-8")
best_learning_rate <- best_parameters$learning_rate
best_tree_complexity <- as.integer(best_parameters$tree_complexity)
best_interaction_depth <- best_tree_complexity
best_bag_fraction <- best_parameters$bag_fraction
best_trees <- as.integer(best_parameters$best_trees)
final_model <- fit_gbm(train, learning_rate = best_learning_rate, tree_complexity = best_tree_complexity, bag_fraction = best_bag_fraction, 
    n_trees = best_trees, seed = random_seed + 999L)
test_prediction <- as.numeric(predict(final_model, newdata = test, n.trees = best_trees, type = "response"))
train_prediction <- as.numeric(predict(final_model, newdata = train, n.trees = best_trees, type = "response"))
regression_metrics <- function(actual, predicted) {
    sse <- sum((actual - predicted)^2)
    sst <- sum((actual - mean(actual))^2)
    data.frame(R2 = if (sst > 0) 
        1 - sse/sst
    else NA_real_, RMSE = sqrt(mean((actual - predicted)^2)), MAE = mean(abs(actual - predicted)))
}
train_metrics <- regression_metrics(train[[response_name]], train_prediction)
test_metrics <- regression_metrics(test[[response_name]], test_prediction)
model_performance <- rbind(data.frame(Dataset = "Training", n = nrow(train), train_metrics), data.frame(Dataset = "Test", 
    n = nrow(test), test_metrics))
test_predictions <- data.frame(year = test$year, county = test$county, actual_response = test[[response_name]], predicted_response = test_prediction, 
    residual = test[[response_name]] - test_prediction, stringsAsFactors = FALSE)
test_predictions <- test_predictions[order(test_predictions$county, test_predictions$year), ]
test_predictions_output <- test_predictions
names(test_predictions_output)[names(test_predictions_output) == "actual_response"] <- paste0("actual_", response_display_name)
names(test_predictions_output)[names(test_predictions_output) == "predicted_response"] <- paste0("predicted_", response_display_name)
write.csv(model_performance, file.path(core_dir, "BRT_model_performance.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(model_performance[model_performance$Dataset == "Test", ], file.path(core_dir, "held_out_county_performance.csv"), 
    row.names = FALSE, fileEncoding = "UTF-8")
final_cv_rows <- lapply(seq_along(cv_county_folds), function(fold_index) {
    validation_counties <- cv_county_folds[[fold_index]]
    fold_train <- train[!train$county %in% validation_counties, , drop = FALSE]
    fold_validation <- train[train$county %in% validation_counties, , drop = FALSE]
    fold_overlap <- intersect(unique(fold_train$county), unique(fold_validation$county))
    if (length(fold_overlap) > 0) {
        stop("County leakage detected in 10-fold CV fold ", fold_index, call. = FALSE)
    }
    fold_model <- fit_gbm(fold_train, learning_rate = best_learning_rate, tree_complexity = best_tree_complexity, bag_fraction = best_bag_fraction, 
        n_trees = best_trees, seed = random_seed + 5000L + fold_index)
    fold_prediction <- as.numeric(predict(fold_model, newdata = fold_validation, n.trees = best_trees, type = "response"))
    fold_metrics <- regression_metrics(fold_validation[[response_name]], fold_prediction)
    data.frame(Fold = as.character(fold_index), N_train = nrow(fold_train), N_validation = nrow(fold_validation), R2 = fold_metrics$R2, 
        RMSE = fold_metrics$RMSE, MAE = fold_metrics$MAE, stringsAsFactors = FALSE)
})
cv_fold_results <- do.call(rbind, final_cv_rows)
cv_numeric_cols <- c("N_train", "N_validation", "R2", "RMSE", "MAE")
cv_mean <- data.frame(Fold = "Mean", as.list(vapply(cv_fold_results[cv_numeric_cols], mean, numeric(1))), check.names = FALSE)
cv_sd <- data.frame(Fold = "SD", as.list(vapply(cv_fold_results[cv_numeric_cols], sd, numeric(1))), check.names = FALSE)
tenfold_cv_results <- rbind(cv_fold_results, cv_mean, cv_sd)
write.csv(tenfold_cv_results, file.path(core_dir, "BRT_10fold_CV_results.csv"), row.names = FALSE, fileEncoding = "UTF-8")
final_parameters <- data.frame(learning_rate = best_learning_rate, tree_complexity = best_tree_complexity, bag_fraction = best_bag_fraction, 
    n_minobsinnode = min_obs_node, initial_n_trees = initial_n_trees, best_trees = best_trees, cv_folds = cv_folds, training_n = nrow(train), 
    test_n = nrow(test), training_counties = length(train_counties), test_counties = length(test_counties), random_seed = random_seed, 
    stringsAsFactors = FALSE)
write.csv(final_parameters, file.path(core_dir, "BRT_final_parameters.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(test_predictions_output, file.path(core_dir, "held_out_county_predictions.csv"), row.names = FALSE, fileEncoding = "UTF-8")
importance_raw <- summary(final_model, n.trees = best_trees, plotit = FALSE)
importance <- data.frame(Rank = seq_len(nrow(importance_raw)), Factor = as.character(importance_raw$var), Relative_Influence = as.numeric(importance_raw$rel.inf), 
    stringsAsFactors = FALSE)
category_map <- c(NDVI = "Environmental ecology factors", PM2.5 = "Environmental ecology factors", MSWTR = "Environmental ecology factors", 
    RDI = "Social production factors", APPCO = "Social production factors", PCRS = "Social production factors", STR = "Residential life factors", 
    HBR = "Residential life factors", TFS = "Residential life factors")
category_levels <- c("Environmental ecology factors", "Social production factors", "Residential life factors")
category_palette <- c(`Environmental ecology factors` = "#4C7778", `Social production factors` = "#D9A591", `Residential life factors` = "#A7A19B")
importance$Category <- unname(category_map[importance$Factor])
importance <- importance[, c("Rank", "Category", "Factor", "Relative_Influence")]
importance_output <- importance
importance_output$Factor <- display_name(importance_output$Factor)
category_importance <- aggregate(Relative_Influence ~ Category, data = importance, FUN = sum)
category_importance <- category_importance[order(category_importance$Relative_Influence, decreasing = TRUE), ]
write.csv(importance_output, file.path(core_dir, "global_variable_importance.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(category_importance, file.path(core_dir, "category_importance.csv"), row.names = FALSE, fileEncoding = "UTF-8")
writexl::write_xlsx(list(global_importance = importance_output, category_summary = category_importance), file.path(core_dir, 
    "global_importance.xlsx"))
partial_dependence <- function(model, data, variable, grid, n_trees) {
    values <- vapply(grid, function(current_value) {
        new_data <- data
        new_data[[variable]] <- current_value
        mean(as.numeric(predict(model, newdata = new_data, n.trees = n_trees, type = "response")))
    }, numeric(1))
    center <- mean(as.numeric(predict(model, newdata = data, n.trees = n_trees, type = "response")))
    data.frame(Value = grid, Marginal_Prediction = values, Marginal_Effect = values - center)
}
pdp_list <- lapply(seq_len(nrow(importance)), function(i) {
    variable <- importance$Factor[i]
    x <- train[[variable]]
    bounds <- as.numeric(quantile(x, probs = c(0.01, 0.99), names = FALSE))
    if (bounds[1] == bounds[2]) 
        bounds <- range(x)
    grid <- seq(bounds[1], bounds[2], length.out = pdp_points)
    current <- partial_dependence(final_model, train, variable, grid, best_trees)
    current$Factor <- variable
    current$Rank <- importance$Rank[i]
    current$Relative_Influence <- importance$Relative_Influence[i]
    current[, c("Rank", "Factor", "Value", "Marginal_Prediction", "Marginal_Effect", "Relative_Influence")]
})
all_pdp_data <- do.call(rbind, pdp_list)
all_pdp_data_output <- all_pdp_data
all_pdp_data_output$Factor <- display_name(all_pdp_data_output$Factor)
write.csv(all_pdp_data_output, file.path(core_dir, "BRT_partial_dependence_data.csv"), row.names = FALSE, fileEncoding = "UTF-8")
writexl::write_xlsx(list(partial_dependence = all_pdp_data_output), file.path(core_dir, "partial_dependence.xlsx"))
if (!file.exists(shape_path)) {
    stop("County Shapefile not found: ", shape_path, call. = FALSE)
}
normalize_county_id <- function(x) {
    x <- gsub("　", " ", as.character(x), fixed = TRUE)
    x <- trimws(x)
    gsub("\\s+", "", x)
}
border_sf <- sf::st_read(shape_path, quiet = TRUE)
shape_id_col <- "county"
if (!shape_id_col %in% names(border_sf)) {
    stop("Boundary file does not contain county field '", shape_id_col, "'. Actual fields: ", paste(names(border_sf), collapse = " | "), 
        call. = FALSE)
}
border_sf$county_id <- normalize_county_id(border_sf[[shape_id_col]])
border_sf <- sf::st_make_valid(border_sf)
if (anyDuplicated(border_sf$county_id)) {
    stop("Duplicated county names in Shapefile.", call. = FALSE)
}
model_data$county_shape_name <- normalize_county_id(model_data$county)
if (!setequal(unique(model_data$county_shape_name), border_sf$county_id)) {
    stop("BRT county names do not match the boundary county field.", call. = FALSE)
}
all_prediction <- as.numeric(predict(final_model, newdata = model_data, n.trees = best_trees, type = "response"))
residual_data <- data.frame(year = model_data$year, county = model_data$county, county_shape_name = model_data$county_shape_name, 
    observed_response = model_data[[response_name]], predicted_response = all_prediction, residual = model_data[[response_name]] - 
        all_prediction, stringsAsFactors = FALSE)
residual_data_output <- residual_data
names(residual_data_output)[names(residual_data_output) == "observed_response"] <- paste0("observed_", response_display_name)
names(residual_data_output)[names(residual_data_output) == "predicted_response"] <- paste0("predicted_", response_display_name)
write.csv(residual_data_output, file.path(diagnostic_dir, "BRT_all_predictions_residuals.csv"), row.names = FALSE, fileEncoding = "UTF-8")
old_s2 <- sf::sf_use_s2()
sf::sf_use_s2(FALSE)
queen_nb <- spdep::poly2nb(border_sf, row.names = border_sf$county_id, queen = TRUE)
sf::sf_use_s2(old_s2)
if (any(spdep::card(queen_nb) == 0)) {
    stop("At least one county has no Queen neighbour: ", paste(border_sf$county_id[spdep::card(queen_nb) == 0], collapse = ", "), 
        call. = FALSE)
}
queen_listw <- spdep::nb2listw(queen_nb, style = "W", zero.policy = FALSE)
target_moran_years <- c(2010, 2015, 2020, 2022)
moran_years <- intersect(target_moran_years, sort(unique(model_data$year)))
if (length(moran_years) == 0L) {
    stop("Input data contain none of the target Moran years.", call. = FALSE)
}
moran_diagnostics <- data.frame(year = integer(), status = character(), reason = character(), stringsAsFactors = FALSE)
moran_results <- do.call(rbind, lapply(moran_years, function(current_year) {
    tryCatch({
        current <- residual_data[residual_data$year == current_year, , drop = FALSE]
        match_index <- match(border_sf$county_id, current$county_shape_name)
        if (nrow(current) != nrow(border_sf) || anyNA(match_index)) {
            stop("county matching was incomplete for this year")
        }
        current_residual <- current$residual[match_index]
        moran_test <- spdep::moran.test(current_residual, queen_listw, randomisation = TRUE, zero.policy = FALSE)
        moran_diagnostics <<- rbind(moran_diagnostics, data.frame(year = current_year, status = "OK", reason = "", stringsAsFactors = FALSE))
        data.frame(year = current_year, n = length(current_residual), Morans_I = unname(moran_test$estimate[["Moran I statistic"]]), 
            expected_I = unname(moran_test$estimate[["Expectation"]]), variance = unname(moran_test$estimate[["Variance"]]), 
            z_score = unname(moran_test$statistic), p_value = moran_test$p.value, stringsAsFactors = FALSE)
    }, error = function(e) {
        reason <- conditionMessage(e)
        warning("Moran's I failed for ", current_year, ": ", reason)
        moran_diagnostics <<- rbind(moran_diagnostics, data.frame(year = current_year, status = "FAILED", reason = reason, 
            stringsAsFactors = FALSE))
        data.frame(year = current_year, n = NA_integer_, Morans_I = NA_real_, expected_I = NA_real_, variance = NA_real_, 
            z_score = NA_real_, p_value = NA_real_, stringsAsFactors = FALSE)
    })
}))
write.csv(moran_results, file.path(core_dir, "BRT_residual_Morans_I.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(moran_diagnostics, file.path(diagnostic_dir, "BRT_residual_Morans_I_diagnostics.csv"), row.names = FALSE, fileEncoding = "UTF-8")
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
prediction_plot <- ggplot(test_predictions, aes(x = actual_response, y = predicted_response)) + geom_point(shape = 21, size = 2.8, 
    stroke = 0.4, color = "black", fill = category_palette["Environmental ecology factors"], alpha = 0.9) + geom_abline(intercept = 0, 
    slope = 1, linewidth = 0.65, linetype = "dashed", color = "black") + geom_smooth(method = "lm", se = TRUE, color = "#FF0000", 
    fill = category_palette["Social production factors"], linewidth = 0.75, alpha = 0.22) + annotate("text", x = -Inf, y = Inf, 
    label = sprintf("RMSE = %.4f; R2 = %.3f; test counties = %d", test_metrics$RMSE, test_metrics$R2, length(test_counties)), 
    hjust = -0.05, vjust = 1.25, family = "Times New Roman", fontface = "bold", size = 4) + labs(x = paste("Observed", response_display_name), 
    y = paste("Predicted", response_display_name)) + paper_theme(base_size = 12.5) + theme(axis.title = element_text(size = 14), 
    axis.text = element_text(size = 11.5))
importance$Factor_label <- display_name(importance$Factor)
importance$Factor_plot <- factor(importance$Factor_label, levels = importance$Factor_label)
importance_bar_plot <- ggplot(importance, aes(x = Factor_plot, y = Relative_Influence, fill = Category)) + geom_col(width = 0.62, 
    color = "black", linewidth = 0.35) + geom_text(aes(label = sprintf("%.2f%%", Relative_Influence)), hjust = -0.12, family = "Times New Roman", 
    size = 4.2) + coord_flip(clip = "off") + scale_y_continuous(limits = c(0, 60), breaks = seq(0, 60, by = 20), labels = function(x) paste0(x, 
    "%"), expand = expansion(mult = c(0, 0.02))) + scale_fill_manual(values = category_palette, limits = category_levels, 
    drop = FALSE) + labs(x = "Factor", y = NULL) + paper_theme(base_size = 13) + theme(legend.position = "none", axis.title.y = element_text(size = 14), 
    axis.text = element_text(size = 12.5))
category_plot_data <- category_importance
category_plot_data$Category <- factor(category_plot_data$Category, levels = category_levels)
category_plot_data$Label <- sprintf("%.2f%%", category_plot_data$Relative_Influence)
category_pie_plot <- ggplot(category_plot_data, aes(x = "", y = Relative_Influence, fill = Category)) + geom_col(width = 1, 
    color = "black", linewidth = 0.35) + geom_text(aes(label = Label), position = position_stack(vjust = 0.5), family = "Times New Roman", 
    size = 4.2) + coord_polar(theta = "y") + scale_fill_manual(values = category_palette, limits = category_levels, drop = FALSE) + 
    guides(fill = guide_legend(ncol = 1, byrow = TRUE)) + theme_void(base_family = "Times New Roman") + theme(legend.position = "top", 
    legend.justification = "left", legend.title = element_blank(), legend.text = element_text(size = 11.5, color = "black"), 
    legend.key.size = grid::unit(0.62, "cm"), plot.margin = margin(8, 8, 8, 8))
save_importance_figure <- function(filename, width = 10.8, height = 7.5, dpi = 600) {
    extension <- tolower(tools::file_ext(filename))
    if (extension == "png") {
        grDevices::png(filename, width = width, height = height, units = "in", res = dpi, bg = "white")
    }
    else if (extension %in% c("tif", "tiff")) {
        grDevices::tiff(filename, width = width, height = height, units = "in", res = dpi, compression = "lzw", bg = "white")
    }
    else {
        stop("Unsupported importance figure extension: ", extension, call. = FALSE)
    }
    on.exit(grDevices::dev.off(), add = TRUE)
    grid::grid.newpage()
    figure_layout <- grid::grid.layout(nrow = 1, ncol = 2, widths = grid::unit(c(0.64, 0.36), "null"))
    grid::pushViewport(grid::viewport(layout = figure_layout))
    print(importance_bar_plot, newpage = FALSE, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
    print(category_pie_plot, newpage = FALSE, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
    grid::popViewport()
    invisible(filename)
}
pdp_factor_order <- c("NDVI", "PM2.5", "MSWTR", "RDI", "APPCO", "PCRS", "STR", "HBR", "TFS")
pdp_panel_labels <- c(NDVI = paste0("(a1) ", display_name("NDVI"), " (--)"), PM2.5 = paste0("(a2) ", display_name("PM2.5"), 
    " (μg/m²)"), MSWTR = paste0("(a3) ", display_name("MSWTR"), " (--)"), RDI = paste0("(b1) ", display_name("RDI"), " (CNY/person)"), 
    APPCO = paste0("(b2) ", display_name("APPCO"), " (CNY/person)"), PCRS = paste0("(b3) ", display_name("PCRS"), " (CNY/person)"), 
    STR = paste0("(c1) ", display_name("STR"), " (--)"), HBR = paste0("(c2) ", display_name("HBR"), " (Hospital beds/10⁴ residents)"), 
    TFS = paste0("(c3) ", display_name("TFS"), " (units)"))
all_pdp_data$Panel <- factor(unname(pdp_panel_labels[as.character(all_pdp_data$Factor)]), levels = unname(pdp_panel_labels[pdp_factor_order]))
pdp_plot <- ggplot(all_pdp_data, aes(x = Value, y = Marginal_Effect)) + geom_hline(yintercept = 0, color = "grey65", linewidth = 0.35) + 
    geom_line(color = "#FF0000", linewidth = 0.78) + facet_wrap(~Panel, scales = "free", ncol = 3, strip.position = "bottom") + 
    labs(x = NULL, y = paste("Centered marginal effect on", response_display_name)) + paper_theme(base_size = 10.5) + theme(strip.text = element_text(size = 11.2, 
    face = "bold", hjust = 0.5), strip.placement = "outside", panel.spacing = grid::unit(0.55, "lines"), axis.title = element_text(size = 12.5), 
    axis.text = element_text(size = 10.2))
ggsave(file.path(figure_dir, "held_out_prediction.png"), prediction_plot, width = 7.2, height = 5.6, dpi = 600, bg = "white")
save_importance_figure(file.path(figure_dir, "global_variable_importance.png"))
save_importance_figure(file.path(figure_dir, "global_variable_importance.tif"))
ggsave(file.path(figure_dir, "partial_dependence_9_factors.png"), pdp_plot, width = 10.8, height = 9.4, dpi = 600, bg = "white")
ggsave(file.path(figure_dir, "partial_dependence_9_factors.tif"), pdp_plot, width = 10.8, height = 9.4, dpi = 600, compression = "lzw", 
    bg = "white")
model_bundle <- list(model = final_model, formula = model_formula, predictors = predictor_names, response = response_name, 
    display_name_map = display_name_map, response_display_name = response_display_name, best_trees = best_trees, best_learning_rate = best_learning_rate, 
    best_tree_complexity = best_tree_complexity, best_interaction_depth = best_interaction_depth, bag_fraction = best_bag_fraction, 
    min_obs_node = min_obs_node, initial_n_trees = initial_n_trees, cv_folds = cv_folds, random_seed = random_seed, train_counties = train_counties, 
    test_counties = test_counties, train_data = train, test_data = test, model_performance = model_performance, tenfold_cv_results = tenfold_cv_results, 
    moran_results = moran_results)
saveRDS(model_bundle, file.path(repro_dir, "BRT_model_bundle.rds"))
analysis_settings <- data.frame(item = c("input_file", "shape_path", "response", "predictors", "number_of_counties", "number_of_observations", 
    "train_counties", "test_counties", "grouped_cv_folds", "best_learning_rate", "best_tree_complexity", "best_bag_fraction", 
    "initial_n_trees", "best_trees", "min_obs_node", "random_seed"), value = c(input_file, shape_path, response_display_name, 
    paste(predictor_display_names, collapse = ", "), length(counties), nrow(model_data), length(train_counties), length(test_counties), 
    length(cv_county_folds), best_learning_rate, best_tree_complexity, best_bag_fraction, initial_n_trees, best_trees, min_obs_node, 
    random_seed), stringsAsFactors = FALSE)
write.csv(analysis_settings, file.path(repro_dir, "analysis_settings.csv"), row.names = FALSE, fileEncoding = "UTF-8")
required_revision_outputs <- file.path(core_dir, c("BRT_hyperparameter_tuning.csv", "BRT_model_performance.csv", "BRT_10fold_CV_results.csv", 
    "BRT_final_parameters.csv", "BRT_residual_Morans_I.csv"))
validation_report <- data.frame(check = c("all_required_columns_present", "no_missing_values", "no_duplicate_county_year", 
    "final_two_predictors_read_by_name", "no_county_overlap_train_test", "grid_has_all_12_parameter_combinations", "grid_selected_minimum_cv_error", 
    "tenfold_county_grouping_has_no_leakage", "performance_uses_single_R2_column", "all_train_predictions_finite", "all_test_predictions_finite", 
    "importance_sums_to_100", "all_predictors_in_importance", "partial_dependence_complete", "outputs_use_input_csv_variable_names", 
    "moran_all_available_years_completed", "all_revision_csv_files_created"), passed = c(length(missing_cols) == 0, !anyNA(model_data), 
    !anyDuplicated(model_data[c("county", "year")]), isTRUE(all.equal(model_data$HBR, as.numeric(raw_data$HBR), check.attributes = FALSE)) && 
        isTRUE(all.equal(model_data$TFS, as.numeric(raw_data$TFS), check.attributes = FALSE)), length(county_overlap) == 
        0, nrow(tuning_results) == 12L, isTRUE(all.equal(best_parameters$CV_error, min(tuning_results$CV_error))), all(vapply(cv_county_folds, 
        function(validation_counties) {
            length(intersect(unique(train$county[!train$county %in% validation_counties]), unique(train$county[train$county %in% 
                validation_counties]))) == 0
        }, logical(1))), identical(names(model_performance), c("Dataset", "n", "R2", "RMSE", "MAE")), all(is.finite(train_prediction)), 
    all(is.finite(test_prediction)), abs(sum(importance$Relative_Influence) - 100) < 1e-06, setequal(importance$Factor, predictor_names), 
    nrow(all_pdp_data) == length(predictor_names) * pdp_points, identical(names(model_data_output), c("year", "county", response_display_name, 
        predictor_display_names)) && setequal(importance_output$Factor, predictor_display_names) && setequal(unique(all_pdp_data_output$Factor), 
        predictor_display_names) && all(c(paste0("actual_", response_display_name), paste0("predicted_", response_display_name)) %in% 
        names(test_predictions_output)), setequal(moran_results$year, moran_years) && all(is.finite(as.matrix(moran_results[, 
        -1, drop = FALSE]))) && all(moran_diagnostics$status == "OK"), all(file.exists(required_revision_outputs))), stringsAsFactors = FALSE)
write.csv(validation_report, file.path(repro_dir, "automatic_validation_report.csv"), row.names = FALSE, fileEncoding = "UTF-8")
if (!all(validation_report$passed)) {
    stop("Automatic validation failed: ", paste(validation_report$check[!validation_report$passed], collapse = ", "), call. = FALSE)
}
writeLines(capture.output(sessionInfo()), file.path(repro_dir, "R_sessionInfo.txt"))
write_utf8_bom <- function(lines, path) {
    text <- paste0("﻿", paste(lines, collapse = "\r\n"), "\r\n")
    connection <- file(path, open = "wb")
    on.exit(close(connection), add = TRUE)
    writeBin(charToRaw(enc2utf8(text)), connection)
}
output_files <- sort(list.files(output_dir, recursive = TRUE))
output_files <- output_files[!grepl("OUTPUT_INDEX\\.txt$|\\.inspect\\.ndjson$", output_files)]
write_utf8_bom(c("BRT revised analysis output index", paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), "", 
    "01_core_results: performance, 10-fold CV, parameters, Moran's I, importance, partial dependence, and tuning.", "02_diagnostics: validated input, county split, grouped CV and Moran matching diagnostics.", 
    "03_reproducibility: model bundle, settings, validation, and R session.", "04_figures: prediction, importance, and partial-dependence figures.", 
    paste0("Displayed CSV variable names: ", paste(c(response_display_name, predictor_display_names), collapse = ", ")), 
    "", "Files:", paste0("- ", output_files)), file.path(output_dir, "OUTPUT_INDEX.txt"))
cat("\n============================================================\n")
cat("BRT main analysis completed successfully.\n")
cat("Project directory: ", project_dir, "\n", sep = "")
cat("Output directory: ", output_dir, "\n", sep = "")
cat("Observations: ", nrow(model_data), "; counties: ", length(counties), "\n", sep = "")
cat("Train/test counties: ", length(train_counties), "/", length(test_counties), "\n", sep = "")
cat("Best learning rate: ", best_learning_rate, "\n", sep = "")
cat("Best tree complexity: ", best_tree_complexity, "\n", sep = "")
cat("Best bag fraction: ", best_bag_fraction, "\n", sep = "")
cat("Best trees: ", best_trees, "\n", sep = "")
cat("Held-out RMSE: ", signif(test_metrics$RMSE, 6), "\n", sep = "")
cat("Held-out R2: ", signif(test_metrics$R2, 6), "\n", sep = "")
cat("Top factor: ", display_name(importance$Factor[1]), " (", round(importance$Relative_Influence[1], 2), "%)\n", sep = "")
cat("============================================================\n")
