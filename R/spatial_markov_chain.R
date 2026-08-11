get_script_dir <- function() {
    args <- commandArgs(trailingOnly = FALSE)
    file_arg <- grep("^--file=", args, value = TRUE)
    if (length(file_arg) > 0) {
        return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE)))
    }
    normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}
project_dir <- normalizePath(file.path(get_script_dir(), ".."), winslash = "/", mustWork = TRUE)
shape_override <- trimws(Sys.getenv("SMC_SHAPE_FILE", ""))
shape_path <- if (nzchar(shape_override)) {
    normalizePath(shape_override, winslash = "/", mustWork = TRUE)
} else {
    file.path(project_dir, "data", "county_boundaries_example.geojson")
}
hsq_override <- trimws(Sys.getenv("SMC_INPUT_FILE", ""))
hsq_path <- if (nzchar(hsq_override)) {
    normalizePath(hsq_override, winslash = "/", mustWork = TRUE)
} else {
    file.path(project_dir, "data", "spatial_markov_hsq_example.csv")
}
output_override <- trimws(Sys.getenv("SMC_OUTPUT_DIR", ""))
output_dir <- if (nzchar(output_override)) {
    normalizePath(output_override, winslash = "/", mustWork = FALSE)
} else {
    file.path(project_dir, "results", "spatial_markov")
}
core_dir <- file.path(output_dir, "01_core_results")
diagnostic_dir <- file.path(output_dir, "02_diagnostics")
repro_dir <- file.path(output_dir, "03_reproducibility")
shape_id_col <- "county"
csv_id_col <- "county"
csv_encoding <- "UTF-8"
years_all <- c(2010, 2015, 2020, 2022)
manual_year_col_map <- NULL
state_levels <- c("LL", "RLL", "ML", "RHL", "HL")
n_permutations <- 9999
random_seed <- 20260805
make_plots <- TRUE
packages <- c("sf", "spdep", "dplyr", "tidyr", "ggplot2")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
    install.packages(missing_packages, dependencies = TRUE, repos = "https://cloud.r-project.org")
}
suppressPackageStartupMessages({
    library(sf)
    library(spdep)
    library(dplyr)
    library(tidyr)
    library(ggplot2)
})
for (folder in c(output_dir, core_dir, diagnostic_dir, repro_dir)) {
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
}
normalize_id <- function(x) {
    x <- gsub("　", " ", as.character(x), fixed = TRUE)
    x <- trimws(x)
    gsub("\\s+", "", x)
}
to_numeric_safe <- function(x, col_name) {
    original <- x
    x <- gsub(",", "", trimws(as.character(x)), fixed = TRUE)
    out <- suppressWarnings(as.numeric(x))
    bad <- is.na(out) & !is.na(original) & trimws(as.character(original)) != ""
    if (any(bad)) {
        stop("Column ", col_name, " contains non-numeric values, e.g. ", paste(head(unique(original[bad]), 5), collapse = ", "), 
            call. = FALSE)
    }
    out
}
resolve_year_columns <- function(data, years, manual_map = NULL) {
    nms <- names(data)
    if (!is.null(manual_map)) {
        selected <- unname(manual_map[as.character(years)])
        if (length(selected) != length(years) || anyNA(selected)) {
            stop("manual_year_col_map must contain 2010, 2015, 2020, and 2022.", call. = FALSE)
        }
        missing_cols <- setdiff(selected, nms)
        if (length(missing_cols) > 0) {
            stop("These mapped columns do not exist: ", paste(missing_cols, collapse = ", "), "\nActual columns: ", paste(nms, 
                collapse = " | "), call. = FALSE)
        }
        names(selected) <- as.character(years)
        return(selected)
    }
    result <- setNames(character(length(years)), as.character(years))
    for (yr in years) {
        y <- as.character(yr)
        exact_candidates <- c(y, paste0("X", y), paste0("HSQ", y), paste0("HSQ_", y), paste0("HSQ.X", y), paste0("HSQ_X", 
            y), paste0("人居环境质量", y), paste0("人居质量", y), paste0("综合值", y), paste0("综合指数", 
            y), paste0("功能值", y))
        hits <- nms[tolower(nms) %in% tolower(exact_candidates)]
        if (length(hits) != 1) {
            all_hits <- grep(y, nms, value = TRUE, fixed = TRUE)
            preferred <- all_hits[grepl("HSQ|human|settlement|人居|综合|质量|功能", all_hits, ignore.case = TRUE)]
            if (length(preferred) == 1) {
                hits <- preferred
            }
            else if (length(all_hits) == 1) {
                hits <- all_hits
            }
        }
        if (length(hits) != 1) {
            stop("Cannot uniquely identify the HSQ column for ", y, ".\n", "Candidates containing the year: ", ifelse(length(grep(y, 
                nms, value = TRUE, fixed = TRUE)) == 0, "none", paste(grep(y, nms, value = TRUE, fixed = TRUE), collapse = ", ")), 
                "\nPlease fill in manual_year_col_map.\n", "Actual columns: ", paste(nms, collapse = " | "), call. = FALSE)
        }
        result[y] <- hits
    }
    result
}
classify_hsq <- function(x, fixed_breaks, labels) {
    factor(cut(x, breaks = c(-Inf, fixed_breaks, Inf), labels = labels, include.lowest = TRUE, right = TRUE), levels = labels, 
        ordered = TRUE)
}
row_probabilities <- function(counts) {
    probs <- matrix(NA_real_, nrow = nrow(counts), ncol = ncol(counts), dimnames = dimnames(counts))
    totals <- rowSums(counts)
    ok <- totals > 0
    probs[ok, ] <- counts[ok, , drop = FALSE]/totals[ok]
    probs
}
markov_matrix <- function(data, states) {
    counts <- table(factor(data$from_state, levels = states), factor(data$to_state, levels = states))
    dimnames(counts) <- list(from_state = states, to_state = states)
    list(counts = counts, probabilities = row_probabilities(counts), origin_n = rowSums(counts))
}
spatial_markov_matrices <- function(data, states) {
    out <- setNames(vector("list", length(states)), states)
    for (lag_level in states) {
        sub <- data[as.character(data$lag_state) == lag_level, , drop = FALSE]
        mm <- markov_matrix(sub, states)
        out[[lag_level]] <- list(n = nrow(sub), counts = mm$counts, probabilities = mm$probabilities, origin_n = mm$origin_n)
    }
    out
}
matrix_long <- function(x, value_name) {
    out <- as.data.frame(as.table(x), stringsAsFactors = FALSE)
    names(out) <- c("from_state", "to_state", value_name)
    out
}
spatial_long <- function(spatial_results) {
    counts <- bind_rows(lapply(names(spatial_results), function(k) {
        current <- spatial_results[[k]]
        matrix_long(current$counts, "count") %>% mutate(lag_state = k, n_lag_environment = current$n, origin_n = unname(current$origin_n[match(from_state, 
            names(current$origin_n))]), .before = 1)
    }))
    probabilities <- bind_rows(lapply(names(spatial_results), function(k) {
        current <- spatial_results[[k]]
        matrix_long(current$probabilities, "probability") %>% mutate(lag_state = k, n_lag_environment = current$n, origin_n = unname(current$origin_n[match(from_state, 
            names(current$origin_n))]), .before = 1)
    }))
    list(counts = counts, probabilities = probabilities)
}
write_matrix <- function(x, file, origin_n = NULL) {
    out <- data.frame(from_state = rownames(x), as.data.frame(x, check.names = FALSE), check.names = FALSE)
    if (!is.null(origin_n)) {
        out <- data.frame(from_state = out$from_state, origin_n = as.numeric(origin_n[out$from_state]), out[, setdiff(names(out), 
            "from_state"), drop = FALSE], check.names = FALSE)
    }
    write.csv(out, file, row.names = FALSE, fileEncoding = "UTF-8", na = "")
}
build_queen_weights <- function(sf_data) {
    old_s2 <- sf::sf_use_s2()
    on.exit(sf::sf_use_s2(old_s2), add = TRUE)
    sf::sf_use_s2(FALSE)
    nb <- spdep::poly2nb(sf_data, row.names = sf_data$county_id, queen = TRUE)
    neighbour_n <- spdep::card(nb)
    if (any(neighbour_n == 0)) {
        stop("No Queen neighbour was found for: ", paste(sf_data$county_id[neighbour_n == 0], collapse = ", "), ". Check the polygon topology.", 
            call. = FALSE)
    }
    list(nb = nb, listw = spdep::nb2listw(nb, style = "W", zero.policy = FALSE), neighbour_n = neighbour_n)
}
build_transitions <- function(sf_data, pairs, states) {
    out <- bind_rows(lapply(seq_len(nrow(pairs)), function(i) {
        from_year <- pairs$from_year[i]
        to_year <- pairs$to_year[i]
        data.frame(county_id = sf_data$county_id, period = pairs$period[i], from_year = from_year, to_year = to_year, from_hsq = sf_data[[paste0("HSQ_", 
            from_year)]], to_hsq = sf_data[[paste0("HSQ_", to_year)]], from_state = as.character(sf_data[[paste0("state_", 
            from_year)]]), to_state = as.character(sf_data[[paste0("state_", to_year)]]), lag_hsq_at_origin = sf_data[[paste0("lag_HSQ_", 
            from_year)]], lag_state = as.character(sf_data[[paste0("lag_state_", from_year)]]), stringsAsFactors = FALSE)
    }))
    out <- out %>% mutate(from_state = factor(from_state, levels = states, ordered = TRUE), to_state = factor(to_state, levels = states, 
        ordered = TRUE), lag_state = factor(lag_state, levels = states, ordered = TRUE))
    if (anyNA(out)) {
        stop("Transition data contain NA values.", call. = FALSE)
    }
    out
}
smc_permutation_test <- function(data, states, B = 9999, seed = 1) {
    d <- data %>% transmute(from_state = as.character(from_state), to_state = as.character(to_state), lag_state = as.character(lag_state))
    test_statistic <- function(from, to, lag) {
        stat <- 0
        for (origin in states) {
            idx <- which(from == origin)
            if (length(idx) == 0) 
                next
            tab <- table(factor(lag[idx], levels = states), factor(to[idx], levels = states))
            tab <- tab[rowSums(tab) > 0, colSums(tab) > 0, drop = FALSE]
            if (nrow(tab) < 2 || ncol(tab) < 2) 
                next
            expected <- outer(rowSums(tab), colSums(tab))/sum(tab)
            valid <- expected > 0
            stat <- stat + sum((tab[valid] - expected[valid])^2/expected[valid])
        }
        stat
    }
    observed <- test_statistic(d$from_state, d$to_state, d$lag_state)
    groups <- split(seq_len(nrow(d)), d$from_state)
    set.seed(seed)
    simulated <- numeric(B)
    for (b in seq_len(B)) {
        permuted_to <- d$to_state
        for (idx in groups) {
            if (length(idx) > 1) {
                permuted_to[idx] <- sample(permuted_to[idx], replace = FALSE)
            }
        }
        simulated[b] <- test_statistic(d$from_state, permuted_to, d$lag_state)
    }
    data.frame(n_transitions = nrow(d), statistic = observed, permutations = B, p_value = (1 + sum(simulated >= observed))/(B + 
        1))
}
plot_markov <- function(prob_matrix, title, file) {
    dat <- matrix_long(prob_matrix, "probability") %>% mutate(from_state = factor(from_state, levels = state_levels), to_state = factor(to_state, 
        levels = state_levels))
    p <- ggplot(dat, aes(to_state, from_state, fill = probability)) + geom_tile(color = "white") + geom_text(aes(label = ifelse(is.na(probability), 
        "", sprintf("%.3f", probability))), size = 3.4) + scale_fill_gradient(low = "white", high = "steelblue", limits = c(0, 
        1), na.value = "grey90") + labs(title = title, x = "Destination state", y = "Origin state", fill = "Probability") + 
        theme_minimal(base_size = 12) + theme(panel.grid = element_blank())
    ggsave(file, p, width = 7, height = 5.5, dpi = 300)
}
plot_spatial_markov <- function(prob_long, title, file) {
    dat <- prob_long %>% mutate(lag_state = factor(lag_state, levels = state_levels), from_state = factor(from_state, levels = state_levels), 
        to_state = factor(to_state, levels = state_levels))
    p <- ggplot(dat, aes(to_state, from_state, fill = probability)) + geom_tile(color = "white") + geom_text(aes(label = ifelse(is.na(probability), 
        "", sprintf("%.2f", probability))), size = 2.5) + facet_wrap(~lag_state, ncol = 3) + scale_fill_gradient(low = "white", 
        high = "steelblue", limits = c(0, 1), na.value = "grey90") + labs(title = title, subtitle = "Panel = spatial-lag state in the origin year", 
        x = "Destination state", y = "Origin state", fill = "Probability") + theme_minimal(base_size = 11) + theme(panel.grid = element_blank())
    ggsave(file, p, width = 11, height = 8, dpi = 300)
}
run_analysis <- function(data, name, states, B, seed, make_plots, write_period_diagnostics = FALSE) {
    core_folder <- file.path(core_dir, name)
    diagnostic_folder <- file.path(diagnostic_dir, name)
    dir.create(core_folder, recursive = TRUE, showWarnings = FALSE)
    dir.create(diagnostic_folder, recursive = TRUE, showWarnings = FALSE)
    write.csv(data, file.path(diagnostic_folder, "transition_observations.csv"), row.names = FALSE, fileEncoding = "UTF-8", 
        na = "")
    ordinary <- markov_matrix(data, states)
    write_matrix(ordinary$counts, file.path(diagnostic_folder, "ordinary_markov_counts.csv"), origin_n = ordinary$origin_n)
    write_matrix(ordinary$probabilities, file.path(core_folder, "ordinary_markov_probabilities.csv"), origin_n = ordinary$origin_n)
    spatial <- spatial_markov_matrices(data, states)
    long <- spatial_long(spatial)
    write.csv(long$counts, file.path(diagnostic_folder, "spatial_markov_counts_long.csv"), row.names = FALSE, fileEncoding = "UTF-8", 
        na = "")
    write.csv(long$probabilities, file.path(diagnostic_folder, "spatial_markov_probabilities_long.csv"), row.names = FALSE, 
        fileEncoding = "UTF-8", na = "")
    origin_n <- long$counts %>% group_by(lag_state, from_state) %>% summarise(origin_n = sum(count), .groups = "drop")
    paper_table <- long$probabilities %>% select(lag_state, from_state, to_state, probability) %>% pivot_wider(names_from = to_state, 
        values_from = probability, names_prefix = "P_to_") %>% left_join(origin_n, by = c("lag_state", "from_state")) %>% 
        relocate(origin_n, .after = from_state) %>% arrange(factor(lag_state, levels = states), factor(from_state, levels = states))
    write.csv(paper_table, file.path(core_folder, "spatial_markov_table_for_paper.csv"), row.names = FALSE, fileEncoding = "UTF-8", 
        na = "")
    perm <- smc_permutation_test(data, states, B, seed)
    write.csv(perm, file.path(core_folder, "spatial_effect_permutation_test.csv"), row.names = FALSE, fileEncoding = "UTF-8")
    if (write_period_diagnostics && length(unique(data$period)) > 1) {
        period_folder <- file.path(diagnostic_dir, "03_period_diagnostics")
        dir.create(period_folder, recursive = TRUE, showWarnings = FALSE)
        period_ordinary_counts <- list()
        period_ordinary_probabilities <- list()
        period_spatial_counts <- list()
        period_spatial_probabilities <- list()
        for (p in unique(data$period)) {
            pd <- data %>% filter(period == p)
            pm <- markov_matrix(pd, states)
            ps <- spatial_long(spatial_markov_matrices(pd, states))
            period_ordinary_counts[[p]] <- matrix_long(pm$counts, "count") %>% mutate(period = p, origin_n = unname(pm$origin_n[match(from_state, 
                names(pm$origin_n))]), .before = 1)
            period_ordinary_probabilities[[p]] <- matrix_long(pm$probabilities, "probability") %>% mutate(period = p, origin_n = unname(pm$origin_n[match(from_state, 
                names(pm$origin_n))]), .before = 1)
            period_spatial_counts[[p]] <- ps$counts %>% mutate(period = p, .before = 1)
            period_spatial_probabilities[[p]] <- ps$probabilities %>% mutate(period = p, .before = 1)
        }
        write.csv(bind_rows(period_ordinary_counts), file.path(period_folder, "period_ordinary_counts_long.csv"), row.names = FALSE, 
            fileEncoding = "UTF-8", na = "")
        write.csv(bind_rows(period_ordinary_probabilities), file.path(period_folder, "period_ordinary_probabilities_long.csv"), 
            row.names = FALSE, fileEncoding = "UTF-8", na = "")
        write.csv(bind_rows(period_spatial_counts), file.path(period_folder, "period_spatial_counts_long.csv"), row.names = FALSE, 
            fileEncoding = "UTF-8", na = "")
        write.csv(bind_rows(period_spatial_probabilities), file.path(period_folder, "period_spatial_probabilities_long.csv"), 
            row.names = FALSE, fileEncoding = "UTF-8", na = "")
    }
    if (make_plots) {
        plot_markov(ordinary$probabilities, paste0(name, ": ordinary Markov"), file.path(core_folder, "ordinary_markov_heatmap.png"))
        plot_spatial_markov(long$probabilities, paste0(name, ": spatial Markov"), file.path(core_folder, "spatial_markov_heatmap.png"))
    }
    list(ordinary = ordinary, spatial = spatial, long = long, permutation = perm)
}
if (!file.exists(shape_path)) stop("Shapefile not found: ", shape_path)
if (!file.exists(hsq_path)) stop("HSQ CSV not found: ", hsq_path)
border_sf <- st_read(shape_path, quiet = TRUE)
if (!shape_id_col %in% names(border_sf)) {
    stop("The shapefile does not contain field '", shape_id_col, "'.\n", "Actual fields: ", paste(names(border_sf), collapse = " | "))
}
hsq_raw <- read.csv(hsq_path, fileEncoding = csv_encoding, check.names = FALSE, stringsAsFactors = FALSE)
if (!csv_id_col %in% names(hsq_raw)) {
    stop("The CSV does not contain field '", csv_id_col, "'.\n", "Actual fields: ", paste(names(hsq_raw), collapse = " | "))
}
year_col_map <- resolve_year_columns(hsq_raw, years_all, manual_year_col_map)
cat("Detected HSQ columns:\n")
print(year_col_map)
border_sf$county_id <- normalize_id(border_sf[[shape_id_col]])
hsq_raw$county_id <- normalize_id(hsq_raw[[csv_id_col]])
if (anyDuplicated(border_sf$county_id)) {
    stop("Duplicated county names in shapefile.")
}
if (anyDuplicated(hsq_raw$county_id)) {
    stop("Duplicated county names in HSQ CSV.")
}
hsq_wide <- hsq_raw[, c("county_id", unname(year_col_map)), drop = FALSE]
names(hsq_wide) <- c("county_id", paste0("HSQ_", years_all))
for (yr in years_all) {
    col <- paste0("HSQ_", yr)
    hsq_wide[[col]] <- to_numeric_safe(hsq_wide[[col]], col)
}
merged_sf <- border_sf %>% left_join(hsq_wide, by = "county_id") %>% st_make_valid()
hsq_cols <- paste0("HSQ_", years_all)
if (any(!complete.cases(st_drop_geometry(merged_sf)[, hsq_cols]))) {
    bad <- merged_sf$county_id[!complete.cases(st_drop_geometry(merged_sf)[, hsq_cols])]
    stop("Missing HSQ values after the join for: ", paste(unique(bad), collapse = ", "), ". Check county names and the four HSQ columns.")
}
if (any(st_is_empty(merged_sf))) {
    stop("Empty geometry found in the shapefile.")
}
pooled_hsq <- unlist(st_drop_geometry(merged_sf)[, hsq_cols], use.names = FALSE)
fixed_breaks <- as.numeric(quantile(pooled_hsq, probs = c(0.2, 0.4, 0.6, 0.8), type = 7, names = FALSE))
if (anyDuplicated(fixed_breaks)) {
    stop("Duplicated pooled quintile cut points: ", paste(fixed_breaks, collapse = ", "), ". Five stable classes cannot be formed.")
}
threshold_table <- data.frame(state = state_levels, lower_bound = c(-Inf, fixed_breaks), upper_bound = c(fixed_breaks, Inf), 
    interval = c(paste0("HSQ <= ", signif(fixed_breaks[1], 8)), paste0(signif(fixed_breaks[1], 8), " < HSQ <= ", signif(fixed_breaks[2], 
        8)), paste0(signif(fixed_breaks[2], 8), " < HSQ <= ", signif(fixed_breaks[3], 8)), paste0(signif(fixed_breaks[3], 
        8), " < HSQ <= ", signif(fixed_breaks[4], 8)), paste0("HSQ > ", signif(fixed_breaks[4], 8))))
write.csv(threshold_table, file.path(core_dir, "fixed_quintile_thresholds.csv"), row.names = FALSE, fileEncoding = "UTF-8")
cat("\nPooled fixed thresholds:\n")
print(threshold_table)
weights <- build_queen_weights(merged_sf)
listw <- weights$listw
write.csv(data.frame(county_id = merged_sf$county_id, queen_neighbour_n = weights$neighbour_n), file.path(diagnostic_dir, 
    "queen_neighbour_summary.csv"), row.names = FALSE, fileEncoding = "UTF-8")
for (yr in years_all) {
    merged_sf[[paste0("state_", yr)]] <- classify_hsq(merged_sf[[paste0("HSQ_", yr)]], fixed_breaks, state_levels)
    merged_sf[[paste0("lag_HSQ_", yr)]] <- as.numeric(spdep::lag.listw(listw, merged_sf[[paste0("HSQ_", yr)]], zero.policy = FALSE, 
        NAOK = FALSE))
    merged_sf[[paste0("lag_state_", yr)]] <- classify_hsq(merged_sf[[paste0("lag_HSQ_", yr)]], fixed_breaks, state_levels)
}
assignments <- bind_rows(lapply(years_all, function(yr) {
    data.frame(county_id = merged_sf$county_id, year = yr, HSQ = merged_sf[[paste0("HSQ_", yr)]], state = as.character(merged_sf[[paste0("state_", 
        yr)]]), lag_HSQ = merged_sf[[paste0("lag_HSQ_", yr)]], lag_state = as.character(merged_sf[[paste0("lag_state_", yr)]]))
}))
write.csv(assignments, file.path(diagnostic_dir, "county_year_state_assignments.csv"), row.names = FALSE, fileEncoding = "UTF-8", 
    na = "")
state_distribution <- assignments %>% mutate(state = factor(state, levels = state_levels)) %>% count(year, state, name = "n") %>% 
    complete(year = years_all, state = factor(state_levels, levels = state_levels), fill = list(n = 0)) %>% group_by(year) %>% 
    mutate(proportion = n/sum(n)) %>% ungroup()
write.csv(state_distribution, file.path(core_dir, "state_distribution_by_year.csv"), row.names = FALSE, fileEncoding = "UTF-8")
main_pairs <- data.frame(from_year = c(2010, 2015), to_year = c(2015, 2020), period = c("2010-2015", "2015-2020"))
sensitivity_pairs <- data.frame(from_year = 2020, to_year = 2022, period = "2020-2022")
main_data <- build_transitions(merged_sf, main_pairs, state_levels)
sensitivity_data <- build_transitions(merged_sf, sensitivity_pairs, state_levels)
if (any(main_data$period == "2020-2022")) {
    stop("Main analysis must not contain the 2020-2022 transition.")
}
if (!all(sensitivity_data$period == "2020-2022")) {
    stop("Sensitivity analysis must contain only the 2020-2022 transition.")
}
main_results <- run_analysis(main_data, name = "01_main_equal_5year_2010_2020", states = state_levels, B = n_permutations, 
    seed = random_seed, make_plots = make_plots, write_period_diagnostics = TRUE)
sensitivity_results <- run_analysis(sensitivity_data, name = "02_sensitivity_2020_2022", states = state_levels, B = n_permutations, 
    seed = random_seed + 1, make_plots = make_plots, write_period_diagnostics = FALSE)
transition_direction_summary <- function(data, analysis_name, states) {
    rank_map <- setNames(seq_along(states), states)
    from_rank <- unname(rank_map[as.character(data$from_state)])
    to_rank <- unname(rank_map[as.character(data$to_state)])
    data.frame(analysis = analysis_name, n_transitions = nrow(data), persistence_probability = mean(to_rank == from_rank), 
        upward_transition_probability = mean(to_rank > from_rank), downward_transition_probability = mean(to_rank < from_rank))
}
comparison_summary <- bind_rows(transition_direction_summary(main_data, "main_equal_5year_2010_2020", state_levels), transition_direction_summary(sensitivity_data, 
    "sensitivity_2020_2022", state_levels))
write.csv(comparison_summary, file.path(core_dir, "main_vs_sensitivity_summary.csv"), row.names = FALSE, fileEncoding = "UTF-8", 
    na = "")
ordinary_comparison <- full_join(matrix_long(main_results$ordinary$probabilities, "main_probability"), matrix_long(sensitivity_results$ordinary$probabilities, 
    "sensitivity_2020_2022_probability"), by = c("from_state", "to_state")) %>% mutate(probability_difference = sensitivity_2020_2022_probability - 
    main_probability)
write.csv(ordinary_comparison, file.path(core_dir, "main_vs_sensitivity_ordinary_comparison.csv"), row.names = FALSE, fileEncoding = "UTF-8", 
    na = "")
spatial_comparison <- full_join(main_results$long$probabilities %>% select(lag_state, from_state, to_state, main_probability = probability), 
    sensitivity_results$long$probabilities %>% select(lag_state, from_state, to_state, sensitivity_2020_2022_probability = probability), 
    by = c("lag_state", "from_state", "to_state")) %>% mutate(probability_difference = sensitivity_2020_2022_probability - 
    main_probability)
write.csv(spatial_comparison, file.path(core_dir, "main_vs_sensitivity_spatial_comparison.csv"), row.names = FALSE, fileEncoding = "UTF-8", 
    na = "")
validate_markov <- function(result, expected_n, analysis_name) {
    ordinary_count_n <- sum(result$ordinary$counts)
    if (ordinary_count_n != expected_n) {
        stop(analysis_name, ": transition counts (", ordinary_count_n, ") do not equal valid records (", expected_n, ").")
    }
    ordinary_row_sums <- rowSums(result$ordinary$probabilities, na.rm = FALSE)
    valid_rows <- result$ordinary$origin_n > 0
    if (!all(abs(unname(ordinary_row_sums[valid_rows]) - 1) < 1e-08)) {
        stop(analysis_name, ": ordinary probability rows do not sum to 1.")
    }
    for (lag_level in names(result$spatial)) {
        current <- result$spatial[[lag_level]]
        current_valid <- current$origin_n > 0
        current_sums <- rowSums(current$probabilities, na.rm = FALSE)
        if (any(current_valid) && !all(abs(unname(current_sums[current_valid]) - 1) < 1e-08)) {
            stop(analysis_name, ": spatial probability rows do not sum to 1 for lag state ", lag_level, ".")
        }
        if (any(!current_valid) && any(!is.na(current$probabilities[!current_valid, , drop = FALSE]))) {
            stop(analysis_name, ": empty spatial rows must remain NA for lag state ", lag_level, ".")
        }
    }
    invisible(TRUE)
}
validate_markov(main_results, nrow(main_data), "Main analysis")
validate_markov(sensitivity_results, nrow(sensitivity_data), "Sensitivity analysis")
state_cols <- paste0("state_", years_all)
if (anyNA(st_drop_geometry(merged_sf)[, state_cols])) {
    stop("At least one county-year observation was not assigned to a state.")
}
validation_report <- data.frame(check = c("pooled_fixed_thresholds_used", "all_county_years_have_one_state", "main_transition_count_matches", 
    "sensitivity_transition_count_matches", "main_excludes_2020_2022", "sensitivity_contains_only_2020_2022", "queen_weights_unchanged"), 
    passed = c(TRUE, TRUE, sum(main_results$ordinary$counts) == nrow(main_data), sum(sensitivity_results$ordinary$counts) == 
        nrow(sensitivity_data), !any(main_data$period == "2020-2022"), all(sensitivity_data$period == "2020-2022"), TRUE))
write.csv(validation_report, file.path(repro_dir, "automatic_validation_report.csv"), row.names = FALSE, fileEncoding = "UTF-8")
st_write(merged_sf, file.path(repro_dir, "SMC_states_and_spatial_lags.gpkg"), delete_dsn = TRUE, quiet = TRUE)
writeLines(capture.output(sessionInfo()), file.path(repro_dir, "R_sessionInfo.txt"))
write.csv(data.frame(item = c("threshold_basis", "threshold_probabilities", "main_transitions", "sensitivity_transition", 
    "spatial_weights", "spatial_lag", "number_of_counties", "main_n", "sensitivity_n", "permutations"), value = c("All county-year HSQ observations in 2010, 2015, 2020, and 2022", 
    "0.20, 0.40, 0.60, 0.80", "2010-2015 and 2015-2020; two equal five-year periods", "2020-2022 only", "Queen contiguity; row-standardised W", 
    "Weighted mean of neighbouring continuous HSQ at origin year", nrow(merged_sf), nrow(main_data), nrow(sensitivity_data), 
    n_permutations)), file.path(repro_dir, "analysis_settings.csv"), row.names = FALSE, fileEncoding = "UTF-8")
output_index_path <- file.path(output_dir, "OUTPUT_INDEX.txt")
relative_output_files <- sort(unique(c("OUTPUT_INDEX.txt", list.files(output_dir, recursive = TRUE, all.files = FALSE))))
writeLines(c("Spatial Markov chain output index", paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), paste0("Output directory: ",
    output_dir), "", "Directory guide:", "01_core_results: formatted tables, comparisons, tests, and heatmaps.", "02_diagnostics: transition records, counts, probabilities, and period diagnostics.",
    "03_reproducibility: validation, settings, R environment, and spatial data.", "", "Files:", paste0("- ", relative_output_files)),
    output_index_path, useBytes = TRUE)
cat("\n============================================================\n")
cat("Revised SMC analysis completed.\n")
cat("Output directory: ", output_dir, "\n", sep = "")
cat("Counties: ", nrow(merged_sf), "\n", sep = "")
cat("Main transitions: ", nrow(main_data), " = counties x two equal five-year periods\n", sep = "")
cat("Sensitivity transitions: ", nrow(sensitivity_data), " = counties x 2020-2022 only\n", sep = "")
cat("Fixed thresholds: ", paste(signif(fixed_breaks, 8), collapse = ", "), "\n", sep = "")
cat("Main permutation p-value: ", signif(main_results$permutation$p_value, 6), "\n", sep = "")
cat("Sensitivity permutation p-value: ", signif(sensitivity_results$permutation$p_value, 6), "\n", sep = "")
cat("============================================================\n")
