get_script_dir <- function() {
    args <- commandArgs(trailingOnly = FALSE)
    file_arg <- grep("^--file=", args, value = TRUE)
    if (length(file_arg) > 0) {
        return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE)))
    }
    normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}
project_dir <- normalizePath(file.path(get_script_dir(), ".."), winslash = "/", mustWork = TRUE)
input_override <- trimws(Sys.getenv("OPGD_INPUT_FILE", ""))
input_file <- if (nzchar(input_override)) {
    normalizePath(input_override, winslash = "/", mustWork = TRUE)
} else {
    file.path(project_dir, "data", "opgd_2022_example.csv")
}
output_override <- trimws(Sys.getenv("OPGD_OUTPUT_DIR", ""))
output_dir <- if (nzchar(output_override)) {
    normalizePath(output_override, winslash = "/", mustWork = FALSE)
} else {
    file.path(project_dir, "results", "opgd")
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
if (!requireNamespace("GD", quietly = TRUE)) {
    stop("Missing R package: GD. Install it before running this script.")
}
data <- read.csv(input_file, fileEncoding = "UTF-8", check.names = FALSE, stringsAsFactors = FALSE)
required_columns <- c("HSQ", "Reta", "Tran", "PM2.5")
missing_columns <- setdiff(required_columns, names(data))
if (length(missing_columns) > 0) {
    stop("Input data are missing columns: ", paste(missing_columns, collapse = ", "), call. = FALSE)
}
discmethod <- c("equal", "natural", "quantile")
discitv <- 3:5
datagdm <- GD::gdm(HSQ ~ Reta + Tran + PM2.5, continuous_variable = c("Reta", "Tran", "PM2.5"), data = data, discmethod = discmethod, 
    discitv = discitv)
capture.output({
    print(datagdm)
    print(datagdm$Discretization)
    print(datagdm$Factor.detector)
    print(datagdm$Interaction.detector)
    print(datagdm$Ecological.detector)
}, file = file.path(output_dir, "opgd_results.txt"))
saveRDS(datagdm, file.path(output_dir, "opgd_model.rds"))
png(file.path(output_dir, "factor_detector.png"), width = 2400, height = 1800, res = 300)
plot(datagdm$Factor.detector, sig = FALSE)
dev.off()
png(file.path(output_dir, "interaction_detector.png"), width = 2400, height = 1800, res = 300)
plot(datagdm$Interaction.detector)
dev.off()
png(file.path(output_dir, "ecological_detector.png"), width = 2400, height = 1800, res = 300)
plot(datagdm$Ecological.detector)
dev.off()
