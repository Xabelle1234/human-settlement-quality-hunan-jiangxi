cran_repo <- trimws(Sys.getenv("CRAN_REPO", "https://cloud.r-project.org"))
if (!nzchar(cran_repo)) {
    cran_repo <- "https://cloud.r-project.org"
}
options(repos = c(CRAN = cran_repo))
required_packages <- c("gbm", "ggplot2", "writexl", "sf", "spdep", "dplyr", "tidyr", "GD")
installed_packages <- rownames(installed.packages())
missing_packages <- setdiff(required_packages, installed_packages)
cat("R version: ", R.version.string, "\n", sep = "")
cat("CRAN repository: ", getOption("repos")[["CRAN"]], "\n", sep = "")
if (length(missing_packages) == 0L) {
    cat("All required packages are already installed.\n")
} else {
    cat("Installing missing packages: ", paste(missing_packages, collapse = ", "), "\n", sep = "")
    install.packages(missing_packages, dependencies = c("Depends", "Imports", "LinkingTo"))
}
unavailable_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(unavailable_packages) > 0L) {
    stop("Dependency installation did not complete successfully for: ", paste(unavailable_packages, collapse = ", "), call. = FALSE)
}
package_versions <- vapply(required_packages, function(package_name) as.character(utils::packageVersion(package_name)), character(1))
cat("Dependency check completed successfully.\n")
cat(paste0(required_packages, " ", package_versions), sep = "\n")
cat("\n")
