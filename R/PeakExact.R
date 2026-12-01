#' Read and validate an MS experiment
#'
#' Import LC-MS/MS data files into an MsExperiment object and perform
#' basic validation of the input files, sample metadata, ionization
#' mode, and spectral centroiding status.
#'
#' @param files A character vector containing the paths to MS data files.
#'     Each file should correspond to one sample.
#' @param sample_data A data.frame or S4Vectors::DataFrame containing
#'     sample metadata. Each row must correspond to one file in
#'     `files`, in the same order.
#' @param ... Additional arguments passed to
#'     MsExperiment::readMsExperiment().
#'
#' @return An object of class `MsExperiment`.
#'
#' @details
#' This function performs the following checks:
#' \itemize{
#'     \item Input file paths are valid and accessible.
#'     \item Sample metadata is valid and has the correct number of rows.
#'     \item Positive and negative ionization modes are not mixed.
#'     \item Profile-mode spectra are not present.
#' }
#'
#'     Spectra with missing polarity or centroiding information are
#'     not rejected by this function.
#'
#' @examples
#' \dontrun{
#' mse <- readMsExperimentData(
#'     files = files,
#'     sample_data = pd
#' )
#' }
#'
#' @export
readMsExperimentData <- function(files, sample_data, ...) {
    ## Check input files
    if (!is.character(files)) {
        stop(
            "'files' must be a character vector.",
            call. = FALSE
        )
    }

    if (length(files) == 0L) {
        stop(
            "'files' must contain at least one file path.",
            call. = FALSE
        )
    }

    if (anyNA(files) || any(!nzchar(files))) {
        stop(
            "'files' must not contain NA or empty paths.",
            call. = FALSE
        )
    }

    if (any(!file.exists(files))) {
        missing_files <- files[!file.exists(files)]

        stop(
            "The following files do not exist: ",
            paste(missing_files, collapse = ", "),
            call. = FALSE
        )
    }

    if (any(dir.exists(files))) {
        stop(
            "'files' must contain file paths, not directories.",
            call. = FALSE
        )
    }

    if (any(file.access(files, mode = 4L) != 0L)) {
        stop(
            "Some files are not readable.",
            call. = FALSE
        )
    }

    files <- normalizePath(
        files,
        winslash = "/",
        mustWork = TRUE
    )

    if (anyDuplicated(files)) {
        stop(
            "'files' must not contain duplicated file paths.",
            call. = FALSE
        )
    }

    ## Check sample metadata
    valid_sample_data <- is.data.frame(sample_data) ||
        methods::is(sample_data, "DataFrame")

    if (!valid_sample_data) {
        stop(
            "'sample_data' must be a data.frame or S4Vectors::DataFrame.",
            call. = FALSE
        )
    }

    if (nrow(sample_data) == 0L) {
        stop(
            "'sample_data' must contain at least one sample.",
            call. = FALSE
        )
    }

    if (nrow(sample_data) != length(files)) {
        stop(
            "The number of rows in 'sample_data' must equal ",
            "the number of files in 'files'.",
            call. = FALSE
        )
    }

    ## Import MS data
    mse <- MsExperiment::readMsExperiment(
        spectraFiles = files,
        sampleData = sample_data,
        ...
    )

    ## Check spectral properties
    sp <- MsExperiment::spectra(mse)

    ## Check ionization mode
    pol <- unique(
        stats::na.omit(
            Spectra::polarity(sp)
        )
    )

    if (length(pol) > 1L) {
        stop(
            "Detected mixed positive and negative ionization modes. ",
            "Please process positive and negative ionization data ",
            "separately.",
            call. = FALSE
        )
    }

    ## Check centroiding status
    cent <- unique(
        stats::na.omit(
            Spectra::centroided(sp)
        )
    )

    if (any(cent %in% FALSE)) {
        stop(
            "Detected profile-mode spectra. ",
            "Please centroid the mzML files before processing.",
            call. = FALSE
        )
    }

    mse
}
