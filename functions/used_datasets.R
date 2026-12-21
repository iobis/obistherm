#' Get the OBIS datasets used in obistherm
#'
#' @param input_folder path to the final (aggregated) obistherm dataset
#'
#' @return data.frame with columns `type` ("DOI" or "URL") and `identifier`,
#'   one row per unique OBIS source dataset
#'
#' @details
#' Unique `dataset_id` values are read from the final dataset and matched with
#' the OBIS API (single call to `robis::dataset()`). The DOI is used when
#' available, otherwise the dataset URL. The API does not return a DOI field,
#' so it is extracted from the citation.
#'
#' @examples
#' \dontrun{
#' get_used_datasets("results_final")
#' }
#'
get_used_datasets <- function(input_folder) {
    require(arrow)
    require(dplyr)

    cat("Reading dataset ids\n")
    dataset_ids <- open_dataset(input_folder) |>
        distinct(dataset_id) |>
        collect() |>
        pull(dataset_id)
    cat("Datasets used:", length(dataset_ids), "\n")

    obis_datasets <- robis::dataset() |>
        filter(id %in% dataset_ids)

    missing_ids <- setdiff(dataset_ids, obis_datasets$id)
    if (length(missing_ids) > 0) {
        warning(length(missing_ids), " dataset ids not found in the OBIS API:\n",
                paste(missing_ids, collapse = "\n"))
    }

    extract_doi <- function(citation) {
        pos <- regexpr("10\\.[0-9]{4,9}/[^[:space:]]+", citation)
        ok <- !is.na(pos) & pos > 0
        doi <- rep(NA_character_, length(citation))
        doi[ok] <- substring(citation[ok], pos[ok], pos[ok] + attr(pos, "match.length")[ok] - 1)
        sub("[.,;:]+$", "", doi)
    }

    related <- obis_datasets |>
        mutate(doi = extract_doi(citation)) |>
        transmute(
            type = ifelse(!is.na(doi), "DOI", "URL"),
            identifier = ifelse(!is.na(doi), doi, url)
        ) |>
        filter(!is.na(identifier)) |>
        distinct()

    cat("Related identifiers:", sum(related$type == "DOI"), "DOIs and",
        sum(related$type == "URL"), "URLs\n")

    related
}
