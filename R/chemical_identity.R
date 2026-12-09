identity_key <- function(x) {
  tolower(trimws(gsub("\\s+", " ", as.character(x))))
}

pubchem_get_json <- function(path) {
  response <- httr::GET(
    paste0("https://pubchem.ncbi.nlm.nih.gov/rest/pug/", path),
    httr::timeout(15)
  )
  httr::stop_for_status(response)
  jsonlite::fromJSON(httr::content(response, as = "text", encoding = "UTF-8"),
                     simplifyVector = FALSE)
}

pubchem_cids <- function(name, request = pubchem_get_json) {
  path <- paste0("compound/name/", utils::URLencode(name, reserved = TRUE), "/cids/JSON")
  result <- request(path)
  ids <- unlist(result$IdentifierList$CID, use.names = FALSE)
  if (!length(ids)) stop("PubChem returned no compound identifiers.")
  unique(as.character(ids))
}

pubchem_identity <- function(name, request = pubchem_get_json) {
  ids <- pubchem_cids(name, request)
  if (length(ids) != 1L) {
    stop(structure(
      list(message = "PubChem returned multiple candidate compounds; identity is ambiguous.", call = NULL),
      class = c("pubchem_ambiguous", "error", "condition")
    ))
  }
  result <- request(paste0("compound/cid/", ids[[1]], "/synonyms/JSON"))
  entries <- result$InformationList$Information
  if (!length(entries)) stop("PubChem returned no synonym information.")
  synonyms <- unique(as.character(unlist(lapply(entries, function(x) x$Synonym), use.names = FALSE)))
  list(cid = ids[[1]], aliases = unique(c(name, ids[[1]], synonyms)))
}

resolve_ctd_identity <- function(records, chemical, identity = NULL, request = pubchem_get_json) {
  if (is.null(records) || !nrow(records)) {
    return(list(records = tibble::tibble(), unresolved = TRUE,
                warnings = "No uploaded CTD records are available."))
  }
  for (col in c("chemical_id", "cas")) {
    if (!col %in% names(records)) records[[col]] <- NA_character_
  }
  keys <- identity_key(records$chemical)
  exact <- keys == identity_key(chemical) |
    identity_key(records$chemical_id) == identity_key(chemical) |
    identity_key(records$cas) == identity_key(chemical)
  exact[is.na(exact)] <- FALSE
  warnings <- character()
  unresolved <- FALSE
  ids <- unique(identity_key(records$chemical_id[exact & !is.na(records$chemical_id) & nzchar(trimws(records$chemical_id))]))
  if (length(ids) > 1L) {
    ambiguous_exact <- exact
    exact[] <- FALSE
    unresolved <- TRUE
    warnings <- c(warnings, "Exact CTD name has conflicting chemical identifiers and was not matched.")
  } else ambiguous_exact <- rep(FALSE, nrow(records))
  matched <- exact
  provenance <- rep(NA_character_, nrow(records))
  provenance[exact] <- "exact chemical name"
  if (!is.null(identity)) {
    candidates <- unique(c(records$chemical, records$chemical_id, records$cas))
    candidates <- candidates[!is.na(candidates) & nzchar(trimws(candidates))]
    candidates <- candidates[identity_key(candidates) %in% identity_key(identity$aliases)]
    candidates <- candidates[identity_key(candidates) != identity_key(chemical)]
    for (candidate in candidates) {
      hit <- identity_key(records$chemical) == identity_key(candidate) |
        identity_key(records$chemical_id) == identity_key(candidate) |
        identity_key(records$cas) == identity_key(candidate)
      hit[is.na(hit)] <- FALSE
      hit[ambiguous_exact] <- FALSE
      if (!any(hit)) next
      candidate_ids <- tryCatch(pubchem_cids(candidate, request), error = function(e) e)
      if (inherits(candidate_ids, "error") || length(candidate_ids) != 1L ||
          candidate_ids[[1]] != identity$cid) {
        unresolved <- TRUE
        detail <- if (inherits(candidate_ids, "error")) paste0(" (", conditionMessage(candidate_ids), ")") else ""
        warnings <- c(warnings, paste0("Skipped unresolved or ambiguous CTD alias: ", candidate, detail))
        next
      }
      # Different CTD identifiers on an alias indicate conflicting records.
      alias_ids <- unique(identity_key(records$chemical_id[hit & !is.na(records$chemical_id) & nzchar(trimws(records$chemical_id))]))
      if (length(alias_ids) > 1L || (length(ids) && length(alias_ids) && !all(alias_ids %in% ids))) {
        unresolved <- TRUE
        warnings <- c(warnings, paste("Skipped CTD alias with conflicting identifiers:", candidate))
        next
      }
      if (!length(ids) && length(alias_ids)) {
        id_result <- tryCatch(pubchem_cids(alias_ids[[1]], request), error = function(e) e)
        if (inherits(id_result, "error") || length(id_result) != 1L || id_result[[1]] != identity$cid) {
          unresolved <- TRUE
          detail <- if (inherits(id_result, "error")) paste0(" (", conditionMessage(id_result), ")") else ""
          warnings <- c(warnings, paste0("Skipped alias with unresolved CTD identifier: ", candidate, detail))
          next
        }
      }
      matched[hit] <- TRUE
      provenance[hit & !exact] <- paste0("PubChem CID ", identity$cid, " via ", candidate)
    }
  }
  if (!any(matched)) {
    unresolved <- TRUE
    warnings <- c(warnings, "No uploaded CTD records matched the experimental chemical.")
  }
  records <- records[matched, , drop = FALSE]
  records$match_provenance <- provenance[matched]
  list(records = records, unresolved = unresolved, warnings = unique(warnings))
}
