# R/experimental_evidence/evidence_registry.R

empty_evidence_registry <- function() {
  list()
}

append_evidence_registry <- function(
  registry,
  evidence,
  parser_status,
  import_manifest,
  chemical_key,
  source_key
) {
  if (is.null(registry[[chemical_key]])) {
    registry[[chemical_key]] <- list()
  }

  existing <- registry[[chemical_key]][[source_key]]

  if (is.null(existing)) {
    registry[[chemical_key]][[source_key]] <- list(
      evidence = as_evidence_table(evidence),
      parser_status = parser_status,
      import_manifest = import_manifest
    )
  } else {
    registry[[chemical_key]][[source_key]] <- list(
      evidence = dplyr::bind_rows(
        existing$evidence,
        as_evidence_table(evidence)
      ) |>
        deduplicate_within_source() |>
        flag_possible_cross_source_duplicates(),
      parser_status = dplyr::bind_rows(
        existing$parser_status,
        parser_status
      ),
      import_manifest = dplyr::bind_rows(
        existing$import_manifest,
        import_manifest
      )
    )
  }

  registry
}

collect_registry_evidence <- function(
  registry,
  chemical_key = NULL
) {
  if (is.null(registry) || length(registry) == 0) {
    return(empty_evidence_table())
  }

  if (!is.null(chemical_key)) {
    registry <- registry[chemical_key]
  }

  purrr::imap_dfr(
    registry,
    function(source_list, key) {
      if (is.null(source_list) || length(source_list) == 0) {
        return(empty_evidence_table())
      }

      purrr::map_dfr(
        source_list,
        function(x) x$evidence
      )
    }
  ) |>
    as_evidence_table()
}

evidence_registry_manifest <- function(registry) {
  if (is.null(registry) || length(registry) == 0) {
    return(tibble::tibble())
  }

  purrr::imap_dfr(
    registry,
    function(source_list, chemical_key) {
      purrr::imap_dfr(
        source_list,
        function(entry, source_key) {
          entry$import_manifest |>
            dplyr::mutate(
              chemical_key = chemical_key,
              source_key = source_key,
              .before = 1
            )
        }
      )
    }
  )
}