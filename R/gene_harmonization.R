gene_id_column <- function(df, source, id_type) {
  df <- standardize_names(df)

  candidates <- switch(
    id_type,
    ensembl = c(
      "ensembl_gene_id",
      "ensembl_id",
      "ensembl",
      "gene_id",
      "gene",
      "genes",
      "id"
    ),
    entrez = c(
      "entrezid",
      "entrez_id",
      "entrez_gene_id",
      "gene_id",
      "gene",
      "genes",
      "id"
    ),
    symbol = c(
      "hgnc_symbol",
      "gene_symbol",
      "genes_symbol",
      "gene_symbols",
      "symbol",
      "symbols",
      "gene",
      "genes"
    ),
    alias = c(
      "alias",
      "gene_alias",
      "previous_symbol",
      "gene_symbol",
      "symbol",
      "gene",
      "genes"
    ),
    stop("Unsupported ID type: ", id_type)
  )

  # BMDExpress3 may label an ENSG identifier column "Probe ID".
  # Do not assume arbitrary probe IDs are Ensembl, Entrez, or symbols.
  if (source == "BMDExpress3" && id_type == "ensembl") {
    candidates <- c(candidates, "probe_id", "probeid")
  }

  found <- intersect(candidates, names(df))

  if (length(found) == 0) {
    stop(
      source,
      ": no column recognized for ID type '",
      id_type,
      "'. ",
      "First 20 columns: ",
      paste(head(names(df), 20), collapse = ", ")
    )
  }

  found[[1]]
}

clean_gene_id <- function(x, id_type) {
  x <- stringr::str_trim(as.character(x))

  if (id_type == "ensembl") {
    # ENSG00000141510.18 -> ENSG00000141510
    x <- sub("\\.[0-9]+$", "", x)
  }

  if (id_type %in% c("ensembl", "symbol", "alias")) {
    x <- toupper(x)
  }

  x
}

valid_gene_id <- function(x, id_type) {
  valid <- !is.na(x) & x != ""

  if (id_type == "ensembl") {
    valid <- valid & grepl("^ENSG[0-9]+$", x)
  } else if (id_type == "entrez") {
    valid <- valid & grepl("^[0-9]+$", x)
  }

  valid
}

orgdb_keytype <- function(id_type) {
  switch(
    id_type,
    ensembl = "ENSEMBL",
    entrez = "ENTREZID",
    alias = "ALIAS",
    stop("No database lookup is needed for ID type: ", id_type)
  )
}

make_gene_mapping <- function(ids, id_type) {
  if (id_type == "symbol") {
    return(tibble::tibble(
      input_id = character(),
      gene_symbol = character()
    ))
  }

  if (
    !requireNamespace("AnnotationDbi", quietly = TRUE) ||
      !requireNamespace("org.Hs.eg.db", quietly = TRUE)
  ) {
    stop(
      "Install Bioconductor packages 'AnnotationDbi' and ",
      "'org.Hs.eg.db' for offline human gene-ID conversion."
    )
  }

  ids <- unique(clean_gene_id(ids, id_type))
  ids <- ids[valid_gene_id(ids, id_type)]

  if (length(ids) == 0) {
    return(tibble::tibble(
      input_id = character(),
      gene_symbol = character()
    ))
  }

  keytype <- orgdb_keytype(id_type)
  db <- org.Hs.eg.db::org.Hs.eg.db
  batches <- split(ids, ceiling(seq_along(ids) / 500))

  purrr::map_dfr(batches, function(batch) {
    suppressMessages(
      AnnotationDbi::select(
        db,
        keys = batch,
        columns = "SYMBOL",
        keytype = keytype
      )
    ) |>
      tibble::as_tibble() |>
      dplyr::transmute(
        input_id = as.character(.data[[keytype]]),
        gene_symbol = as.character(.data[["SYMBOL"]])
      )
  }) |>
    dplyr::filter(
      !is.na(input_id),
      !is.na(gene_symbol),
      gene_symbol != ""
    ) |>
    dplyr::distinct()
}

harmonize_one_table <- function(df, source, chemical_key, id_type, mapping) {
  df <- standardize_names(df)
  id_col <- gene_id_column(df, source, id_type)

  original <- stringr::str_trim(as.character(df[[id_col]]))
  clean_id <- clean_gene_id(original, id_type)
  valid <- valid_gene_id(clean_id, id_type)

  # ERCC spike-ins are controls, not human Ensembl genes.
  is_ercc <- if (id_type == "ensembl") {
    !is.na(clean_id) & grepl("^ERCC-[0-9]+$", clean_id)
  } else {
    rep(FALSE, length(clean_id))
  }

  unexpected <- !is.na(clean_id) & clean_id != "" & !valid & !is_ercc

  if (any(unexpected)) {
    stop(
      source,
      " table '",
      chemical_key,
      "': column '",
      id_col,
      "' contains values incompatible with ID type '",
      id_type,
      "'. Examples: ",
      paste(head(unique(original[unexpected]), 5), collapse = ", ")
    )
  }

  gene_symbol <- rep(NA_character_, length(clean_id))
  status <- rep("unmapped", length(clean_id))
  status[is_ercc] <- "excluded_ercc_spike_in"

  if (id_type == "symbol") {
    gene_symbol[valid] <- clean_id[valid]
    status[valid] <- "provided_symbol"
  } else {
    # 'mapping' is an explicit argument to this function.
    if (
      is.null(mapping) ||
        !all(c("input_id", "gene_symbol") %in% names(mapping))
    ) {
      stop(
        "No valid mapping table was supplied for ID type '",
        id_type,
        "'."
      )
    }

    mapping <- mapping |>
      dplyr::transmute(
        input_id = as.character(input_id),
        gene_symbol = normalize_gene_symbol(gene_symbol)
      ) |>
      dplyr::filter(
        !is.na(input_id),
        !is.na(gene_symbol),
        gene_symbol != ""
      ) |>
      dplyr::distinct()

    symbol_counts <- mapping |>
      dplyr::count(input_id, name = "n_symbols")

    unique_mapping <- mapping |>
      dplyr::inner_join(
        dplyr::filter(symbol_counts, n_symbols == 1),
        by = "input_id"
      )

    gene_symbol <- unique_mapping$gene_symbol[
      match(clean_id, unique_mapping$input_id)
    ]

    status[valid & !is.na(gene_symbol)] <- "mapped"

    ambiguous_ids <- symbol_counts$input_id[
      symbol_counts$n_symbols > 1
    ]
    status[valid & clean_id %in% ambiguous_ids] <-
      "ambiguous_mapping"

    # Do not silently collapse different input IDs to one symbol.
    collisions <- tibble::tibble(
      input_id = clean_id,
      gene_symbol = gene_symbol
    ) |>
      dplyr::filter(!is.na(gene_symbol)) |>
      dplyr::group_by(gene_symbol) |>
      dplyr::filter(dplyr::n_distinct(input_id) > 1) |>
      dplyr::pull(gene_symbol) |>
      unique()

    status[
      !is.na(gene_symbol) & gene_symbol %in% collisions
    ] <- "symbol_collision"
  }

  report <- tibble::tibble(
    source = source,
    chemical_key = chemical_key,
    input_column = id_col,
    input_id_type = id_type,
    original_gene_id = original,
    cleaned_gene_id = clean_id,
    gene_symbol = gene_symbol,
    mapping_status = status
  )

  usable <- status %in% c("mapped", "provided_symbol")

  df$original_gene_id <- original
  df$gene <- gene_symbol

  list(
    table = df[usable, , drop = FALSE],
    report = report
  )
}

harmonize_source_tables <- function(upload, source, id_type, mapping) {
  if (is.null(upload)) {
    return(list(tables = list(), report = tibble::tibble()))
  }

  converted <- list()

  for (chemical_key in names(upload$tables)) {
    converted[[chemical_key]] <- tryCatch(
      harmonize_one_table(
        df = upload$tables[[chemical_key]],
        source = source,
        chemical_key = chemical_key,
        id_type = id_type,
        mapping = mapping
      ),
      error = function(e) {
        stop(
          "Failed to harmonize ",
          source,
          " table '",
          chemical_key,
          "': ",
          conditionMessage(e),
          call. = FALSE
        )
      }
    )
  }

  list(
    tables = lapply(converted, `[[`, "table"),
    report = dplyr::bind_rows(
      lapply(converted, `[[`, "report")
    )
  )
}