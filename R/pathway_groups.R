group_pathway_terms <- function(pathways, memberships, namespace, ontology, direction,
                                provenance, threshold = 0.25) {
  ids <- sort(unique(as.character(pathways)))
  ids <- ids[!is.na(ids) & nzchar(ids)]
  scope <- paste(namespace, ontology, direction, sep = ":")
  result <- tibble::tibble(
    id = ids,
    pathway_group_id = paste(scope, ids, sep = "::"),
    pathway_group_label = paste("Ungrouped", ids),
    pathway_group_status = "reference unavailable",
    pathway_group_reference = provenance
  )
  if (!length(ids) || is.null(memberships) || !nrow(memberships)) return(result)
  memberships <- unique(memberships[, c("id", "gene"), drop = FALSE])
  memberships <- memberships[!is.na(memberships$id) & !is.na(memberships$gene) &
                               nzchar(memberships$gene), , drop = FALSE]
  sets <- split(as.character(memberships$gene), as.character(memberships$id))
  eligible <- ids[ids %in% names(sets) & lengths(sets[ids]) > 0]
  if (!length(eligible)) return(result)
  sim <- matrix(1, length(eligible), length(eligible))
  if (length(eligible) > 1L) {
    for (i in seq_along(eligible)) for (j in seq_len(i)) {
      a <- sets[[eligible[[i]]]]
      b <- sets[[eligible[[j]]]]
      sim[i, j] <- sim[j, i] <- length(intersect(a, b)) / length(union(a, b))
    }
    clusters <- stats::cutree(stats::hclust(stats::as.dist(1 - sim),
                                             method = "complete"), h = 1 - threshold)
  } else {
    clusters <- 1L
  }
  for (cluster in unique(clusters)) {
    group_ids <- eligible[clusters == cluster]
    idx <- match(group_ids, result$id)
    result$pathway_group_id[idx] <- paste(scope, paste(group_ids, collapse = "+"), sep = "::")
    result$pathway_group_label[idx] <- paste0("Group ", group_ids[[1]], " (", length(group_ids), " terms)")
    result$pathway_group_status[idx] <- "full reference"
  }
  result
}

annotate_pathway_groups <- function(pathway_table, namespace, ontology, direction) {
  if (!nrow(pathway_table)) return(pathway_table)
  ids <- unique(as.character(pathway_table$id))
  provenance <- paste0(namespace, " full reference unavailable")
  memberships <- NULL
  if (identical(namespace, "GO")) {
    reference <- tryCatch({
      provenance <- paste0("human GOALL; org.Hs.eg.db ", utils::packageVersion("org.Hs.eg.db"),
                           "; GO.db ", utils::packageVersion("GO.db"))
      valid <- intersect(ids, AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db, keytype = "GOALL"))
      if (!length(valid)) {
        data.frame(id = character(), gene = character(), ontology = character())
      } else {
        x <- suppressMessages(AnnotationDbi::select(
          org.Hs.eg.db::org.Hs.eg.db, keys = valid, keytype = "GOALL",
          columns = c("ENTREZID", "ONTOLOGYALL")
        ))
        data.frame(id = x$GOALL, gene = x$ENTREZID, ontology = x$ONTOLOGYALL)
      }
    }, error = function(e) {
      warning("Full GO reference lookup failed: ", conditionMessage(e))
      NULL
    })
    if (!is.null(reference)) {
      ontologies <- if (identical(ontology, "ALL")) c("BP", "MF", "CC") else ontology
      groups <- lapply(ontologies, function(ont) {
        part <- reference[!is.na(reference$ontology) & reference$ontology == ont, , drop = FALSE]
        group_pathway_terms(unique(part$id), part, namespace, ont, direction, provenance)
      })
      groups <- dplyr::bind_rows(groups)
      missing_ids <- setdiff(ids, groups$id)
      groups <- dplyr::bind_rows(groups, group_pathway_terms(
        missing_ids, NULL, namespace, ontology, direction, provenance
      ))
    }
  }
  if (!exists("groups", inherits = FALSE)) {
    groups <- group_pathway_terms(ids, memberships, namespace, ontology, direction, provenance)
  }
  if (any(groups$pathway_group_status != "full reference")) {
    warning("Full reference memberships unavailable for some pathways; these remain distinct and ungrouped.")
  }
  dplyr::left_join(pathway_table, groups, by = "id")
}

group_comparative_pathways <- function(data) {
  if (is.null(data) || !nrow(data)) return(data)
  scope_columns <- c("pathway_namespace", "pathway_ontology", "pathway_direction")
  for (column in scope_columns) {
    if (!column %in% names(data)) data[[column]] <- ""
    data[[column]] <- as.character(data[[column]])
    data[[column]][is.na(data[[column]])] <- ""
  }
  scopes <- unique(data[, scope_columns, drop = FALSE])
  groups <- lapply(seq_len(nrow(scopes)), function(i) {
    scope <- scopes[i, , drop = FALSE]
    matches <- rep(TRUE, nrow(data))
    for (column in scope_columns) matches <- matches & data[[column]] == scope[[column]]
    terms <- tibble::tibble(id = sort(unique(as.character(data$pathway_id[matches]))))
    namespace <- scope$pathway_namespace[[1]]
    ontology <- scope$pathway_ontology[[1]]
    direction <- scope$pathway_direction[[1]]
    if (identical(namespace, "GO") && ontology %in% c("BP", "MF", "CC", "ALL")) {
      annotated <- annotate_pathway_groups(terms, namespace, ontology, direction)
    } else {
      annotated <- group_pathway_terms(terms$id, NULL, namespace, ontology, direction,
                                        "Full reference unavailable")
    }
    annotated |>
      dplyr::transmute(
        pathway_namespace = namespace, pathway_ontology = ontology,
        pathway_direction = direction, pathway_id = id,
        comparison_group_id = pathway_group_id,
        comparison_group_label = paste0(
          ifelse(nzchar(namespace), namespace, "Unknown source"), " / ",
          ifelse(nzchar(ontology), ontology, "unspecified ontology"), " / ",
          ifelse(nzchar(direction), direction, "unspecified direction"), ": ",
          pathway_group_label,
          ifelse(pathway_group_status == "full reference", "", " - reference unavailable")
        ),
        comparison_group_status = pathway_group_status,
        comparison_group_reference = pathway_group_reference
      )
  })
  dplyr::left_join(data, dplyr::bind_rows(groups),
                   by = c(scope_columns, "pathway_id"))
}
