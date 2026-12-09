PROJECT_STATE_FIELDS <- c(
  "deg_input", "bmd_input", "ctd_input", "harmonized_inputs", "gene_mapping_report",
  "identity_matches", "chemical_manifest", "selected_chemical_keys", "chemical_results",
  "run_status", "run_log", "run_id", "comparative_results", "comparative_log"
)

encode_project_value <- function(x) {
  if (is.null(x)) return(list(type = "null"))
  if (methods::is(x, "enrichResult")) {
    slots <- lapply(methods::slotNames(x), function(name) encode_project_value(methods::slot(x, name)))
    names(slots) <- methods::slotNames(x)
    return(list(type = "enrichResult", value = slots))
  }
  if (is.data.frame(x)) {
    return(list(type = "data.frame", value = lapply(x, encode_project_value), rows = nrow(x)))
  }
  if (isS4(x) || is.environment(x) || is.function(x)) stop("Unsupported live object in project.")
  if (is.matrix(x)) return(list(type = "matrix", value = encode_project_value(as.vector(x)),
                               dims = dim(x), dimnames = encode_project_value(dimnames(x))))
  if (inherits(x, "POSIXt")) return(list(type = "time", value = encode_project_value(as.numeric(x))))
  if (inherits(x, "Date")) return(list(type = "date", value = encode_project_value(as.numeric(x))))
  if (is.factor(x)) x <- as.character(x)
  if (is.list(x)) return(list(type = "list", value = lapply(x, encode_project_value), names = names(x)))
  if (!typeof(x) %in% c("character", "double", "integer", "logical")) stop("Unsupported project value.")
  # Atomic vectors are written as JSON arrays in one vectorized pass; doubles are
  # stored as 17-significant-digit strings so values (including NaN/Inf) round-trip exactly.
  value <- if (typeof(x) == "double") {
    text <- sprintf("%.17g", x)
    text[is.na(x) & !is.nan(x)] <- NA_character_
    text
  } else as.vector(x)
  list(type = typeof(x), value = value, names = names(x))
}

decode_project_value <- function(x, depth = 0L) {
  if (depth > 60L || !is.list(x) || !is.character(x$type) || length(x$type) != 1L) {
    stop("Invalid project data structure.")
  }
  decode <- function(value) decode_project_value(value, depth + 1L)
  type <- x$type
  if (type == "null") return(NULL)
  if (type %in% c("character", "double", "integer", "logical")) {
    cast <- switch(type, character = as.character, double = as.numeric,
                   integer = as.integer, logical = as.logical)
    value <- x$value
    if (is.list(value)) {
      value[lengths(value) == 0L] <- NA
      value <- unlist(value, use.names = FALSE)
    }
    value <- cast(value)
    if (!is.null(x$names)) names(value) <- as.character(unlist(x$names))
    return(value)
  }
  if (type == "list") {
    value <- lapply(x$value, decode)
    if (!is.null(x$names)) names(value) <- unlist(x$names)
    return(value)
  }
  if (type == "data.frame") {
    value <- lapply(x$value, decode)
    if (length(unique(lengths(value))) > 1L) stop("Invalid project table.")
    return(tibble::as_tibble(value))
  }
  if (type == "matrix") {
    dims <- as.integer(unlist(x$dims))
    value <- decode(x$value)
    if (length(dims) != 2L || anyNA(dims) || any(dims < 0) || prod(dims) != length(value)) {
      stop("Invalid project matrix.")
    }
    return(matrix(value, nrow = dims[1], ncol = dims[2], dimnames = decode(x$dimnames)))
  }
  if (type == "time") return(as.POSIXct(decode(x$value), origin = "1970-01-01", tz = "UTC"))
  if (type == "date") return(as.Date(decode(x$value), origin = "1970-01-01"))
  if (type == "enrichResult") {
    if (!requireNamespace("DOSE", quietly = TRUE)) stop("DOSE is required to restore pathway objects.")
    object <- methods::new("enrichResult")
    if (!setequal(names(x$value), methods::slotNames(object))) stop("Incompatible pathway object slots.")
    for (name in names(x$value)) methods::slot(object, name) <- decode(x$value[[name]])
    methods::validObject(object)
    return(object)
  }
  stop("Unsupported project object type: ", type)
}

write_analysis_project <- function(state, settings, path, app_version, progress = function(stage) NULL) {
  progress("Encoding project data")
  payload <- list(format = "chemical-target-FindR-project", version = 1L,
                  app_version = app_version, r_version = as.character(getRversion()),
                  packages = vapply(c("shiny", "ggplot2", "clusterProfiler", "org.Hs.eg.db"),
                                    function(p) as.character(utils::packageVersion(p)), character(1)),
                  state = encode_project_value(state), settings = encode_project_value(settings))
  progress("Serializing project JSON")
  json <- jsonlite::toJSON(payload, auto_unbox = TRUE, na = "null", null = "null", digits = NA)
  if (!jsonlite::validate(json)) stop("Project serialization produced incomplete JSON; the project was not saved.")
  bytes <- charToRaw(unclass(json))
  rm(json, payload)
  progress("Compressing project file")
  connection <- gzfile(path, open = "wb")
  on.exit(close(connection), add = TRUE)
  writeBin(bytes, connection)
  close(connection)
  on.exit(NULL, add = FALSE)
  if (file.info(path)$size > 200 * 1024^2) {
    stop("Project exceeds the 200 MB load limit; the download was not completed.")
  }
  progress("Verifying saved file")
  connection <- gzfile(path, open = "rb")
  on.exit(close(connection), add = TRUE)
  withCallingHandlers({
    position <- 1
    while (position <= length(bytes)) {
      count <- min(1024L * 1024L, length(bytes) - position + 1)
      actual <- readBin(connection, "raw", n = count)
      if (!identical(actual, bytes[seq.int(position, length.out = count)])) {
        stop("Saved project verification failed; the download was not completed.")
      }
      position <- position + count
    }
    if (length(readBin(connection, "raw", n = 1L))) {
      stop("Saved project verification failed; the download was not completed.")
    }
  }, warning = function(w) {
    stop("Saved project verification failed; the download was not completed.")
  })
  invisible(path)
}

read_analysis_project <- function(path, progress = function(stage) NULL) {
  if (!file.exists(path) || file.info(path)$size > 200 * 1024^2) stop("Project is missing or exceeds 200 MB.")
  # file() reads gzip-compressed and older uncompressed projects alike.
  progress("Reading project file")
  x <- tryCatch(
    jsonlite::fromJSON(file(path), simplifyVector = TRUE, simplifyDataFrame = FALSE,
                       simplifyMatrix = FALSE),
    error = function(e) stop("Project file is incomplete or corrupt, or is not valid project JSON. ",
                             "Choose a complete project file or save it again; your current analysis was not replaced.",
                             call. = FALSE))
  if (!identical(x$format, "chemical-target-FindR-project") || !identical(x$version, 1L)) {
    stop("Invalid or incompatible project format/version.")
  }
  progress("Decoding and validating project")
  state <- decode_project_value(x$state)
  settings <- decode_project_value(x$settings)
  if (!is.list(state) || !setequal(names(state), PROJECT_STATE_FIELDS) || !is.list(settings) ||
      !is.list(state$chemical_results) || !is.list(state$comparative_results)) stop("Invalid project state.")
  validate_workbook_alignment(state$deg_input, state$bmd_input, state$ctd_input)
  if (!is.data.frame(state$chemical_manifest) || !is.data.frame(state$run_status) ||
      !all(c("chemical_key", "status", "message") %in% names(state$run_status))) {
    stop("Invalid project manifest or stage status.")
  }
  settings <- project_settings(settings)
  for (key in names(state$chemical_results)) {
    result <- state$chemical_results[[key]]
    if (!is.list(result) || !identical(result$chemical_key, key)) stop("Invalid chemical result.")
    if (!is.data.frame(result$scored_targets) || !is.data.frame(result$pathway_table)) {
      stop("Invalid chemical result tables.")
    }
    if (result$overall_status %in% c("queued", "in_progress", "running")) {
      result$overall_status <- "completed_with_warning"
      result$warnings <- unique(c(result$warnings, "Saved project had incomplete stages; rerun them."))
    }
    state$chemical_results[[key]] <- result
  }
  if (nrow(state$run_status)) {
    interrupted <- state$run_status$status %in% c("running", "queued")
    state$run_status$status[interrupted] <- "failed"
    state$run_status$message[interrupted] <- "Interrupted project stage; rerun this stage."
  }
  if (!(is.list(x$packages) || is.character(x$packages)) || !is.character(x$app_version)) {
    stop("Invalid project version metadata.")
  }
  list(state = state, settings = settings, packages = as.list(x$packages), app_version = x$app_version)
}

project_settings <- function(values) {
  keep <- !grepl("(^\\.|file$|upload|^run_|^build_|^replot_|^extract_|^score_targets|^download|^load_project|^save_project|^harmonize_|^lookup_|^confirm_|^cancel)", names(values))
  values <- values[keep]
  values[vapply(values, function(x) is.atomic(x) && !inherits(x, "shinyActionButtonValue"), logical(1))]
}
