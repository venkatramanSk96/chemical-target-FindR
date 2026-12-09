# install_dependencies.R
# Dependencies for the BMDExpress3 + DESeq2 + drugfindR +
# clusterProfiler + CTD Shiny application
# Version: 1.0.0

options(
  repos = c(
    CRAN = "https://cloud.r-project.org"
  ),
  timeout = 600
)

# ============================================================
# Helper functions
# ============================================================

install_cran_if_missing <- function(packages) {
  missing <- packages[
    !vapply(
      packages,
      requireNamespace,
      logical(1),
      quietly = TRUE
    )
  ]

  if (length(missing) == 0) {
    message("All requested CRAN packages are already installed.")
    return(invisible(TRUE))
  }

  message(
    "Installing missing CRAN packages:\n  ",
    paste(missing, collapse = ", ")
  )

  install.packages(
    missing,
    dependencies = TRUE
  )

  invisible(TRUE)
}


install_bioc_if_missing <- function(packages) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages(
      "BiocManager",
      repos = "https://cloud.r-project.org"
    )
  }

  missing <- packages[
    !vapply(
      packages,
      requireNamespace,
      logical(1),
      quietly = TRUE
    )
  ]

  if (length(missing) == 0) {
    message("All requested Bioconductor packages are already installed.")
    return(invisible(TRUE))
  }

  message(
    "Installing missing Bioconductor packages:\n  ",
    paste(missing, collapse = ", ")
  )

  BiocManager::install(
    missing,
    ask = FALSE,
    update = FALSE
  )

  invisible(TRUE)
}


install_github_if_missing <- function(
  package,
  repository,
  force = FALSE
) {
  if (
    requireNamespace(package, quietly = TRUE) &&
      !isTRUE(force)
  ) {
    message(
      package,
      " is already installed; skipping GitHub installation."
    )

    return(invisible(TRUE))
  }

  if (!requireNamespace("remotes", quietly = TRUE)) {
    install.packages(
      "remotes",
      repos = "https://cloud.r-project.org"
    )
  }

  message(
    "Installing ",
    package,
    " from GitHub repository ",
    repository,
    " ..."
  )

  remotes::install_github(
    repository,
    dependencies = TRUE,
    upgrade = "never",
    force = force
  )

  invisible(TRUE)
}


check_packages <- function(packages) {
  status <- vapply(
    packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )

  versions <- vapply(
    packages,
    function(package) {
      if (requireNamespace(package, quietly = TRUE)) {
        as.character(utils::packageVersion(package))
      } else {
        NA_character_
      }
    },
    character(1)
  )

  data.frame(
    package = packages,
    installed = unname(status),
    version = unname(versions),
    row.names = NULL,
    check.names = FALSE
  )
}

# ============================================================
# 1. CRAN packages
# ============================================================

cran_packages <- c(
  # Shiny interface
  "shiny",
  "shinydashboard",
  "DT",

  # Data import and manipulation
  "readr",
  "dplyr",
  "tidyr",
  "stringr",
  "purrr",
  "tibble",

  # Visualization
  "ggplot2",
  "plotly",
  "DT",
  "ComplexUpset",

  # MSigDB pathway collections
  "msigdbr",

  # Installation support
  "BiocManager",
  "remotes",
    "openxlsx",
    "jsonlite",
    "httr",
    "testthat",
    "writexl",
    "ComplexUpset"
  )

cran_packages <- unique(c(
  cran_packages,
  "readxl",
  "writexl",
  "testthat"
))
install_cran_if_missing(cran_packages)

# ============================================================
# 2. Bioconductor packages
# ============================================================

bioconductor_packages <- c(
  # Pathway enrichment
  "clusterProfiler",
  "enrichplot",

  # Gene identifier mapping and human annotation
  "AnnotationDbi",
  "org.Hs.eg.db",

  # Reactome pathway enrichment
  "ReactomePA"
)

install_bioc_if_missing(bioconductor_packages)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(c("AnnotationDbi", "org.Hs.eg.db"))
# ============================================================
# 3. drugfindR
# ============================================================
#
# The application requires drugfindR for connectivity mapping.
# This repository is the commonly used GitHub source. If your
# existing installation came from a different repository, replace
# the repository string below with that source.
# ============================================================

install_github_if_missing(
  package = "drugfindR",
  repository = "CogDisResLab/drugfindR",
  force = FALSE
)

# ============================================================
# 4. Optional metaLINCS installation
# ============================================================
#
# The current app does not require metaLINCS because it builds
# the connectivity plot directly with ggplot2/plotly.
#
# Uncomment this block only if you plan to use metaLINCS functions.
#
# install_github_if_missing(
#   package = "metaLINCS",
#   repository = "CogDisResLab/metaLINCS",
#   force = FALSE
# )

# ============================================================
# 5. Verify the installation
# ============================================================

required_packages <- c(
  cran_packages,
  bioconductor_packages,
  "drugfindR"
)

installation_status <- check_packages(
  unique(required_packages)
)

cat("\n============================================\n")
cat("Package installation status\n")
cat("============================================\n\n")

print(
  installation_status,
  row.names = FALSE
)

failed_packages <- installation_status$package[
  !installation_status$installed
]

if (length(failed_packages) > 0) {
  cat("\nThe following packages are still missing:\n")
  cat(
    paste0("  - ", failed_packages),
    sep = "\n"
  )

  stop(
    "\nOne or more required packages failed to install. ",
    "Review the installation messages above."
  )
}

# ============================================================
# 6. Verify functions used by the app
# ============================================================

required_functions <- list(
  drugfindR = c(
    "investigateSignature",
    "prepareSignature",
    "filterSignature",
    "getConcordants",
    "consensusConcordants"
  ),
  clusterProfiler = c(
    "enrichGO",
    "enrichKEGG",
    "enricher",
    "setReadable"
  ),
  enrichplot = c(
    "dotplot"
  ),
  ReactomePA = c(
    "enrichPathway"
  ),
  AnnotationDbi = c(
    "select"
  )
)

function_check <- purrr::imap_dfr(
  required_functions,
  function(functions, package) {
    exports <- getNamespaceExports(package)

    tibble::tibble(
      package = package,
      function_name = functions,
      available = functions %in% exports
    )
  }
)

cat("\n============================================\n")
cat("Required function status\n")
cat("============================================\n\n")

print(
  function_check,
  n = Inf
)

missing_functions <- function_check |>
  dplyr::filter(!available)

if (nrow(missing_functions) > 0) {
  warning(
    "Some expected functions are not exported by the installed ",
    "package versions:\n",
    paste(
      paste0(
        missing_functions$package,
        "::",
        missing_functions$function_name
      ),
      collapse = "\n"
    )
  )
}

# ============================================================
# 7. Bioconductor consistency check
# ============================================================

cat("\n============================================\n")
cat("Bioconductor installation check\n")
cat("============================================\n\n")

cat(
  "Bioconductor version: ",
  as.character(BiocManager::version()),
  "\n",
  sep = ""
)

bioc_validity <- tryCatch(
  BiocManager::valid(),
  error = function(e) {
    message(
      "BiocManager::valid() could not complete: ",
      e$message
    )
    NULL
  }
)

# ============================================================
# Completion message
# ============================================================

cat("\n============================================\n")
cat("Installation completed successfully\n")
cat("============================================\n\n")

cat(
  "Restart R or RStudio before launching the Shiny app.\n",
  "Then run the app with:\n\n",
  "  shiny::runApp()\n\n",
  sep = ""
)