# data/example/create_large_example_workbooks.R
#
# Creates larger synthetic multi-chemical example workbooks for:
#   - DESeq2 results
#   - BMDExpress3 gene-level results
#   - CTD chemical-gene interaction evidence
#
# The generated workbooks contain three matching worksheet names:
#   1. Acetaminophen
#   2. Benzo[a]pyrene
#   3. Lead acetate
#
# Each DESeq2/BMDExpress worksheet has approximately 150 genes with
# overlapping BMD-responsive and differential-expression evidence.
#
# Dependencies:
#   install.packages("writexl")

suppressPackageStartupMessages({
  library(tibble)
  library(dplyr)
  library(writexl)
})

set.seed(20260917)

output_dir <- file.path("data", "example")

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# ------------------------------------------------------------------
# Experimental chemicals: these names become matching Excel sheet names.
# ------------------------------------------------------------------

experimental_chemicals <- c(
  "Acetaminophen",
  "Benzo[a]pyrene",
  "Lead acetate"
)

# ------------------------------------------------------------------
# Human gene symbols.
#
# The list deliberately includes genes from commonly enriched biological
# processes, including oxidative stress, xenobiotic metabolism, apoptosis,
# DNA damage response, inflammation, cell cycle, and metabolism.
# ------------------------------------------------------------------

gene_pool <- c(
  # Oxidative stress / NRF2 response / glutathione metabolism
  "NFE2L2",
  "KEAP1",
  "HMOX1",
  "NQO1",
  "GCLC",
  "GCLM",
  "SOD1",
  "SOD2",
  "CAT",
  "GPX1",
  "GPX4",
  "GSR",
  "TXN",
  "TXNRD1",
  "PRDX1",
  "PRDX2",
  "PRDX3",
  "PRDX4",
  "SRXN1",
  "FTH1",
  "FTL",
  "MT1A",
  "MT1E",
  "MT1F",
  "MT1G",
  "MT1H",
  "MT2A",

  # Xenobiotic metabolism / CYP / aryl hydrocarbon receptor
  "AHR",
  "ARNT",
  "CYP1A1",
  "CYP1A2",
  "CYP1B1",
  "CYP2E1",
  "CYP3A4",
  "CYP3A5",
  "CYP2B6",
  "CYP2C9",
  "CYP2D6",
  "GSTA1",
  "GSTA2",
  "GSTM1",
  "GSTM2",
  "GSTP1",
  "UGT1A1",
  "UGT1A6",
  "UGT2B7",
  "ALDH1A1",
  "ALDH2",
  "EPHX1",
  "NAT1",
  "NAT2",
  "SULT1A1",
  "ABCB1",
  "ABCC1",
  "ABCC2",

  # DNA damage / p53 / apoptosis
  "TP53",
  "MDM2",
  "CDKN1A",
  "GADD45A",
  "GADD45B",
  "GADD45G",
  "BAX",
  "BAK1",
  "BBC3",
  "PMAIP1",
  "BCL2",
  "BCL2L1",
  "CASP3",
  "CASP7",
  "CASP8",
  "CASP9",
  "PARP1",
  "ATM",
  "ATR",
  "CHEK1",
  "CHEK2",
  "BRCA1",
  "BRCA2",
  "RAD51",
  "DDB2",
  "XPC",
  "ERCC1",
  "FAS",
  "FASLG",

  # Cell cycle / proliferation
  "MYC",
  "JUN",
  "FOS",
  "EGR1",
  "CCND1",
  "CCNE1",
  "CDK1",
  "CDK2",
  "CDK4",
  "CDK6",
  "CDC20",
  "CDC25A",
  "CDC25C",
  "MKI67",
  "PCNA",
  "MCM2",
  "MCM3",
  "MCM4",
  "MCM5",
  "MCM6",
  "MCM7",
  "TOP2A",
  "AURKA",
  "AURKB",
  "PLK1",
  "BUB1",
  "BUB1B",

  # Inflammation / NF-kB / cytokine signaling
  "NFKB1",
  "NFKB2",
  "RELA",
  "RELB",
  "NFKBIA",
  "IKBKB",
  "TNFAIP3",
  "TNF",
  "IL1B",
  "IL6",
  "CXCL8",
  "CXCL1",
  "CXCL2",
  "CCL2",
  "CCL5",
  "PTGS2",
  "NOS2",
  "STAT1",
  "STAT3",
  "IRF1",
  "IRF7",
  "IFIT1",
  "IFIT2",
  "ISG15",
  "OAS1",
  "OAS2",

  # MAPK / growth-factor / receptor signaling
  "EGFR",
  "ERBB2",
  "ERBB3",
  "KRAS",
  "HRAS",
  "NRAS",
  "RAF1",
  "BRAF",
  "MAP2K1",
  "MAP2K2",
  "MAPK1",
  "MAPK3",
  "MAPK8",
  "MAPK9",
  "MAPK14",
  "DUSP1",
  "DUSP5",
  "DUSP6",
  "ELK1",
  "ATF2",
  "CREB1",
  "PIK3CA",
  "PIK3CB",
  "AKT1",
  "AKT2",
  "MTOR",
  "PTEN",

  # Hypoxia / angiogenesis / metabolism
  "HIF1A",
  "VEGFA",
  "LDHA",
  "SLC2A1",
  "HK2",
  "PFKM",
  "PGK1",
  "ENO1",
  "GAPDH",
  "PDK1",
  "PPARG",
  "PPARA",
  "SREBF1",
  "SREBF2",
  "ACACA",
  "FASN",
  "CPT1A",
  "FABP1",
  "APOA1",
  "APOB",
  "ALB",
  "TTR",

  # ER stress / unfolded protein response / autophagy
  "HSPA5",
  "ATF4",
  "ATF6",
  "DDIT3",
  "XBP1",
  "ERN1",
  "EIF2AK3",
  "EIF2S1",
  "DNAJB9",
  "HERPUD1",
  "SQSTM1",
  "BECN1",
  "ATG5",
  "ATG7",
  "MAP1LC3B",

  # Cytoskeleton / transport / general targets
  "TUBB",
  "TUBA1B",
  "ACTB",
  "VIM",
  "ITGA6",
  "ITGB1",
  "RHOA",
  "RAC1",
  "CDC42",
  "YAP1",
  "WWTR1",
  "SMAD2",
  "SMAD3",
  "SMAD4",
  "TGFB1"
)

gene_pool <- unique(gene_pool)

if (length(gene_pool) < 150) {
  stop("The synthetic gene pool must contain at least 150 unique genes.")
}

# ------------------------------------------------------------------
# Chemical-specific biology-like patterns.
#
# These are synthetic values intended for software validation, not
# biological claims about the selected chemicals.
# ------------------------------------------------------------------

acetaminophen_up <- c(
  "HMOX1",
  "NQO1",
  "GCLC",
  "GCLM",
  "TXNRD1",
  "SRXN1",
  "SOD2",
  "ATF4",
  "DDIT3",
  "HSPA5",
  "XBP1",
  "DNAJB9",
  "HERPUD1",
  "GADD45A",
  "CDKN1A",
  "BAX",
  "PMAIP1",
  "CASP3"
)

acetaminophen_down <- c(
  "CYP3A4",
  "CYP2C9",
  "ALB",
  "APOA1",
  "FASN",
  "ACACA",
  "SREBF1",
  "PPARA",
  "FABP1",
  "TTR"
)

bap_up <- c(
  "AHR",
  "CYP1A1",
  "CYP1A2",
  "CYP1B1",
  "NQO1",
  "GSTA1",
  "GSTM1",
  "GSTP1",
  "UGT1A1",
  "EPHX1",
  "HMOX1",
  "TP53",
  "GADD45A",
  "DDB2",
  "XPC",
  "BRCA1",
  "RAD51",
  "IL1B",
  "IL6",
  "CXCL8",
  "PTGS2",
  "NFKBIA"
)

bap_down <- c(
  "MKI67",
  "TOP2A",
  "AURKA",
  "AURKB",
  "PLK1",
  "CDC20",
  "CCNB1",
  "CDK1",
  "MCM2",
  "MCM4",
  "MCM6"
)

lead_up <- c(
  "MT1A",
  "MT1E",
  "MT1F",
  "MT1G",
  "MT1H",
  "MT2A",
  "HMOX1",
  "NFE2L2",
  "SOD1",
  "SOD2",
  "CAT",
  "GSR",
  "IL6",
  "TNF",
  "CCL2",
  "CXCL1",
  "CXCL2",
  "PTGS2",
  "ATF4",
  "DDIT3",
  "GADD45B",
  "NFKBIA"
)

lead_down <- c(
  "EGFR",
  "ERBB2",
  "PIK3CA",
  "AKT1",
  "MTOR",
  "CCND1",
  "MYC",
  "PCNA",
  "MKI67",
  "VEGFA",
  "SLC2A1"
)

# ------------------------------------------------------------------
# Generate synthetic DESeq2 data.
# ------------------------------------------------------------------

make_deseq2_sheet <- function(
  chemical_name,
  up_genes,
  down_genes,
  n_genes = 150
) {
  selected_genes <- unique(c(
    up_genes,
    down_genes,
    sample(
      setdiff(gene_pool, c(up_genes, down_genes)),
      size = max(0, n_genes - length(unique(c(up_genes, down_genes))))
    )
  ))

  selected_genes <- selected_genes[seq_len(min(
    n_genes,
    length(selected_genes)
  ))]

  direction <- dplyr::case_when(
    selected_genes %in% up_genes ~ "up",
    selected_genes %in% down_genes ~ "down",
    TRUE ~ sample(c("up", "down"), length(selected_genes), replace = TRUE)
  )

  strong_signal <- selected_genes %in% c(up_genes, down_genes)

  log2_fc <- ifelse(
    direction == "up",
    runif(length(selected_genes), min = 0.45, max = 2.60),
    runif(length(selected_genes), min = -2.60, max = -0.45)
  )

  log2_fc[!strong_signal] <- log2_fc[!strong_signal] *
    runif(sum(!strong_signal), min = 0.35, max = 0.85)

  raw_p <- ifelse(
    strong_signal,
    10^runif(length(selected_genes), min = -8, max = -3),
    10^runif(length(selected_genes), min = -3, max = -0.7)
  )

  padj <- p.adjust(raw_p, method = "BH")

  tibble(
    gene = selected_genes,
    log2FoldChange = round(log2_fc, 4),
    pvalue = signif(raw_p, 5),
    padj = signif(padj, 5),
    baseMean = round(
      10^runif(length(selected_genes), min = 1.5, max = 5.5),
      2
    ),
    chemical_simulation = chemical_name
  ) |>
    arrange(padj, pvalue)
}

# ------------------------------------------------------------------
# Generate synthetic BMDExpress3 data.
#
# Strong DE genes receive lower BMDs and pass p/FDR filters.
# Most genes are set to pass so the app has a sufficiently large
# BMD-filtered DESeq2 signature for software/connectivity testing.
# ------------------------------------------------------------------

make_bmd_sheet <- function(
  deg_table,
  up_genes,
  down_genes
) {
  genes <- deg_table$gene
  strong_signal <- genes %in% c(up_genes, down_genes)

  bmd <- ifelse(
    strong_signal,
    10^runif(length(genes), min = -1.2, max = 1.2),
    10^runif(length(genes), min = 0.5, max = 2.2)
  )

  bmd_p <- ifelse(
    strong_signal,
    10^runif(length(genes), min = -8, max = -3),
    10^runif(length(genes), min = -4, max = -1.4)
  )

  bmd_fdr <- p.adjust(bmd_p, method = "BH")

  tibble(
    gene = genes,
    BMD = round(bmd, 5),
    BMDL = round(bmd * runif(length(genes), 0.55, 0.85), 5),
    BMDU = round(bmd * runif(length(genes), 1.20, 1.80), 5),
    pvalue = signif(bmd_p, 5),
    FDR = signif(bmd_fdr, 5),
    best_model = sample(
      c("Hill", "Power", "Exp. 3", "Exp. 5"),
      size = length(genes),
      replace = TRUE
    ),
    best_fitpvalue = signif(
      10^runif(length(genes), min = -5, max = -1),
      5
    )
  ) |>
    arrange(FDR, pvalue, BMD)
}

# ------------------------------------------------------------------
# CTD-like evidence.
#
# The experimental-chemical worksheet name identifies the experimental
# condition. The ChemicalName field contains candidate connectivity
# perturbagens/drugs that may be returned by drugfindR/iLINCS.
#
# The current app maps connectivity perturbagens to CTD ChemicalName.
# Therefore, these names intentionally include common L1000 / drug-like
# compounds. Live connectivity output still cannot be guaranteed.
# ------------------------------------------------------------------

connectivity_candidate_chemicals <- c(
  "Dexamethasone",
  "Vorinostat",
  "Trichostatin A",
  "Doxorubicin",
  "Geldanamycin",
  "Forskolin",
  "Thapsigargin",
  "Resveratrol",
  "Quercetin",
  "Metformin",
  "Atorvastatin",
  "Simvastatin",
  "Aspirin",
  "Ibuprofen",
  "Tamoxifen",
  "Estradiol",
  "Rifampicin",
  "Valproic Acid",
  "Sulforaphane",
  "Rotenone"
)

ctd_target_map <- list(
  "Dexamethasone" = c(
    "NFKB1",
    "RELA",
    "IL6",
    "TNF",
    "CXCL8",
    "PTGS2",
    "STAT3"
  ),
  "Vorinostat" = c(
    "TP53",
    "CDKN1A",
    "BAX",
    "CASP3",
    "MYC",
    "CCND1",
    "HDAC1"
  ),
  "Trichostatin A" = c(
    "TP53",
    "CDKN1A",
    "BCL2",
    "CASP3",
    "JUN",
    "FOS",
    "HDAC2"
  ),
  "Doxorubicin" = c(
    "TP53",
    "ATM",
    "CHEK1",
    "CHEK2",
    "GADD45A",
    "BAX",
    "TOP2A"
  ),
  "Geldanamycin" = c(
    "HSP90AA1",
    "AKT1",
    "EGFR",
    "ERBB2",
    "RAF1",
    "HIF1A"
  ),
  "Forskolin" = c(
    "CREB1",
    "ATF2",
    "JUN",
    "FOS",
    "PPARG",
    "SLC2A1"
  ),
  "Thapsigargin" = c(
    "ATF4",
    "DDIT3",
    "HSPA5",
    "XBP1",
    "ERN1",
    "EIF2AK3"
  ),
  "Resveratrol" = c(
    "NFE2L2",
    "SOD2",
    "CAT",
    "SIRT1",
    "TP53",
    "NFKB1"
  ),
  "Quercetin" = c(
    "NFE2L2",
    "HMOX1",
    "NQO1",
    "AKT1",
    "MAPK1",
    "CASP3"
  ),
  "Metformin" = c(
    "PRKAA1",
    "MTOR",
    "AKT1",
    "PPARG",
    "SREBF1",
    "HIF1A"
  ),
  "Atorvastatin" = c(
    "HMGCR",
    "SREBF2",
    "LDLR",
    "PPARG",
    "CYP3A4",
    "ABCB1"
  ),
  "Simvastatin" = c(
    "HMGCR",
    "SREBF2",
    "LDLR",
    "AKT1",
    "MAPK1",
    "MAPK3"
  ),
  "Aspirin" = c(
    "PTGS1",
    "PTGS2",
    "NFKB1",
    "RELA",
    "IL1B",
    "TNF"
  ),
  "Ibuprofen" = c(
    "PTGS1",
    "PTGS2",
    "IL6",
    "TNF",
    "NFKB1"
  ),
  "Tamoxifen" = c(
    "ESR1",
    "MYC",
    "CCND1",
    "BCL2",
    "EGFR",
    "AKT1"
  ),
  "Estradiol" = c(
    "ESR1",
    "ESR2",
    "PGR",
    "MYC",
    "CCND1",
    "BCL2"
  ),
  "Rifampicin" = c(
    "PXR",
    "CYP3A4",
    "CYP2B6",
    "ABCB1",
    "UGT1A1"
  ),
  "Valproic Acid" = c(
    "HDAC1",
    "HDAC2",
    "GAD1",
    "GAD2",
    "BCL2",
    "CASP3"
  ),
  "Sulforaphane" = c(
    "NFE2L2",
    "KEAP1",
    "HMOX1",
    "NQO1",
    "GCLC",
    "GCLM"
  ),
  "Rotenone" = c(
    "NDUFS1",
    "NDUFS2",
    "SOD2",
    "HIF1A",
    "CASP3",
    "BAX"
  )
)

make_ctd_sheet <- function(experimental_chemical) {
  selected_compounds <- connectivity_candidate_chemicals

  records <- lapply(
    selected_compounds,
    function(compound) {
      targets <- ctd_target_map[[compound]]

      tibble(
        ChemicalName = compound,
        ChemicalID = paste0(
          "MESH:",
          sprintf("%06d", sample(100000:999999, 1))
        ),
        GeneSymbol = targets,
        GeneID = sample(
          1000:99999,
          length(targets),
          replace = FALSE
        ),
        Interaction = sample(
          c(
            "increases expression",
            "decreases expression",
            "affects activity",
            "increases phosphorylation",
            "decreases activity"
          ),
          length(targets),
          replace = TRUE
        ),
        InteractionActions = sample(
          c(
            "increases^expression",
            "decreases^expression",
            "affects^activity",
            "increases^phosphorylation"
          ),
          length(targets),
          replace = TRUE
        ),
        PubMedIDs = vapply(
          seq_along(targets),
          function(i) {
            paste(
              sample(
                10000000:99999999,
                sample(1:4, 1)
              ),
              collapse = "|"
            )
          },
          character(1)
        ),
        Organism = "Homo sapiens",
        ReferenceCount = sample(
          1:12,
          length(targets),
          replace = TRUE
        ),
        Curated = sample(
          c(TRUE, TRUE, TRUE, FALSE),
          length(targets),
          replace = TRUE
        ),
        ExperimentalChemicalSheet = experimental_chemical
      )
    }
  )

  bind_rows(records)
}

# ------------------------------------------------------------------
# Build workbook tables.
# ------------------------------------------------------------------

deg_workbook <- list()
bmd_workbook <- list()
ctd_workbook <- list()

for (chemical in experimental_chemicals) {
  if (chemical == "Acetaminophen") {
    up_genes <- acetaminophen_up
    down_genes <- acetaminophen_down
  } else if (chemical == "Benzo[a]pyrene") {
    up_genes <- bap_up
    down_genes <- bap_down
  } else {
    up_genes <- lead_up
    down_genes <- lead_down
  }

  deg_sheet <- make_deseq2_sheet(
    chemical_name = chemical,
    up_genes = up_genes,
    down_genes = down_genes,
    n_genes = 150
  )

  bmd_sheet <- make_bmd_sheet(
    deg_table = deg_sheet,
    up_genes = up_genes,
    down_genes = down_genes
  )

  ctd_sheet <- make_ctd_sheet(
    experimental_chemical = chemical
  )

  deg_workbook[[chemical]] <- deg_sheet
  bmd_workbook[[chemical]] <- bmd_sheet
  ctd_workbook[[chemical]] <- ctd_sheet
}

# ------------------------------------------------------------------
# Write Excel workbooks.
# ------------------------------------------------------------------

deg_output <- file.path(
  output_dir,
  "large_example_deseq2_workbook.xlsx"
)

bmd_output <- file.path(
  output_dir,
  "large_example_bmdexpress_workbook.xlsx"
)

ctd_output <- file.path(
  output_dir,
  "large_example_ctd_workbook.xlsx"
)

writexl::write_xlsx(
  deg_workbook,
  path = deg_output
)

writexl::write_xlsx(
  bmd_workbook,
  path = bmd_output
)

writexl::write_xlsx(
  ctd_workbook,
  path = ctd_output
)

# ------------------------------------------------------------------
# Also write a simple manifest for inspection.
# ------------------------------------------------------------------

manifest <- tibble(
  chemical = experimental_chemicals,
  normalized_key = c(
    "acetaminophen",
    "benzo_a_pyrene",
    "lead_acetate"
  ),
  deseq2_rows = vapply(
    deg_workbook,
    nrow,
    integer(1)
  ),
  bmdexpress_rows = vapply(
    bmd_workbook,
    nrow,
    integer(1)
  ),
  ctd_rows = vapply(
    ctd_workbook,
    nrow,
    integer(1)
  )
)

manifest_output <- file.path(
  output_dir,
  "large_example_workbook_manifest.csv"
)

readr::write_csv(
  manifest,
  manifest_output
)

message(
  paste(
    "Created large synthetic example files:",
    "\n  ",
    normalizePath(deg_output),
    "\n  ",
    normalizePath(bmd_output),
    "\n  ",
    normalizePath(ctd_output),
    "\n  ",
    normalizePath(manifest_output)
  )
)

message(
  paste(
    "\nExpected matching chemical keys:",
    "\n  acetaminophen",
    "\n  benzo_a_pyrene",
    "\n  lead_acetate"
  )
)

message(
  paste(
    "\nNote: these workbooks provide sufficiently large synthetic signatures",
    "for workflow testing. Live drugfindR/iLINCS connectivity results still",
    "depend on service availability, library coverage, and backend behavior."
  )
)
