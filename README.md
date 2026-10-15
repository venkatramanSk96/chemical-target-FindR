# Chemical-Target FindR

<p align="center">
  <img
    src="www/Chemical TargetFindR info.PNG"
    alt="Chemical-Target FindR workflow infographic"
    width="1100"
  />
</p>

> Integrated multi-chemical toxicogenomics target prioritization using
> BMDExpress3, DESeq2, connectivity mapping, pathway enrichment, and
> CTD chemical-gene evidence.


## Quick Start Workflow
1. Install Chemical-Target FindR and dependencies
Clone or download this repository.
Open R or RStudio/Positron in the project directory containing app.R.
Install required R packages:
```source("install_dependencies.R") ```

Install required Bioconductor packages if not already available:
```if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(c(
  "clusterProfiler",
  "AnnotationDbi",
  "org.Hs.eg.db",
  "enrichplot"
))
Optional packages:
install.packages(c(
  "ComplexUpset",
  "writexl"
))
```

***drugfindR is required only when using live iLINCS/drugfindR connectivity mapping. The app can still be used with externally uploaded connectivity results.***

Launch the application:
```shiny::runApp()```

### 2. Build the local global CTD perturbagen reference database
The app uses a local CTD chemical-gene reference database to map connectivity perturbagens to associated genes. This is distinct from the optional experimental-chemical CTD workbook uploaded in the app.

Download the official CTD Chemical-Gene Interactions file from:
https://ctdbase.org/downloads/
Create this directory if needed:
data/ctd/
Save the downloaded CTD file as one of the following:
data/ctd/CTD_chem_gene_ixns.tsv.gz
or:

data/ctd/CTD_chem_gene_ixns.tsv
Run the preprocessing script:
```source("data/ctd/build_ctd_chemical_gene_reference.R")```
This creates:

data/ctd/ctd_chemical_gene_reference.rds
data/ctd/ctd_reference_metadata.csv
The app loads the .rds file at startup. Restart the app after building or updating the local CTD reference.

### 3. Required input files
Chemical-Target FindR requires matched DESeq2 and BMDExpress3 input data.

#### DESeq2 results
Upload DESeq2 differential-expression results as:

CSV, TSV/TXT, XLS, or XLSX
Required fields include:

- Gene identifier: gene, gene_symbol, symbol, Ensembl ID, or similar
- Log2 fold change: log2FoldChange, log2FC, logFC, or similar
- Raw p-value: pvalue, p_value, pval, or p

Optional:
-Adjusted p-value: padj, FDR, qvalue, or similar

#### BMDExpress3 gene-level results
Upload BMDExpress3 gene-level results as:

CSV, TSV/TXT, XLS, or XLSX
Required fields include:

Gene identifier: gene, gene_symbol, symbol, or similar
Benchmark dose: BMD, best_BMD, benchmark_dose, or similar
Recommended optional fields:

- BMDL
- BMDU
- p-value
- FDR / adjusted p-value
- Best model
- Model fit p-value
- Multi-chemical Excel workbooks

For .xls or .xlsx inputs:
One worksheet = one experimental chemical

The application preserves worksheet names and creates normalized chemical keys for matching. DESeq2 and BMDExpress3 worksheets are matched by normalized worksheet identity, never by worksheet position.

Example worksheet names:

- Acetaminophen
- Benzo[a]pyrene
- Lead acetate
  
These normalize approximately to:
- acetaminophen
- benzo_a_pyrene
- lead_acetate

#### Optional experimental-chemical CTD workbook
An optional CTD workbook can contain direct CTD chemical-gene evidence for each experimental chemical.

For multi-chemical CTD workbooks:

One worksheet = one experimental chemical
CTD records should contain, when available:

- ChemicalName
- ChemicalID
- GeneSymbol
- GeneID
- Organism
- Interaction
- InteractionActions
- PubMedIDs

The app can still build signatures, run pathway enrichment, perform connectivity mapping, and score transcriptomic/pathway evidence without an uploaded CTD workbook. Results without CTD evidence are labeled exploratory.

## Recommended analysis sequence
1. Upload DESeq2 and BMDExpress3 input files.
2. Review worksheet alignment and select chemicals.
3. Build BMD-filtered signatures.
4. Run connectivity mapping or upload external connectivity results.
5. Run pathway enrichment.
6. Extract connectivity-supported and pathway-associated target genes.
7. Score targets using connectivity, pathway, CTD, and transcriptomic evidence.
8. Compare completed chemical results in Comparative Analysis.


**Research-use disclaimer:** Chemical-Target FindR prioritizes candidate genes and mechanistic hypotheses from integrated evidence. Results do not establish direct binding, causal target validity, toxicity mechanism, or identical biological mechanism between chemicals.
