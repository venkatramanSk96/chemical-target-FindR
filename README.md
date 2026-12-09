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
An optional CTD workbook can contain CTD chemical-gene evidence for each experimental chemical.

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

### Scoring and chemical identity

For each gene, the pathway raw score is the sum over supported pathway groups
of the mean `-log10(FDR)` of the gene's distinct supported pathways in each
group, using the raw p-value when FDR is absent. For example, three related
pathways with scores 2, 4 and 6 contribute 4; an unrelated pathway scoring 3
brings the total to 7. Individual terms and the previous ungrouped raw score
remain in the output. Invalid or missing significance is excluded,
but remains visible in pathway evidence; affected results are exploratory.
Zero or underflowed probabilities are capped at R's smallest positive normal
number. Conflicting duplicate pathway values generate a warning and use the
strongest usable value.

GO terms are grouped separately for each chemical, ontology and direction,
before top-N display, by complete-linkage clustering of Jaccard similarities
of full human GOALL gene sets in the installed annotation snapshot (threshold
0.25). Versioned reference provenance appears in pathway evidence. Unsupported
databases and terms lacking full membership are explicitly marked ungrouped and
treated as distinct pathways. Groups describe annotation overlap, not biological
equivalence; nested pathways, annotation coverage and group size affect results.
Adding a weaker term can lower a group's mean, and related pathways with disjoint
gene sets may be separated. The individual plot uses the scoring groups.
For the comparative plot, the union of retained pathways is regrouped with the
same reference rule, separately by namespace, ontology and direction; group
rows are shared across chemical columns with a common GeneRatio scale. This
display-only regrouping does not change scoring. At most N distinct pathway rows
are shown in total; blank cells have no displayed term. Group counts include retained
members before top-N selection; unsupported references remain distinct and
explicitly labeled.

Top-N changes update comparative plots and downloads immediately. N is a global
limit on distinct pathway rows across all chemicals and groups. Terms are ranked
by their best significance in any chemical (ties: present in more chemicals,
then term identifier). For each selected term, every chemical with a qualifying
value is plotted, so values are not dropped. A chemical whose terms are all less
significant than other chemicals' terms may have no displayed rows; use the
per-chemical tables or the common/specific selection modes to inspect it.

### Saving and loading analysis projects

Use **Save project** on Upload to download a versioned data-only gzip-compressed JSON file
(`.json.gz`; older plain `.json` projects still load). Saving a large project can
take up to a minute, and other buttons wait until it finishes.
The project section shows actual preparation, verification and loading stages;
the browser controls the download once the file is prepared. The file picker
shows upload progress before loading.
It includes parsed inputs (not original workbook bytes or temporary paths),
harmonized tables, settings, chemical results and comparative data. Keep this
file private: it contains your analysis data. No external service is used.
Select a project file, click **Load project**, then confirm replacement in the
dialog to restore and continue. Save your current project first; loading replaces it. Active
analyses must finish before saving or loading. Interrupted stages must be rerun,
not resumed midway. Dependency-version differences are reported; pathway
objects require compatible installed packages. Invalid formats are rejected
before replacement. Project files are JSON, not executable R workspace files.
Large projects can exceed 100 MB and take several minutes to save or load.
The current loader accepts files up to 200 MB. The stored chemical identities
are restored from the parsed manifests, not by reopening prior file-upload paths.

The connectivity raw score is the number of distinct mapped compounds
multiplied by their mean positive similarity. Duplicate compound–gene
observations use the strongest similarity. The local CTD reference maps those
compounds to genes; similarity is a compound-level signal, not direct target
binding. The separate CTD score uses only uploaded records matched to the
experimental chemical, summing `log1p(reference count)` per record, weighted
1 for curated and 0.25 for uncurated records.

Pathway, connectivity and CTD raw scores are independently scaled within each
chemical as `log1p(raw) / max(log1p(raw))`; an all-zero source stays zero.
Transcriptomic scaling is unchanged. Selected weights are renormalized over
sources that successfully ran or were available, not per gene. An available
source with no hit contributes zero; an unavailable source receives zero
effective weight. Scoring fails if no positively weighted source is available.
Downloads include raw scores, counts, effective weights and match provenance.

Exact experimental-chemical names, CTD identifiers and CAS numbers can match
uploaded CTD records, including records in otherwise unmatched worksheets.
Optional **Look up selected chemicals in PubChem** sends the selected chemical
names and candidate CTD aliases/identifiers to PubChem PUG REST. Lookup is
never automatic. Alias matches require an unambiguous matching PubChem compound;
conflicting or unresolved identities are skipped and flagged exploratory. On
lookup failure, unambiguous exact matches are retained and the error is shown.
Review match provenance, particularly for salts, mixtures and stereoisomers.
DESeq2 and BMDExpress worksheet alignment is unchanged.

Scores are relative prioritization measures, not probabilities or independent
evidence counts. Pathways overlap, CTD associations need not represent direct
binding, and heavily annotated compounds can affect many genes. Rankings change
with the inputs and are normalized separately for each chemical.

## Recommended analysis sequence
1. Upload DESeq2 and BMDExpress3 input files.
2. Review worksheet alignment, select chemicals, and harmonize gene IDs on the Upload tab.
3. Build BMD-filtered signatures.
4. Run connectivity mapping or upload external connectivity results.
5. Run pathway enrichment.
6. Extract connectivity-supported and pathway-associated target genes.
7. Score targets using connectivity, pathway, CTD, and transcriptomic evidence.
8. Compare completed chemical results in Comparative Analysis.


**Research-use disclaimer:** Chemical-Target FindR prioritizes candidate genes and mechanistic hypotheses from integrated evidence. Results do not establish direct binding, causal target validity, toxicity mechanism, or identical biological mechanism between chemicals.
