# VisiumFlow

VisiumFlow is a browser-based R Shiny application for 10x Genomics Visium and Visium HD spatial transcriptomics data. It is the next version of [VST-DAVis](https://github.com/GudaLab/VST-DAVis): it adds a Spatial Analysis menu with nine analyses, Visium HD cell segmentations, spatially aware QC, SpaNorm normalization and sketch-based clustering for large Visium HD datasets, and runs the advanced analyses in a background session with every plot style. It is designed for biologists who do not have programming experience.

VisiumFlow is one of the six [SpatioProfiler](https://github.com/GudaLab/SpatioProfiler) applications ([XeniumFlow](https://www.gudalab-rtools.net/XeniumFlow), [MerscopeFlow](https://www.gudalab-rtools.net/MerscopeFlow), [CosmxFlow](https://www.gudalab-rtools.net/CosmxFlow), [GeomxFlow](https://www.gudalab-rtools.net/GeomxFlow), [TetonFlow](https://www.gudalab-rtools.net/TetonFlow), [VisiumFlow](https://www.gudalab-rtools.net/VisiumFlow)).

![VisiumFlow workflow](docs/VisiumFlow_workflow.jpg)

## Features

1. **Visium Analysis**
    - **Data Upload**: Space Ranger output of Visium spots, Visium HD bins (2, 8 or 16 µm) or Visium HD cell segmentations; one ZIP per sample, up to six groups
    - **Quality Control**: sample groups, QC thresholds and spatially aware QC with SpotSweeper
    - **Normalization and PCA**: SCTransform, LogNormalize or SpaNorm; Harmony, CCA or RPCA integration
    - **Clustering and UMAP**: Louvain or Leiden; sketch-based clustering for large Visium HD data
    - **Markers and DE**: cluster, group and conserved markers
    - **Cell Annotation**: ScType, SingleR, GPTCelltype (your own API key) or your own labels
    - **Gene Plots**: feature, violin, dot, heatmap and spatial plots
    - **Condition Comparison**: cell-level tests or edgeR pseudobulk
2. **Spatial Analysis**
    - **Spatial Statistics**: spatially variable genes with SPARK-X, Moran's I or nnSVG
    - **Spatial Domains**: BANKSY or BayesSpace
    - **Cell Type Deconvolution**: RCTD with a single-cell reference
    - **Neighborhoods and Niches**: niches and cell-type co-localization
    - **Region and Boundary Analysis**: lasso-selected regions and their interfaces
    - **Differential Spatial Patterns**: DESpace patterns between conditions
    - **Spatial CNV**: copy-number scores with fastCNV and tumour clones
    - **Pathway and TF Activity**: PROGENy, CollecTRI and decoupleR, or UCell signatures
    - **Spatial Gradients**: genes that change with distance from a region
3. **Advanced Analysis**
    - **Gene Network**: cluster correlation network
    - **GO Enrichment, Pathway Analysis and GSEA**: Gene Ontology, KEGG and Reactome with clusterProfiler; fgsea with MSigDB
    - **Cell-Cell Communication**: CellChat with spatial distance limits
    - **Trajectory and Pseudotime**: Monocle 3
    - **Co-expression Network**: hdWGCNA gene modules
    - **TF Regulatory Network**: JASPAR motif regulons after hdWGCNA
    - **Subclustering**: rerun the workflow on chosen clusters, cell types or cells
4. **Outputs**
    - Every figure can be downloaded as JPG, PNG, TIFF, PDF, SVG, BMP, EPS or PS, and every table as CSV.
    - **Bulk Downloads**: one ZIP with a folder for each menu, the run report, the console log and the session information; the analysis object and per-cell data.
    - **Run Log**: every step with its parameters, start time and duration, a live console and Cancel running analysis.
    - **Manual** and **Session Info** pages.

## Use VisiumFlow online

VisiumFlow is available at https://www.gudalab-rtools.net/VisiumFlow

This website is free and open to all users and there is no login requirement.

## Launch VisiumFlow locally

### Prerequisites

- R (>= 4.5; tested with R 4.6)
- Bioconductor (>= 3.22)
- Shiny (>= 1.11)
- RStudio (optional)

Optional:

- Some spatial packages (BANKSY, SpotSweeper, SpaNorm, DESpace) need R 4.4 or later. Optional packages are listed in the Manual.

### Installation

Missing R packages are installed automatically the first time the app starts.

## Start the app

#### Option 1: Run directly from GitHub

Run the following code in RStudio or R:

```r
install.packages('shiny')
shiny::runGitHub('VisiumFlow', 'GudaLab')
```

#### Option 2: Download the source code from GitHub and run

Download the code (Code > Download ZIP, or `git clone https://github.com/GudaLab/VisiumFlow.git`), then run:

```r
library(shiny)
runApp('/path/to/VisiumFlow', launch.browser = TRUE)
```

Replace `/path/to/VisiumFlow` with the folder that holds `global.R`, `ui.R` and `server.R`.

## Usage

Open **Visium Analysis > Data Upload**, upload your files or choose a built-in example, and follow the pages in the sidebar. Each page unlocks when the step it needs has finished. A detailed manual, with the result and run time of a reference run for every page, is under the **Manual** tab of the app (https://www.gudalab-rtools.net/VisiumFlow).

## Input data

| Input | Contents |
| --- | --- |
| Space Ranger h5 | the h5 matrix with the spatial folder (Visium spots) |
| Matrix files | matrix, features and barcodes with the spatial images |
| Visium HD bins | the binned_outputs folder: 2, 8 or 16 µm bins |
| Visium HD cell segmentation | the segmented_outputs folder |
| Saved VisiumFlow object (.rds) | to resume an earlier analysis |

## Example datasets

- **Primary CNS lymphoma, four Visium sections**: GEO [GSE230207](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE230207)
- **Human kidney (FFPE), Visium HD bins**: [10x Genomics dataset](https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-libraries-human-kidney-ffpe-v4), 8 and 16 µm bins
- **Human kidney (FFPE), Visium HD cells**: the same region as 17,149 segmented cells

The three example datasets are not stored in this repository. When you choose one and click Submit, VisiumFlow shows that it is downloading, downloads its ZIP file once from https://www.gudalab-rtools.net/VisiumFlow/example_data/, keeps it in `www/example_data/` and then loads it. Later runs use the stored copy.

Within each ZIP file, the folder and file names must match the output written by Space Ranger. The example ZIP files can be downloaded from the Data Upload page and used as templates.

## Tested platforms

Windows 10 and 11, and Linux.

## Citation

VisiumFlow is the next version of VST-DAVis. Please cite:

Jagadesan S, Guda C. VST-DAVis: an R Shiny application and web-browser for spatial transcriptomics data analysis and visualization. *Bioinformatics Advances*, Volume 6, Issue 1, 2026, vbag007. https://doi.org/10.1093/bioadv/vbag007

## Developers

Sankarasubramanian Jagadesan and Babu Guda, University of Nebraska Medical Center. Part of [Gudalab-Rtools](https://www.gudalab-rtools.net).

Questions and bug reports: please open an issue in this repository.

## License

This project is licensed under the GPL-3.0 License - see the [LICENSE](LICENSE)
