# Step 1. Download the data
# Data Source: (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE152495)
download.file(
  url = "https://single-cell-transcriptomics.s3.eu-central-1.amazonaws.com/projects/data/project2.tar.gz",
  destfile = "project2.tar.gz"
)
untar("project2.tar.gz")

file.remove("project2.tar.gz")

# Step 2. Package Installation
install.packages("pak")
pak::pkg_install(c(
  "tidyverse",
  "Seurat",
  "patchwork",
  "Matrix",
  "celldex",
  "SingleR",
  "edgeR",
  "limma",
  "scuttle",
  "presto",
  "clusterProfiler",
  "ggiraph",
  "enrichplot",
  "clustree"
  # Step 1. Download the data
  # Data Source: (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE152495)
  download.file(
    url = "https://single-cell-transcriptomics.s3.eu-central-1.amazonaws.com/projects/data/project2.tar.gz",
    destfile = "project2.tar.gz"
  )
  untar("project2.tar.gz")
  
  file.remove("project2.tar.gz")
  
  # Step 2. Package Installation
  install.packages("pak")
  pak::pkg_install(c(
    "tidyverse",
    "Seurat",
    "patchwork",
    "Matrix",
    "celldex",
    "SingleR",
    "edgeR",
    "limma",
    "scuttle",
    "presto",
    "clusterProfiler",
    "ggiraph",
    "enrichplot",
    "clustree"
  ))