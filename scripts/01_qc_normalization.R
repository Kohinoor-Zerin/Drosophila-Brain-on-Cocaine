# Step 2. Load required packages after installation
library(tidyverse)
library(Seurat)
library(patchwork)
library(Matrix)
library(clustree)
library(celldex)
library(SingleR)
library(edgeR)
library(limma)
library(scuttle)
library(presto)
library(clusterProfiler)
library(ggplot2)
library(enrichplot)

# Step 3. Load the data

data_dir <- "data"
datadirs <- list.dirs(path = data_dir, full.names = TRUE, recursive = FALSE)

names(datadirs) <- gsub("_", "-", basename(datadirs))

datadirs

# Read sparse count matrix across all 8 samples
sparse_matrix <- Read10X(data.dir = datadirs)
dim(sparse_matrix)
#to chcek
View(sparse_matrix)
sparse_matrix[1:3, 1:3]

# Create Seurat object (Paper filter: genes in >= 5 cells, >= 300 features)
seu <- CreateSeuratObject(
  counts = sparse_matrix,
  project = "CocaineStudy",
  min.cells = 5,
  min.features = 300
)

dim(seu)

# Add biological metadata columns from sample identity
seu@meta.data <- seu@meta.data |>
  tidyr::separate(
    orig.ident,
    into = c("sex", "treatment", "replicate"),
    sep = "-",
    remove = FALSE
  ) |>
  dplyr::mutate(
    sex_treatment = paste(sex, treatment, sep = "_"),
    treatment = factor(treatment, levels = c("Sucrose", "Cocaine")),
    sex = factor(sex, levels = c("Female", "Male"))
  )
#check metadata
head(seu@meta.data)
table(seu$sex_treatment, seu$replicate)
#optional:Checking 8 samples CELL COUNTS and features
table(seu$orig.ident)

# Visualizing feature plots
FeatureScatter(seu, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
VlnPlot(seu, features = c("nCount_RNA",
                          "nFeature_RNA"))

# Step 4: Calculate Drosophila QC metrics (^mt: and ^Rp[SL])
seu <- PercentageFeatureSet(
  seu,
  pattern = "^mt:",
  col.name = "percent_mito"
)

seu <- PercentageFeatureSet(
  seu,
  pattern = "^Rp[SL]",
  col.name = "percent_ribo"
)
# Metadata exploration
# seurat_object <- Seurat::function(seurat_object)
head(seu@meta.data)

FeatureScatter(seu,
               feature1 = "percent_ribo",
               feature2 = "percent_mito")
VlnPlot(seu, features = c("nCount_RNA", "nFeature_RNA", "percent_mito", "percent_ribo"), ncol = 2)

# calculate Gene expression
most_expressed_boxplot <- function(object, ngenes = 20){
  
  # matrix of raw counts
  cts <- Seurat::GetAssayData(object, assay = "RNA", layer = "counts")
  
  # get percentage/cell
  cts <- t(cts)/colSums(cts)*100
  medians <- SparseArray::colMedians(cts)
  
  # get top n genes
  most_expressed <- order(medians, decreasing = T)[ngenes:1]
  most_exp_matrix <- as.matrix((cts[,most_expressed]))
  
  # prepare for plotting
  most_exp_df <- stack(as.data.frame(most_exp_matrix))
  colnames(most_exp_df) <- c("perc_total", "gene")
  
  # boxplot with ggplot2
  boxplot <- ggplot(most_exp_df, aes(x=gene, y=perc_total)) +
    geom_boxplot() +
    coord_flip()
  return(boxplot)
}

most_expressed_boxplot(seu, 20)

# Step 5. Filtering
# Filtering
seu <- subset(seu, subset = nFeature_RNA > 300 &
                nFeature_RNA < 2500 &
                percent_mito < 10)

# plot after filtering
p_filter <- VlnPlot(
  seu,
  features = c("nFeature_RNA", "percent_mito"),
  pt.size = 0
)
ggsave("plots/p_filter.png", p_filter, width = 10, height = 5)

# Save the filtered data
saveRDS(seu, "results/filtered_data.rds")