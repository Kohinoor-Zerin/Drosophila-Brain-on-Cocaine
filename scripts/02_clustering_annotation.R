### Load your QC-filtered object
seu <- readRDS("results/filtered_data.rds")

# Step 6. Normalization and scaling
seu <- NormalizeData(seu,
                     normalization.method = "LogNormalize",
                     scale.factor = 10000)
# Inspect normalize data
GetAssayData(seu)
GetAssayData(seu, layer = "counts")

# Variable features
seu <- FindVariableFeatures(seu,
                            selection.method = "vst",
                            nfeatures = 2000)

# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(seu), 10)
top10
#these are theses:"ninaE","Arr2","SIFa","AstA","Ms","Rh6","Vmat","Pdh","Arr1","CG12239"


# Plot highly variables
vf_plot <- VariableFeaturePlot(seu)
LabelPoints(vf_plot, points = top10, repel = TRUE)

# Scaling the data
seu <- ScaleData(seu)

# Save normalized data
saveRDS(seu, "results/normalized_data.rds")

# Step 7. Dimensionality reduction
seu <- readRDS("results/normalized_data.rds")

# Dimension reduction
seu <- RunPCA(seu)
DimPlot(seu, reduction = "pca")
FeaturePlot(seu, reduction = "pca", features = "percent_ribo")
DimHeatmap(seu, dims = 1:12, cells = 500, balanced = TRUE)

# Determine PCs
ElbowPlot(seu, ndims = 40) +
  geom_vline(xintercept = 25,
             linetype = "dashed",
             color = "red",
             linewidth = 1)

# UMAP
seu <- RunUMAP(seu, dims = 1:25)
DimPlot(seu, reduction = "umap")

# Save the data
saveRDS(seu, "results/dimred_data.rds")

# Step 8.Data integration

seu <- readRDS("results/dimred_data.rds")

#split the cells
seu[["RNA"]] <- split(seu[["RNA"]], f = seu$orig.ident)
seu <- IntegrateLayers(
  object = seu,
  method = CCAIntegration,
  orig.reduction = "pca",
  new.reduction = "integrated.cca",
  verbose = FALSE
)

# re-join layers after integration
seu[["RNA"]] <- JoinLayers(seu[["RNA"]])
seu <- RunUMAP(seu, dims = 1:25,
               n.components = 3, ,
               reduction = "integrated.cca",
               reduction.name = "umap")
DimPlot(seu, reduction = "umap")


# Cleaned-up code with proper checks
seu <- FindNeighbors(seu, reduction = "integrated.cca", dims = 1:25)
seu <- FindClusters(seu, resolution = 0.8)
seu <- RunUMAP(seu, reduction = "integrated.cca", dims = 1:25,
               reduction.name = "umap.cca")

# Set active cluster identity to resolution 0.8 (paper's stable resolution)
Idents(seu) <- "RNA_snn_res.0.8"

# 1. Mixing: shuffle so no sample hides another, then view each sample on its own
DimPlot(seu, reduction = "umap.cca", group.by = "orig.ident", shuffle = TRUE)
DimPlot(seu, reduction = "umap.cca", split.by = "orig.ident", ncol = 4)

# 2. Cell types still separate? Use known markers
FeaturePlot(seu, reduction = "umap.cca",
            features = c("SIFa", "Vmat", "Rh6", "AstA", "Arr2", "ninaE"))
# 3. Numbers: what fraction of each cluster comes from each sample?
prop.table(table(seu$seurat_clusters, seu$orig.ident), margin = 1)

# save the data
saveRDS(seu, "results/integrated_data.rds")

# Step 9. Clustering


seu <- readRDS("results/integrated_data.rds")
# Find FindNeighbors
seu <- FindNeighbors(seu, dims = 1:25, reduction = "integrated.cca")
# FindClusters
seu <- FindClusters(seu, resolution = seq(0.1, 0.8, by=0.1))

head(seu@meta.data)

# Cluster tree
clustree(seu@meta.data[, grep("RNA_snn_res", colnames(seu@meta.data))],
         prefix = "RNA_snn_res.")

# UMAP coloring each cell according to a cluster id
DimPlot(seu, group.by = "RNA_snn_res.0.8")

# save the data
saveRDS(seu, "results/clustered_data.rds")

# Step 10. Cell annotation
seu <- readRDS("results/clustered_data.rds")

# SetIdent
SetIdent(seu, value = seu$RNA_snn_res.0.8)
DefaultAssay(seu) <- "RNA"

# 1. Module scores for major Drosophila brain lineages (replaces human T-cell/monocyte scores)
neuron_genes <- c("elav", "nSyb", "brp", "Syt1")
glia_genes   <- c("repo", "alrm", "Eaat1", "Gs2")
kenyon_genes <- c("ey", "Pka-R2", "Rgk1", "crb")

seu <- AddModuleScore(
  seu,
  features = list(neuron_genes, glia_genes, kenyon_genes),
  name = c("Neuron_Score", "Glia_Score", "Kenyon_Score")
)

p_modules <- FeaturePlot(
  seu,
  reduction = "umap.cca",
  features = c("Neuron_Score1", "Glia_Score2", "Kenyon_Score3"),
  ncol = 3,
  raster = TRUE
)
ggsave("plots/lineage_module_scores.png", p_modules, width = 14, height = 4.5, dpi = 300, bg = "white")

# 2. Find cluster marker genes (paper's exact method, replaces SingleR)
#    Note: Seurat v5/v6 reports log2FC; multiply by log(2) to match the paper's natural log (lnFC)
all_markers <- FindAllMarkers(
  seu,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.5,
  verbose = FALSE
) %>%
  mutate(avg_lnFC = avg_log2FC * log(2))

# Paper's exact filter: |log_e FC| > 0.5 & Bonferroni-adjusted p < 0.05
sig_markers <- all_markers %>%
  filter(avg_lnFC > 0.5, p_val_adj < 0.05)

# Extract top 3 positive markers per cluster for annotation
top3_markers <- sig_markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_lnFC, n = 3, with_ties = FALSE) %>%
  ungroup()

write_csv(sig_markers,  "results/all_cluster_markers.csv")
write_csv(top3_markers, "results/top3_cluster_markers.csv")

# Print a compact summary of top 3 markers per cluster in the Console
top3_markers %>%
  group_by(cluster) %>%
  summarise(top3 = paste(gene, collapse = " / ")) %>%
  print(n = 50)

# 3. Canonical Drosophila brain marker DotPlot (visual verification)
canonical_genes <- c(
  "elav", "nSyb",          # Pan-neuronal
  "repo", "alrm", "Eaat1", # Glia / Astrocytes
  "Indy", "Mdr65",         # Surface glia (blood-brain barrier)
  "ey", "Pka-R2", "crb",   # Kenyon cells (mushroom bodies)
  "ple", "DAT", "Vmat",    # Dopaminergic / Monoaminergic
  "VAChT", "ChAT",         # Cholinergic
  "Gad1", "VGAT",          # GABAergic
  "VGlut",                 # Glutamatergic
  "Arr1", "Arr2", "ninaE", # Photoreceptors
  "Tk", "sNPF"             # Neuropeptidergic
)
present_genes <- intersect(canonical_genes, rownames(seu))

p_dot <- DotPlot(seu, features = present_genes) +
  RotatedAxis() +
  ggtitle("Canonical Drosophila Brain Markers Across Clusters")
ggsave("plots/canonical_markers_dotplot.png", p_dot, width = 12, height = 9, dpi = 300, bg = "white")


#Assign biological cell types after checking results/top3_cluster_markers.csv
#Uncomment and fill in your cluster numbers once you match them to Paper Fig. 2 / Table S4:
# Paper's exact marker-to-cell-type reference (Fig. 2 + author GitHub code)
paper_ref <- list(
  "Glutamatergic neurons type 1"              = c("VGlut", "VGlut1", "CG2269", "CG32017"),
  "GABAergic neurons type 1"                  = c("Gad1", "CG14989", "CG32017"),
  "Neuropeptide/cholinergic neurons"          = c("spab", "jeb", "CG31221"),
  "Glutamatergic neurons type 2"              = c("VGlut", "VGlut1", "CG34355", "CG9650"),
  "Optic lobe type 1"                         = c("SoxN", "CG9650", "klg"),
  "Central brain A type 1"                    = c("pros", "dati", "spab"),
  "Central brain A type 2"                    = c("pros", "br", "beat-IIIc", "beat-IIIC"),
  "Olfactory projection neurons"              = c("sosie", "acj6", "nAChRalpha6"),
  "GABAergic neurons type 2"                  = c("Gad1", "Lim3", "CG14989"),
  "Central brain B cholinergic neurons"       = c("mbl", "Imp", "CG31345"),
  "Kenyon cells type 1"                       = c("jdp", "Pka-R2", "Rgk1", "ey"),
  "GABAergic neurons type 3"                  = c("ct", "Gad1", "CG14989"),
  "Glia type 1"                               = c("Obp44a", "CG8369", "CG15201", "repo"),
  "Optic lobe type 2"                         = c("pdm3", "vvl", "CG18598"),
  "Optic lobe and antennal lobe neurons"      = c("CNMaR", "SoxN", "CG42750"),
  "Astrocytes"                                = c("Eaat1", "alrm", "CG2016", "CG15522"),
  "Optic lobe type 3"                         = c("DIP-theta", "aop", "CG42458"),
  "Glia type 2"                               = c("Gs2", "CG1552", "CG8369", "repo"),
  "Kenyon cells type 2"                       = c("Pka-R2", "crb", "Rgk1", "ey"),
  "Central brain type 2 glutamatergic"        = c("VGlut", "VGlut1", "mbl", "Proc"),
  "Surface glia and fat body"                 = c("Cys", "SPARC", "CG3168", "Indy", "Mdr65"),
  "GABAergic and monoaminergic neurons"       = c("Nos", "Octbeta1R", "CG14989"),
  "Central brain type 2 monoaminergic"        = c("Vmat", "Hsp23", "CG4577"),
  "Mushroom body and ellipsoid body"          = c("Dh31", "Nep1", "CG14687"),
  "Dopaminergic neurons"                      = c("DAT", "Vmat", "ple"),
  "Photoreceptor cells"                       = c("Arr2", "Arr1", "ninaE"),
  "Glutamatergic neurons type 3"              = c("VGlut", "VGlut1", "Ca-alpha1T", "CG8034"),
  "Tachykinin/neuropeptidergic neurons"       = c("Tk", "Nplp1", "nAChRalpha6"),
  "Central brain GABAergic neurons"           = c("sNPF", "CG14989", "lncRNA:CR45223")
)

# Score each of your clusters using its top 10 marker genes
top10_per_cluster <- sig_markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_lnFC, n = 10, with_ties = FALSE) %>%
  summarise(
    top3  = paste(head(gene, 3), collapse = "/"),
    genes = list(gene),
    .groups = "drop"
  )

auto_annot <- top10_per_cluster %>%
  rowwise() %>%
  mutate(
    best_match = {
      scores <- sapply(paper_ref, function(ref_g) sum(genes %in% ref_g))
      if (max(scores) == 0) "Unannotated" else names(which.max(scores))
    },
    matched_genes = {
      scores <- sapply(paper_ref, function(ref_g) sum(genes %in% ref_g))
      if (max(scores) == 0) "" else paste(intersect(genes, paper_ref[[which.max(scores)]]), collapse = ", ")
    }
  ) %>%
  ungroup() %>%
  select(cluster, top3, best_match, matched_genes)

# View the suggested cell type table
View(auto_annot)
write_csv(auto_annot, "results/suggested_cell_types.csv")

# Store both the cell type name and the cluster number so each cluster stays distinct
cell_type_map <- setNames(
  paste0(auto_annot$best_match, " (C", auto_annot$cluster, ")"),
  auto_annot$cluster
)

Idents(seu) <- "RNA_snn_res.0.8"
seu <- RenameIdents(seu, cell_type_map)

# Save annotated UMAP and checkpoint
p_annot <- DimPlot(
  seu,
  reduction = "umap.cca",
  label = TRUE,
  repel = TRUE,
  label.size = 2.5,
  raster = TRUE
) + NoLegend()

ggsave("plots/annotated_umap.png", p_annot, width = 12, height = 8, dpi = 300, bg = "white")
saveRDS(seu, "results/annotated_data.rds")