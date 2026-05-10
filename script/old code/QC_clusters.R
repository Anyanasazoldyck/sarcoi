# ===============================================================================
# CLUSTER QUALITY DIAGNOSTICS - Identify junk/low-quality clusters
# ===============================================================================
# Add this AFTER clustering (after FindClusters()) and BEFORE cell type annotation
# in your pre_processing.R

# Step 1: Visual Inspection - Plot clusters
pdf("QC/cluster_diagnostics.pdf", width = 14, height = 10)

# DimPlot by cluster
print(DimPlot(sc_data, reduction = "umap", label = TRUE, repel = TRUE))

dev.off()

# Step 2: Quantitative Assessment - Calculate cluster statistics
# This function computes metrics that reveal junk clusters

calculate_cluster_stats <- function(seurat_obj) {
  
  # Get cluster information
  clusters <- Idents(seurat_obj)
  metadata <- seurat_obj@meta.data
  
  # Calculate statistics per cluster
  cluster_stats <- data.frame(
    cluster = unique(clusters),
    n_cells = as.numeric(table(clusters)),
    mean_nFeature = tapply(metadata$nFeature_RNA, clusters, mean),
    sd_nFeature = tapply(metadata$nFeature_RNA, clusters, sd),
    mean_nCount = tapply(metadata$nCount_RNA, clusters, mean),
    sd_nCount = tapply(metadata$nCount_RNA, clusters, sd),
    mean_percent_mt = tapply(metadata$percent.mt, clusters, mean),
    row.names = NULL
  )
  
  return(cluster_stats)
}

cluster_stats <- calculate_cluster_stats(sc_data)
print(cluster_stats)
write.csv(cluster_stats, "QC/cluster_statistics.csv")

# Step 3: Identify suspicious clusters using multiple criteria
# Junk clusters typically show:
#   1. Very high mean nFeature_RNA (expressing more genes than normal)
#   2. Very high mean nCount_RNA (total RNA counts abnormally high)
#   3. Small cluster size (often capture artifacts)
#   4. High variability in these metrics

identify_junk_clusters <- function(cluster_stats, 
                                   nFeature_threshold_high = 0.90,
                                   nFeature_threshold_low = 0.10,
                                   nCount_threshold = 0.90,
                                   min_cells = 10) {
  
  # Percentile-based thresholds (more robust than absolute values)
  nFeature_high_cutoff <- quantile(cluster_stats$mean_nFeature, nFeature_threshold_high)
  nFeature_low_cutoff <- quantile(cluster_stats$mean_nFeature, nFeature_threshold_low)
  nCount_high_cutoff <- quantile(cluster_stats$mean_nCount, nCount_threshold)
  
  # Identify suspect clusters
  suspect_clusters <- cluster_stats %>%
    dplyr::mutate(
      reason = case_when(
        mean_nFeature > nFeature_high_cutoff & mean_nCount > nCount_high_cutoff ~ 
          "HIGH_EXPR_ALL",
        mean_nFeature < nFeature_low_cutoff ~ 
          "LOW_EXPR",
        n_cells < min_cells ~ 
          "SMALL_CLUSTER",
        sd_nFeature / mean_nFeature > 0.5 ~ 
          "HIGH_VARIABILITY",
        TRUE ~ "PASS"
      )
    ) %>%
    filter(reason != "PASS")
  
  return(suspect_clusters)
}

suspect <- identify_junk_clusters(cluster_stats)
print("Suspect clusters:")
print(suspect)
write.csv(suspect, "QC/suspect_clusters.csv")

# Step 4: Gene expression heatmap of suspicious clusters
# This helps visually confirm they express everything

if (nrow(suspect) > 0) {
  
  # Get top variable genes
  top_genes <- VariableFeatures(sc_data)[1:50]
  
  # Create heatmap showing expression in suspect vs normal clusters
  pdf("QC/suspect_cluster_expression.pdf", width = 12, height = 10)
  
  for (suspect_cluster in suspect$cluster) {
    
    # Get marker genes for this cluster
    markers <- FindMarkers(sc_data, 
                           ident.1 = suspect_cluster,
                           only.pos = FALSE,
                           min.pct = 0.1,
                           logfc.threshold = 0.1)
    
    # If they're "junk", they won't have distinctive markers
    # Plot heatmap
    hm <- DoHeatmap(sc_data, 
                    cells = WhichCells(sc_data, idents = suspect_cluster),
                    features = top_genes,
                    draw.lines = FALSE)
    
    print(hm)
    print(paste("Cluster", suspect_cluster, "- check if pan-expressing"))
  }
  
  dev.off()
}

# Step 5: Check cell cycle and stress genes
# Junk clusters often show cell cycle or stress signatures

stress_genes <- c("HSP90AA1", "HSP90AB1", "HSPA1A", "HSPA1B",  # Heat shock
                  "JUN", "FOS", "ATF3", "JUNB",                # Stress response
                  "MT-CO1", "MT-CO2", "MT-CO3")                # Mitochondrial (artifact markers)

# Convert to mouse gene symbols if needed
stress_genes_mouse <- c("Hsp90aa1", "Hsp90ab1", "Hspa1a", "Hspa1b",
                        "Jun", "Fos", "Atf3", "Junb",
                        "mt-Co1", "mt-Co2", "mt-Co3")

stress_genes_present <- stress_genes_mouse[stress_genes_mouse %in% rownames(sc_data)]

if (length(stress_genes_present) > 0) {
  pdf("QC/stress_signature_by_cluster.pdf", width = 12, height = 8)
  
  print(VlnPlot(sc_data, 
                features = stress_genes_present,
                ncol = 3,
                pt.size = 0))
  
  dev.off()
}

# ===============================================================================
# RECOMMENDED NEXT STEPS
# ===============================================================================
# After reviewing the diagnostics:
# 1. Look at cluster_statistics.csv - identify obvious outliers
# 2. View cluster_diagnostics.pdf DimPlot - visually inspect clusters
# 3. Check suspect_clusters.csv for flagged clusters
# 4. Review suspect_cluster_expression.pdf heatmaps
# 5. Check stress_signature_by_cluster.pdf for artifact signatures
#
# Then REMOVE junk clusters:
# sc_data <- subset(sc_data, idents = c(0, 1, 2, 3, 4, 5, ...),  
#                   invert = TRUE)  # invert=TRUE removes the listed clusters
# 
# Then RE-RUN clustering on cleaned data:
# sc_data <- sc_data %>% RunPCA(assay = "ITG") %>% 
#   FindNeighbors(dims = 1:50) %>% 
#   RunUMAP(dims = 1:50) %>% 
#   FindClusters()

# ---- Marker list ----
DefaultAssay(sc_data)="SCT"
features_list <- list(
  # Epithelial cells
  AT1_cells = c("Hopx", "Akap5", "Vegfa"),
  AT2_cells = c("Sftpc"),
  AT2_Lyz1_pos = c("Lyz1", "Sftpc"),
  AT2_progenitors = c("Axin2"),
  Club_cells = c("Scgb1a1"),
  Ciliated_cells = c("Foxj1"),
  
  # Stromal cells
  Col13a1_fibroblasts = c("Col13a1", "Plin2"),
  Col14a1_fibroblasts = c("Col14a1", "Meg3", "Dcn", "Fbln1", "Col1a1", "Col1a2"),
  Myofibroblasts = c("Tgfbi", "Acta2"),
  Pericyte1 = c("Acta2"),
  Pericyte2 = c("Gucy1a1"),
  MSC_like_cells = c("Ly6a", "Cd44", "Eng", "Lepr"),
  Fibromyocytes_SMCs = c("Acta2"),
  
  # Endothelial cells
  Pan_endothelial = c("Pecam1"),
  gCap_endothelial = c("Kit"),
  aCap_endothelial = c("Car4"),
  
  # Myeloid lineage
  Alveolar_macrophages = c("C1qb", "Lgals3", "Adgre1"),
  Interstitial_macrophages = c("C1qb", "Lgals3", "Adgre1"),
  Monocytes_classical = c("Ly6c2", "Ccr2"),
  Monocytes_nonclassical = c("Fcgr4"),
  Neutrophils = c("S100a8", "S100a9"),
  Dendritic_cells = c("C1qa", "C1qb", "C1qc"),
  
  # Lymphoid lineage
  B_cells = c("Cd79a", "Cd79b", "Ms4a1"),
  CD4_T_cells = c("Cd4"),
  CD8_T_cells = c("Cd8a", "Cd8b1"),
  NK_cells = c("Nkg7", "Gzmb"),
  Treg_cells = c("Foxp3"),
  ILC2 = c("Il7r", "Gata3"),
  gamma_delta_T_cells = c("Trdc"),
  
  # Mesothelial cells
  Mesothelial_cells = c("Msln"),
  
  # Major lineage markers
  Epithelial_lineage = c("Epcam"),
  Endothelial_lineage = c("Pecam1"),
  Immune_lineage = c("Ptprc"),
  Stromal_lineage = c("Col1a1"),
  Mesothelial_lineage = c("Msln")
)

# ---- Convert list -> vector and filter for genes present ----
features_vec <- unique(unlist(features_list))

genes_present <- rownames(GetAssayData(sc_data, assay = "SCT", slot = "data"))
features_vec <- rev(intersect(features_vec, genes_present))

# ---- Plot ----
Figure.20.DotPlot <- DotPlot(sc_data, features = features_vec,
                             group.by = "seurat_clusters",
                             cols = c("white", "#990F0F"),
                             dot.scale = 6) + RotatedAxis() +
  theme(axis.title = element_blank(), axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 15), strip.text = element_text(size = 14),
        legend.position = "none")


# ---- Save ----
png("QC/DotPlot.png", res=300, width = 15*300, height = 9*300)
print(Figure.20.DotPlot)
dev.off()
graphics.off()


# ---- Dotplot----
DefaultAssay(sc_data)="SCT"
features_list <- list(
  # Epithelial cells
  AT1_cells = c("Hopx", "Akap5", "Vegfa"),
  AT2_cells = c("Sftpc"),
  AT2_Lyz1_pos = c("Lyz1", "Sftpc"),
  AT2_progenitors = c("Axin2"),
  Club_cells = c("Scgb1a1"),
  Ciliated_cells = c("Foxj1"),
  
  # Stromal cells
  Col13a1_fibroblasts = c("Col13a1", "Plin2"),
  Col14a1_fibroblasts = c("Col14a1", "Meg3", "Dcn", "Fbln1", "Col1a1", "Col1a2"),
  Myofibroblasts = c("Tgfbi", "Acta2"),
  Pericyte1 = c("Acta2"),
  Pericyte2 = c("Gucy1a1"),
  MSC_like_cells = c("Ly6a", "Cd44", "Eng", "Lepr"),
  Fibromyocytes_SMCs = c("Acta2"),
  
  # Endothelial cells
  Pan_endothelial = c("Pecam1"),
  gCap_endothelial = c("Kit"),
  aCap_endothelial = c("Car4"),
  
  # Myeloid lineage
  Alveolar_macrophages = c("C1qb", "Lgals3", "Adgre1"),
  Interstitial_macrophages = c("C1qb", "Lgals3", "Adgre1"),
  Monocytes_classical = c("Ly6c2", "Ccr2"),
  Monocytes_nonclassical = c("Fcgr4"),
  Neutrophils = c("S100a8", "S100a9"),
  Dendritic_cells = c("C1qa", "C1qb", "C1qc"),
  
  # Lymphoid lineage
  B_cells = c("Cd79a", "Cd79b", "Ms4a1"),
  CD4_T_cells = c("Cd4"),
  CD8_T_cells = c("Cd8a", "Cd8b1"),
  NK_cells = c("Nkg7", "Gzmb"),
  Treg_cells = c("Foxp3"),
  ILC2 = c("Il7r", "Gata3"),
  gamma_delta_T_cells = c("Trdc"),
  
  # Mesothelial cells
  Mesothelial_cells = c("Msln"),
  
  # Major lineage markers
  Epithelial_lineage = c("Epcam"),
  Endothelial_lineage = c("Pecam1"),
  Immune_lineage = c("Ptprc"),
  Stromal_lineage = c("Col1a1"),
  Mesothelial_lineage = c("Msln")
)

# ---- Convert list -> vector and filter for genes present ----
features_vec <- unique(unlist(features_list))

genes_present <- rownames(GetAssayData(sc_data, assay = "SCT", slot = "data"))
features_vec <- rev(intersect(features_vec, genes_present))

DotPlot <- DotPlot(sc_data, features = features_vec,
                   group.by = "sub.cluster",
                   cols = c("white", "#990F0F"),
                   dot.scale = 6) + RotatedAxis() +
  theme(axis.title = element_blank(), axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 15), strip.text = element_text(size = 14),
        legend.position = "none")

png("QC/annotation_DotPlot_sub.png", res=300, width = 15*300, height = 9*300)
print(DotPlot)
dev.off()
graphics.off()



DefaultAssay(sc_data)<-"SCT"
features_list <- list(
  "AM" = c("Siglecf", "Krt79", "Ear1"),
  "CD206hi.IMs" = c("Folr2", "Cd163", "Pf4"),
  "CD206lo.IMs" = c("C1qb", "Cx3cr1", "H2-Aa"),
  "recMacs" = c("Vcan", "Ccr2", "Ly6c2"),
  "c.Mo" = c("Plac8", "Fn1", "Sell"),
  "nc.Mo" = c("S1pr5", "Ifitm6", "Itgal"),
  "DC1" = c("Itgae", "Xcr1", "Clec9a"),
  "301b+.DC2" = c("Mgl2", "Cd209a", "H2-Oa"),
  "301b-.DC2" = c("Dpp4", "S100a4", "Flt3"),
  "mig.DC" = c("Ccr7", "Ccl22", "Fscn1"),
  "Neu" = c("Cxcr2", "Csf3r", "S100a9"),
  "T" = c("Trbc2", "Cd3g", "Il2rb"),
  "CD4"=c("Cd3e","Cd4","Il23r"), # Th17
  "CD8"=c("Cd3e","Cd8a","Cd8b1"),
  "Treg"=c("Cd3e","Cd4","Foxp3"),
  "NK"=c("Gzmb","Gzma"),
  "GD T cells"=c(
    "Trdc",    # TCR delta constant
    "Trgc1",   # TCR gamma constant 1
    "Trgc2",   # TCR gamma constant 2
    "Cd3d",
    "Cd3e",
    "Cd3g"),
  "B" = c("Ms4a1", "Igkc", "Cd79a"),
  "FB" = c("Col5a2", "Pdgfra", "Fbn1"),
  "Endo" = c("Cdh5", "Cldn5", "Tek"),
  "Cyc" = c("Top2a", "Stmn1", "Pclaf"),
  "CAP1" = c("Pecam1","Kit","Car4","Aplnr"),
  "CAP2"=c("Apln","Car4"),
  "Vascular EC" = c("Pecam1","Gpihbp1"),
  "Arterial"=c("Pecam1","Bmx")
  
)

genes_present <- rownames(GetAssayData(sc_data, assay = "SCT", slot = "data"))

dir.create("DotPlots_by_celltype", showWarnings = FALSE)

for (celltype in names(features_list)) {
  
  features_use <- intersect(features_list[[celltype]], genes_present)
  
  if (length(features_use) == 0) {
    message("Skipping ", celltype, ": no genes found in SCT assay")
    next
  }
  
  p <- DotPlot(
    sc_data,
    features = features_use,
    group.by = "seurat_clusters",
    cols = c("white", "#990F0F"),
    dot.scale = 6
  ) +
    RotatedAxis() +
    ggtitle(celltype) +
    theme(
      plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
      axis.title = element_blank(),
      axis.text.x = element_text(size = 16),
      axis.text.y = element_text(size = 15),
      strip.text = element_text(size = 14),
      legend.position = "right"
    )
  
  png(
    filename = paste0("DotPlots_by_celltype/DotPlot_", gsub("[^A-Za-z0-9]", "_", celltype), ".png"),
    res = 300,
    width = 7 * 300,
    height = 6 * 300
  )
  print(p)
  dev.off()
}
DC2 <-FeaturePlot(sc_data,features=c("Mgl2", "Cd209d", "Clec10a"),order = T)
DC1 <-FeaturePlot(sc_data,features=c("Itgae", "Xcr1", "Clec9a"),order = T)
mono <-FeaturePlot(sc_data,features=c("Cd68","Ccl3", "Cxcl2", "Fcnb"),order = T)
basophils <-FeaturePlot(sc_data,features=c("Cyp11a1","Cd200r1","Fcer1a","Cpa3","Hdc"),order = T)
plasma <-FeaturePlot(sc_data,features=c("Jchain","Siglech"),order = T)

Idents(sc_data)<-sc_data$sub.cluster
RBC <-VlnPlot(sc_data,features=c(
  "Hba-a1",
  "Hba-a2",
  
))
plasma <-VlnPlot(sc_data,features=c("Siglech"))
