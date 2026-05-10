
#merge####
sc_data <- merge(x=filtered_seurat_list[[1]], y=filtered_seurat_list[-1])
# Normalization----
#allocate memo
options(future.globals.maxSize = 2 * 1024^3)  # 2 GB

# SCTransform
sc_data <- SCTransform(
  sc_data,
  vars.to.regress = c("percent.mt"),
  method = "glmGamPoi",
  variable.features.n = 2000,
  conserve.memory = TRUE
)
#-----------------------------------------------
# Run Harmony
#-------------------------------------------------
# Run PCA
sc_data <- RunPCA(sc_data, reduction.name = "pca_unintegrated")
ElbowPlot(sc_data, reduction = "pca_unintegrated")
dims_to_use= 20 

# Integrate - using harmony
sc_data = harmony::RunHarmony(sc_data,
                              assay.use = "SCT",
                              group.by.vars = c("orig.ident"),
                              reduction = "pca_unintegrated", 
                              reduction.save = "pca_integrated")
#clustering ####
sc_data = FindNeighbors(sc_data, reduction = "pca_integrated",
                        dims = 1:dims_to_use)
sc_data = FindClusters(sc_data, reduction = "pca_integrated",
                       resolution = 0.5)
sc_data <- RunUMAP(
  sc_data,
  reduction = "pca_integrated",
  dims = 1:dims_to_use,
  n.neighbors = 30,        
  min.dist = 0.3,         
  spread = 10,             
  repulsion.strength = 1,  
  n.epochs = 1000 ,
  reduction.name  = "UMAP" )



#visualization #####
p1 <-DimPlot(sc_data, reduction = "UMAP",label = T, label.size = 5)+umap_theme
p2<-DimPlot(sc_data, group.by = "orig.ident", reduction = "UMAP",label = T, label.size = 5)+umap_theme


pdf("QC/harmony_main_markers.pdf", width = 14, height = 10)

print(FeaturePlot(sc_data, reduction = "UMAP",
                  features = c("Epcam","Pecam1",
                               "Ptprc","Col1a1","Msln")))
dev.off()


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
DotPlot <- DotPlot(sc_data, features = features_vec,
                             group.by = "seurat_clusters",
                             cols = c("white", "#990F0F"),
                             dot.scale = 6) + RotatedAxis() +
  theme(axis.title = element_blank(), axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 15), strip.text = element_text(size = 14),
        legend.position = "none")


# ---- Save ----
png("QC/harmony_DotPlot.png", res=300, width = 15*300, height = 9*300)
print(DotPlot)
dev.off()
graphics.off()


