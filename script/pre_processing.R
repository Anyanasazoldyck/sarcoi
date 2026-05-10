library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(DoubletFinder)
#set working dir####
setwd("D:/sarcoidosis_c")
# random seed where needed####
RANDOM_SEED = 999
# setting colors and themes ####

umap_theme = theme(plot.title = element_text(hjust = 0.5), 
                   legend.position = "none", 
                   axis.text = element_blank(), 
                   axis.title = element_text(size = 18), 
                   text = element_text(size = 18, family = "ArialMT"),
                   axis.ticks = element_blank())

general_theme = theme(text = element_text(size = 18, family = "ArialMT"))

#1- read samples ####
#------------------------
ss <- readxl::read_xlsx("data/read_samples.xlsx")
colnames(ss)

seurat_list <- create_seurat_list(sample_sheet = ss, data_path = "outs/filtered_feature_bc_matrix")
#-----------------------


#2- QC####
#--------------------------
#add meta data percent.mt###########
seurat_list <- add_metadata_to_seurat_objects(seurat_list, mito_pattern = "^mt")
#seperated QC####
pdf("QC/qc_plots_sc_data.pdf", width = 12, height = 6)  # Open device BEFORE loop

for(id in names(seurat_list)) {
  cat("Processing sample:", id, "\n") 
  
  p <- VlnPlot(seurat_list[[id]], 
               features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),  ncol = 3, combine = F, pt.size = 0.1)
  
  # Add thresholds (FIXED: consistent metrics per plot)
  p[[1]] <- p[[1]] + 
    geom_hline(yintercept = median(seurat_list[[id]]$nFeature_RNA) + 2*sd(seurat_list[[id]]$nFeature_RNA), color = "red") +
    geom_hline(yintercept = median(seurat_list[[id]]$nFeature_RNA) - 1.8*sd(seurat_list[[id]]$nFeature_RNA), color = "red") +
    geom_hline(yintercept = 200, color = "blue")
  
  p[[2]] <- p[[2]] + 
    geom_hline(yintercept = median(seurat_list[[id]]$nCount_RNA) + 2*sd(seurat_list[[id]]$nCount_RNA), color = "red") +
    geom_hline(yintercept = median(seurat_list[[id]]$nCount_RNA) - 1.8*sd(seurat_list[[id]]$nCount_RNA), color = "red")
  
  p[[3]] = p[[3]] + geom_hline(color = "red", yintercept = median(FetchData(seurat_list[[id]], "percent.mt")[,1]) + 2 * sd(FetchData(seurat_list[[id]], "percent.mt")[,1]))
  
  #CORRECT combination using patchwork (| = side-by-side)
  print(p[[1]] | p[[2]] | p[[3]] + plot_annotation(title = id))
  
  
  
}

dev.off()  # Close device AFTER loop

pdf ("analysis/qc/FeatureScatter.pdf", width = 12, height = 6)

for(id in names(seurat_list)) {
  plot1 <- FeatureScatter(seurat_list[[id]], feature1 = "nCount_RNA", feature2 = "percent.mt")
  plot2 <- FeatureScatter(seurat_list[[id]], feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
  print(plot1 + plot2)
}
dev.off()


# Initial filtering ----

filtered_seurat_list <- lapply(seurat_list, function(seurat_obj) {
  
  MAX_COUNTS <- 20000
  MAX_MITO_PCT <- 10
  MIN_GENES <- 200
  MAX_GENES <- 5000
  MIN_COUNTS <- 500
  
  n_pre <- ncol(seurat_obj)
  
  seurat_obj <- subset(
    seurat_obj,
    subset =
      nFeature_RNA > MIN_GENES &
      nFeature_RNA < MAX_GENES &
      nCount_RNA  > MIN_COUNTS &
      nCount_RNA  < MAX_COUNTS &
      percent.mt  < MAX_MITO_PCT
  )
  
  n_post <- ncol(seurat_obj)
  
  message(unique(seurat_obj$orig.ident))
  message("Cells removed: ", n_pre - n_post)
  message("Cells remaining: ", n_post)
  message("%Cells removed: ",((n_pre - n_post)/n_pre)*100)
  
  seurat_obj
})



#-------------------------------------
#3- doublet finder ####################
#=========================================================
#run the function####
Doublet_info_list <- list()
for (id in names(filtered_seurat_list)){
  doublet_result <- run_doubletfinder_custom(filtered_seurat_list[[id]])
  Doublet_info_list[[id]] <- doublet_result
  
}
#save each table in the sample data file
for (id in names(Doublet_info_list)){
  write.csv(Doublet_info_list[[id]],file.path("data",id,"DoubletList.csv"))
}
doublet_db <- dplyr::bind_rows(Doublet_info_list)
#save all doublet_db
write.csv(doublet_db,"doublet_db.csv")


#explore the doublets####
doublet_summary <- doublet_db %>%
  group_by(orig.ident) %>%
  summarise(
    singlets  = sum(doublet_finder == "Singlet", na.rm = TRUE),
    doublets  = sum(doublet_finder == "Doublet", na.rm = TRUE),
    total     = n(),
    pct_doublets = (doublets / total) * 100,
    .groups = "drop"
  )
write.csv(doublet_summary,"QC/doublet_summery.csv")

#add doublet finder to seurat objects ####
for (id in names(filtered_seurat_list)) {
  
  file <- file.path("data",id,"DoubletList.csv")
  if (is.null(temp)) {
    warning("No DoubletFinder results for ", id)
    next
  }
  temp <- read.csv(file)
  
  temp <- temp[, c("barcode", "doublet_finder")]
  print(colnames(temp))
  temp<- temp[temp$barcode %in% colnames(filtered_seurat_list[[id]]),]
  
  rownames(temp) <- temp$barcode
  temp$barcode <- NULL
  stopifnot(
    all(rownames(temp) %in% colnames(filtered_seurat_list[[id]]))
  )
  
  filtered_seurat_list[[id]] <- AddMetaData(
    filtered_seurat_list[[id]],
    metadata = temp
  )
}



#visulize the result ####
pdf("QC/DoubletFinderDetection.pdf",width = 12, height = 6)
for (id in names(filtered_seurat_list)){
  print(id)
  p <- VlnPlot(filtered_seurat_list[[id]], features = c("nFeature_RNA", "nCount_RNA"),split.by = "doublet_finder",
               ncol = 3, pt.size = 0) + theme(legend.position = 'right')
  print(p)
}
dev.off()

#filter doublets ####
for (id in names(filtered_seurat_list)){
  filtered_seurat_list[[id]]<- subset(filtered_seurat_list[[id]],subset = doublet_finder=="Singlet")
  
}
#verfy
for (id in names(filtered_seurat_list)){
  stopifnot(all(filtered_seurat_list[[id]]$doublet_finder == "Singlet"))  
}

#save the result####
saveRDS(filtered_seurat_list,"data/filtered_seurat_list.rds")




#===============================================================================
# 4- Merge and cluster
#===============================================================================
options(future.globals.maxSize = 2 * 1024^3)  # 2 GB

for (id in names(filtered_seurat_list)){

  filtered_seurat_list[[id]] <- filtered_seurat_list[[id]] %>%
    SCTransform(vars.to.regress = "percent.mt", method = "glmGamPoi") %>% RunPCA() %>%
    FindNeighbors(dims = 1:50) %>%
    RunUMAP(dims = 1:50) %>% FindClusters()
}

# integrate 
options(future.globals.maxSize = 10 * 1024^3)  

nsarcoid.features <- SelectIntegrationFeatures(object.list = filtered_seurat_list, nfeatures = 2000)
nsarcoid.features.list <- PrepSCTIntegration(object.list = filtered_seurat_list, anchor.features = nsarcoid.features)
nsarcoid.anchors <- FindIntegrationAnchors(object.list = nsarcoid.features.list, normalization.method = "SCT", anchor.features = nsarcoid.features)
#saveRDS(nsarcoid.anchors,"data/nsarcoid.anchors.rds")
#sc_data <- IntegrateData(anchorset = nsarcoid.anchors, normalization.method = "SCT", new.assay.name = "ITG")
#saveRDS(sc_data,"data/filtered_seurat_list_integrated.rds")

#====================================================
# 5- find clusters 
#====================================================
DefaultAssay(sc_data)<-"ITG"
sc_data <- sc_data %>% RunPCA(assay = "ITG") %>%
  FindNeighbors(dims = 1:20) %>%
  RunUMAP(dims = 1:20) %>% FindClusters()
# Cluster 11 and cluster 14,  19,25,27 have high nfeature, express all markers and thought to be Junk cells
sc_data <- subset(sc_data, idents = c(11, 14,19,27),invert = TRUE)
dims_to_use = 20
sc_data = FindClusters(sc_data, resolution = 0.8) #also from Helsinki

#save umap
png("analysis/UMAP_0.5.png", res=300, width = 6*300, height = 5*300)
DimPlot(sc_data, reduction = "umap",pt.size = 0.2,
           label = T)&xlab("UMAP-1")&ylab("UMAP-2")&umap_theme
dev.off()

sc_data <- FindSubCluster(sc_data, graph.name = "ITG_snn", cluster = 19,
                           resolution = 0.1)
#sc_data <- FindSubCluster(sc_data, graph.name = "ITG_snn", cluster = 2,
  #                        resolution = 0.1)
png("analysis/UMAP_0.8_sub_19.png", res=300, width = 6*300, height = 5*300)
DimPlot(sc_data, reduction = "umap", group.by = "sub.cluster", label = TRUE)
dev.off()
saveRDS(sc_data,"data/final_seurat_object.rds")



DimPlot(sc_data)

#============================================
# 6- find markers 
#============================================
DefaultAssay(sc_data)<- "SCT"
Idents(sc_data)<- sc_data$sub.cluster
sc_data<- PrepSCTFindMarkers(sc_data)
markers <- FindAllMarkers(sc_data, only.pos = T,
                          min.pct = 0.25,
                          logfc.threshold = 0.25)

markers.top3 <- markers %>% group_by(cluster) %>% slice_head(n = 3)
dotplot <- DotPlot(sc_data, features = unique(markers.top5$gene)) +
  RotatedAxis() +
  ggtitle(paste0("top markers")) 
png("analysis/dot_plot_top_markers.png", res=300, width = 20*300, height = 8*300)
dotplot
dev.off()
write.csv(markers, "data/cluster_markers_res_0.8_sub.csv")
write.csv(markers.top10, "data/top_10_cluster_markers_res_0.8_sub.csv")

#==================================================
# 7- annotate
#==================================================

# annotate-----
levels(sc_data)
sc_data<- SetIdent(sc_data, value="sub.cluster")
cluster_annotations <- c(
  "0" = "CAP1",
  "1" = "Neutrophil",
  "2" = "IM",
  "3" = "GD T cells",
  "4" = "CD4 T cells",
  "5" = "DCs",
  "6" = "Basophils",
  "7" = "CD8 T cells",
  "8" = "AM",
  "9" = "Neutrophil",
  "10" = "B cells",
  "11" = "Vascular EC",
  "12" = "Treg",
  "13" = "Cycling",
  "14" = "ILC",
  "15" = "Arterial EC",
  "16" = "NK",
  "17" = "CAP2",
  "18" = "CD4 T cells",
  "19_2" = "mixed",
  "19_1" = "pDC",
  "19_0" = "RBC contamination",
  "20" = "AM",
  "21" = "IM",
  "22" = "Fibroblasts",
  "23" = "maDC",
  "24" = "Plasma cells",
  "25" = "Cycling"
)

sc_data <- RenameIdents(sc_data, cluster_annotations)
sc_data = AddMetaData(sc_data, sc_data@active.ident, col.name = "cell_types")

sc_data_final<- subset(sc_data, idents = c("mixed","RBC contamination"),
                       invert=T)
# plot
png("analysis/total_lung_UMAP.png", res=300,height = 300*6, width = 300*8)
DimPlot(sc_data_final,
        reduction="umap", label = T,
        pt.size = 0.4,
        label.size = 4)&ylab("UMAP2")&xlab("UMAP1")&umap_theme
dev.off()

#save annotated sample ----
saveRDS(sc_data_final,"data/annotated_sc_data_final.rds")



# final total dotplot----
features_use <- unique(markers.top3$gene)

p <- DotPlot(
  object = sc_data_final,
  features = features_use,
  group.by = "cell_types",
  cols = c("white", "#990F0F"),
  dot.scale = 6
) +
  RotatedAxis() +
  ggtitle("Top 3 markers per cell type") +
  theme(
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
    axis.title = element_blank(),
    axis.text.x = element_text(size = 16, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 15),
    strip.text = element_text(size = 14),
    legend.position = "right"
  )

png(
  filename = "analysis/DotPlot_total.png",
  res = 300,
  width = 14 * 300,
  height = 8 * 300
)

print(p)

dev.off()
