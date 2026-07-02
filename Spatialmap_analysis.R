setwd("/20TB/user13_projs/database/spatial_map/demo_data/")
library(Seurat,lib.loc = "/home/user13/R/x86_64-redhat-linux-gnu-library/4.3")
library(SeuratData)
library(ggplot2)
library(patchwork)
library(dplyr)
dir<-c('/20TB/user13_projs/database/spatial_map/demo_data/GSE285060_matrix/control/c1/GSM8695916_c1_filtered_feature_bc_matrix.h5',
       '/20TB/user13_projs/database/spatial_map/demo_data/GSE285060_matrix/control/c2/GSM8695917_c2_filtered_feature_bc_matrix.h5',
       '/20TB/user13_projs/database/spatial_map/demo_data/GSE285060_matrix/control/c3/GSM8695918_c3_filtered_feature_bc_matrix.h5',
       '/20TB/user13_projs/database/spatial_map/demo_data/GSE285060_matrix/KC/e1/GSM8695919_e1_filtered_feature_bc_matrix.h5',
       '/20TB/user13_projs/database/spatial_map/demo_data/GSE285060_matrix/KC/e2/GSM8695920_e2_filtered_feature_bc_matrix.h5',
       '/20TB/user13_projs/database/spatial_map/demo_data/GSE285060_matrix/KC/e3/GSM8695921_e3_filtered_feature_bc_matrix.h5',
       '/20TB/user13_projs/database/spatial_map/demo_data/GSE285060_matrix/KC/e4/GSM8695922_e4_filtered_feature_bc_matrix.h5',
       '/20TB/user13_projs/database/spatial_map/demo_data/GSE285060_matrix/KC/e5/GSM8695923_e5_filtered_feature_bc_matrix.h5'
)
position_list<-c('/20TB/user13_projs/database/spatial_map/demo_data/GSE285060_matrix/control/c1/tissue_positions_list.csv',
                 '/20TB/user13_projs/database/spatial_map/demo_data/GSE285060_matrix/control/c2/tissue_positions_list.csv',
                 '/20TB/user13_projs/database/spatial_map/demo_data/GSE285060_matrix/control/c3/tissue_positions_list.csv',
                 '/20TB/user13_projs/database/spatial_map/demo_data/GSE285060_matrix/KC/e1/tissue_positions_list.csv',
                 '/20TB/user13_projs/database/spatial_map/demo_data/GSE285060_matrix/KC/e2/tissue_positions_list.csv',
                 '/20TB/user13_projs/database/spatial_map/demo_data/GSE285060_matrix/KC/e3/tissue_positions_list.csv',
                 '/20TB/user13_projs/database/spatial_map/demo_data/GSE285060_matrix/KC/e4/tissue_positions.csv',
                 '/20TB/user13_projs/database/spatial_map/demo_data/GSE285060_matrix/KC/e5/tissue_positions.csv'
)
data_list <- list()
for(i in 1:length(dir)){
  data_list[[i]] <-Read10X_h5(dir[i])
  tissue_position<-read.csv(position_list[i], header = FALSE, row.names = 1)
  colnames(tissue_position)<-c("in_tissue","array_row","array_col","pxl_row_in_fullres","pxl_col_in_fullres")
  spatial_coords <- tissue_positions[tissue_positions$in_tissue == 1, c("pxl_row_in_fullres", "pxl_col_in_fullres")]
  colnames(spatial_coords) <- c("imagerow", "imagecol") 
  
}
names(data_list) = c('Ctrl1','Ctrl2','Ctrl3','KC1','KC2','KC3','KC4','KC5')

# create seuratobject
seurat_list <- lapply(names(data_list), function(name) {
  CreateSeuratObject(
    counts = data_list[[name]],
    project = name,
    min.cells = 3,  
    min.features = 100 
  )
})
names(seurat_list) <- names(data_list)

seurat_list <- lapply(seurat_list, function(obj) {
  obj <- NormalizeData(obj)
  FindVariableFeatures(obj, nfeatures = 2000)
})

anchors <- FindIntegrationAnchors(
  object.list = seurat_list,
  dims = 1:30,
  reduction = "rpca"  # 使用RPCA方法
)

integrated_seurat <- IntegrateData(
  anchorset = anchors,
  dims = 1:30
)

integrated_seurat <- ScaleData(integrated_seurat)
integrated_seurat <- RunPCA(integrated_seurat, npcs = 50)
integrated_seurat <- RunUMAP(integrated_seurat, dims = 1:30)
DimPlot(integrated_seurat, group.by = "orig.ident")

