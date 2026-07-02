
library(Seurat)
library(ggplot2)
library(gridExtra)
library(png)
library(RColorBrewer)
library(openxlsx)

library(MAST)
library(clusterProfiler)
library(enrichplot)
library(org.Hs.eg.db)
library(org.Mm.eg.db)

args <- commandArgs(trailingOnly = TRUE)
rds_path <- args[1]
image_folder <- args[2]


ob<- readRDS("/170T/datasharing/demo2/Singlecell.database/GSE155683/Develpoment_GSE155683_integrated_score.rds")
image_folder <- "/20TB/user9_projs/database/database_group/GSE155683" #保存路径

ob <- readRDS(rds_path)
DefaultAssay(ob) <- "RNA"


mycol <- brewer.pal(12, 'Paired')
mycol2 <- colorRampPalette(mycol)(30)


if(length(unique(Idents(ob)))>12){
  # Data visualization
  p <- DimPlot(ob,reduction = "tsne",label = F,pt.size = 0.3,repel = T)+
    theme(axis.text = element_blank(),panel.border = element_rect(colour = "black", fill=NA, size=0.5),
          axis.ticks = element_blank(),axis.line =element_blank(),
          axis.title=element_text(size =14,colour = "black") )+
    scale_color_brewer(palette="Paired")+scale_color_manual(values = mycol2) +scale_fill_manual(values = mycol2)+NoLegend()
  LabelClusters(plot = p, id = 'ident', box = T, size = 5.5, alpha = 1, repel = T)
}else{
  # Data visualization
  p <- DimPlot(ob,reduction = "tsne",label = F,pt.size = 0.3,repel = T)+NoLegend()+
    theme(axis.text = element_blank(),panel.border = element_rect(colour = "black", fill=NA, size=0.5),
          axis.ticks = element_blank(),axis.line =element_blank(),
          axis.title=element_text(size =14,colour = "black") )+
    scale_color_brewer(palette="Paired") 
  LabelClusters(plot = p, id = 'ident', box = T, size = 5.5, alpha = 1, repel = T) + scale_fill_brewer(palette="Paired") 
}

ggsave(paste0(image_folder, "/tSNE_Cell type.png"), dpi = 300,width = 8, height = 8)



if(length(unique(ob$orig.ident))>12){
  p <- DimPlot(ob,reduction = "tsne",label = F,pt.size = 0.3, group.by = "orig.ident")+
    theme(axis.text = element_blank(),panel.border = element_rect(colour = "black", fill=NA, size=0.5),
          axis.ticks = element_blank(),axis.line =element_blank(),
          axis.title=element_text(size =14,colour = "black"),
          legend.text =element_text(size =14,colour = "black") ,legend.position = "bottom",legend.justification = "center",plot.title = element_blank() )+
    scale_color_brewer(palette="Paired")
  p+scale_color_manual(values = mycol2) +
    scale_fill_manual(values = mycol2)
  
  p <- p + theme(legend.position = "none")
}else{
  p <- DimPlot(ob,reduction = "tsne",label = F,pt.size = 0.3, group.by = "orig.ident")+
    theme(axis.text = element_blank(),panel.border = element_rect(colour = "black", fill=NA, size=0.5),
          axis.ticks = element_blank(),axis.line =element_blank(),
          axis.title=element_text(size =14,colour = "black"),
          legend.text =element_text(size =14,colour = "black") ,legend.position = "bottom",legend.justification = "center",plot.title = element_blank() )+
    scale_color_brewer(palette="Paired") 
  
  p <- p + theme(legend.position = "none")
}
ggsave(paste0(image_folder, "/tSNE_Sample.png"),dpi = 300,width = 8, height = 8)
legends <- unique(ob$orig.ident)
if (length(legends) > 12) {
  colors <- mycol2[1:length(legends)]
} else {
  colors <- mycol[1:length(legends)]
}

legend_color_df <- data.frame(legend = legends, color = colors[1:length(legends)])
write.xlsx(legend_color_df,paste0(image_folder, "/sample_color.xlsx"))


if(length(unique(ob$Developmental_stage))>12){
  p <- DimPlot(ob,reduction = "tsne",label = F,pt.size = 0.3, group.by = "Developmental_stage")+
    theme(axis.text = element_blank(),panel.border = element_rect(colour = "black", fill=NA, size=0.5),
          axis.ticks = element_blank(),axis.line =element_blank(),
          axis.title=element_text(size =14,colour = "black"),
          legend.text =element_text(size =14,colour = "black") ,legend.position = "bottom",legend.justification = "center",plot.title = element_blank() )+
    scale_color_brewer(palette="Paired") 
  p+scale_color_manual(values = mycol2) +
    scale_fill_manual(values = mycol2)
  
  p <- p + theme(legend.position = "none")
}else{
  p <- DimPlot(ob,reduction = "tsne",label = F,pt.size = 0.3, group.by = "Developmental_stage")+
    theme(axis.text = element_blank(),panel.border = element_rect(colour = "black", fill=NA, size=0.5),
          axis.ticks = element_blank(),axis.line =element_blank(),
          axis.title=element_text(size =14,colour = "black"),
          legend.text =element_text(size =14,colour = "black") ,legend.position = "bottom",legend.justification = "center",plot.title = element_blank() )+
    scale_color_brewer(palette="Paired") 
  
  p <- p + theme(legend.position = "none")
}
ggsave(paste0(image_folder, "/tSNE_Developmental_stage.png"),dpi = 300,width = 8, height = 8)


legends.group <- unique(ob$Developmental_stage)
if (length(legends.group) > 12) {
  colors <- mycol2[1:length(legends.group)]
} else {
  colors <- mycol[1:length(legends.group)]
}

legend_color_df <- data.frame(legend = legends.group, color = colors[1:length(legends.group)])
write.xlsx(legend_color_df,paste0(image_folder, "/group_color.xlsx"))





if(length(unique(Idents(ob)))>12){
  # Data visualization
  p <- DimPlot(ob,reduction = "umap",label = F,pt.size = 0.3,repel = T)+
    theme(axis.text = element_blank(),panel.border = element_rect(colour = "black", fill=NA, size=0.5),
          axis.ticks = element_blank(),axis.line =element_blank(),
          axis.title=element_text(size =14,colour = "black") )+
    scale_color_brewer(palette="Paired")+scale_color_manual(values = mycol2) +scale_fill_manual(values = mycol2)+NoLegend()
  LabelClusters(plot = p, id = 'ident', box = T, size = 5.5, alpha = 1, repel = T)
}else{
  # Data visualization
  p <- DimPlot(ob,reduction = "umap",label = F,pt.size = 0.3,repel = T)+NoLegend()+
    theme(axis.text = element_blank(),panel.border = element_rect(colour = "black", fill=NA, size=0.5),
          axis.ticks = element_blank(),axis.line =element_blank(),
          axis.title=element_text(size =14,colour = "black") )+
    scale_color_brewer(palette="Paired")
  
  LabelClusters(plot = p, id = 'ident', box = T, size = 5.5, alpha = 1, repel = T) + scale_fill_brewer(palette="Paired") 
}
ggsave(paste0(image_folder, "/UMAP_Cell type.png"), dpi = 300,width = 8, height = 8)




if(length(unique(ob$orig.ident))>12){
  p <- DimPlot(ob,reduction = "umap",label = F,pt.size = 0.3, group.by = "orig.ident")+
    theme(axis.text = element_blank(),panel.border = element_rect(colour = "black", fill=NA, size=0.5),
          axis.ticks = element_blank(),axis.line =element_blank(),
          axis.title=element_text(size =14,colour = "black"),
          legend.text =element_text(size =14,colour = "black") ,legend.position = "bottom",legend.justification = "center",plot.title = element_blank() )+
    scale_color_brewer(palette="Paired") 
  p+scale_color_manual(values = mycol2) +
    scale_fill_manual(values = mycol2)
  p <- p + theme(legend.position = "none")
}else{
  p <-DimPlot(ob,reduction = "umap",label = F,pt.size = 0.3, group.by = "orig.ident")+
    theme(axis.text = element_blank(),panel.border = element_rect(colour = "black", fill=NA, size=0.5),
          axis.ticks = element_blank(),axis.line =element_blank(),
          axis.title=element_text(size =14,colour = "black"),
          legend.text =element_text(size =14,colour = "black") ,legend.position = "bottom",legend.justification = "center",plot.title = element_blank() )+
    scale_color_brewer(palette="Paired")
  p <- p + theme(legend.position = "none")
}
ggsave(paste0(image_folder, "/UMAP_Sample.png"),dpi = 300,width = 8, height = 8)


if(length(unique(ob$Developmental_stage))>12){
  p <- DimPlot(ob,reduction = "umap",label = F,pt.size = 0.3, group.by = "Condition")+
    theme(axis.text = element_blank(),panel.border = element_rect(colour = "black", fill=NA, size=0.5),
          axis.ticks = element_blank(),axis.line =element_blank(),
          axis.title=element_text(size =14,colour = "black"),
          legend.text =element_text(size =14,colour = "black") ,legend.position = "bottom",legend.justification = "center",plot.title = element_blank() )+
    scale_color_brewer(palette="Paired") 
  p+scale_color_manual(values = mycol2) +
    scale_fill_manual(values = mycol2)
  
  p <- p + theme(legend.position = "none")
}else{
  p <- DimPlot(ob,reduction = "umap",label = F,pt.size = 0.3, group.by = "Developmental_stage")+
    theme(axis.text = element_blank(),panel.border = element_rect(colour = "black", fill=NA, size=0.5),
          axis.ticks = element_blank(),axis.line =element_blank(),
          axis.title=element_text(size =14,colour = "black"),
          legend.text =element_text(size =14,colour = "black") ,legend.position = "bottom",legend.justification = "center",plot.title = element_blank() )+
    scale_color_brewer(palette="Paired") 
  
  p <- p + theme(legend.position = "none")
}
ggsave(paste0(image_folder, "/UMAP_Developmental_stage.png"),dpi = 300,width = 8, height = 8)



your_seurat <- ob
genes <- data.frame(symbol = rownames(your_seurat))  
gene_path <- file.path(image_folder,"genes.txt")
write.table(genes,gene_path, row.names = FALSE, col.names = FALSE, quote = FALSE)

#module2: Cell type statistics=============================================

developmental_stages <- unique(ob@meta.data$Developmental_stage)
for (stage in developmental_stages) {
prop.table(table(Idents(ob)))
cell.prop <- as.data.frame(prop.table(table(Idents(ob)[ob$Developmental_stage %in% stage])))
colnames(cell.prop) <- c("cluster", "prop")
num_rows<-nrow(cell.prop)

if(num_rows>12){
  num_rows <- nrow(cell.prop)
  colors_for_ob <- head(mycol2, num_rows)
  cell.prop$color <- colors_for_ob
  cell.prop <- cell.prop[order(-cell.prop$prop), ]
  library(openxlsx)
  write.xlsx(cell.prop, paste0(image_folder,"/",stage,"_","pie.xlsx"))
}else{
  num_rows <- nrow(cell.prop)
  colors_for_ob <- head(mycol, num_rows)
  cell.prop$color <- colors_for_ob
  cell.prop <- cell.prop[order(-cell.prop$prop), ]
  write.xlsx(cell.prop, paste0(image_folder,"/",stage,"_","pie.xlsx"))
}

cell.num <- as.data.frame(table(Idents(ob)[ob$Developmental_stage %in% stage]))
colnames(cell.num) <- c("cluster","number")
cell.num$cluster <- factor(cell.num$cluster,levels= rev(cell.num$cluster))

num_rows<-nrow(cell.num)
if(num_rows>12){
  num_rows <- nrow(cell.num)
  colors_for_ob <- head(mycol2, num_rows)
  cell.num$color <- colors_for_ob
  cell.num <- cell.num[order(-cell.num$number), ]
  write.xlsx(cell.num, paste0(image_folder,"/",stage,"_","bar.xlsx"))
}else{
  num_rows <- nrow(cell.num)
  colors_for_ob <- head(mycol, num_rows)
  cell.num$color <- colors_for_ob
  cell.num <- cell.num[order(-cell.num$number), ]
  write.xlsx(cell.num, paste0(image_folder,"/",stage,"_","bar.xlsx"))
}}



#module3: Cell type signature ==============================================

output_folder <- file.path(paste0(image_folder,"/","statistics/across_celltypes"))
dir.create(output_folder, showWarnings = FALSE,recursive = TRUE)

developmental_stages <- unique(ob@meta.data$Developmental_stage)


for (stage in developmental_stages) {
  stage_directory <- file.path(paste0(output_folder,"/", stage))
  dir.create(stage_directory, showWarnings = FALSE,recursive = TRUE)
  subset_data <- subset(ob, subset = Developmental_stage %in% stage)
  top.markers <- FindAllMarkers(subset_data,  only.pos = TRUE,  logfc.threshold = 0.25)
  
  colnames(top.markers)[6] <- "celltype"
  top.markers <- top.markers[, c(6, 7, 2, 3, 4, 1, 5)] 
  cell_types <- unique(subset_data@meta.data$Cluster_name)
  for (cell_type in cell_types) {
    cell_type_markers <- subset(top.markers, subset = celltype %in% cell_type)
    marker_file <- file.path(stage_directory, paste0(gsub("/", "_",cell_type), "_topgene.csv"))
    write.csv(cell_type_markers, file = marker_file, row.names = FALSE)
    write.csv(top.markers, paste0(stage_directory,"/All_topgene.csv"), row.names = F)
  }
}

result_row <- data.frame(web_post =gsub("/", "_", unique(top.markers$celltype)), web_view =unique(top.markers$celltype))
all_row <- data.frame(web_post = "All", web_view = "All", stringsAsFactors = FALSE)
celltype.df <- rbind(result_row, all_row)
write.csv(celltype.df, paste0(output_folder, "/celltype.csv"), row.names = FALSE)

developmental.df<- data.frame(Developmental_stage=levels(ob@meta.data$Developmental_stage))
write.csv(developmental.df, paste0(output_folder,"/Developmental_stage.csv"), row.names = F)



#module4: DEG between group==============================================
ob$Celltype_group <- paste(ob$Cluster_name, ob$Developmental_stage, sep = "_") 
Idents(ob) <- ob$Celltype_group 
levels(Idents(ob))
dev_stages <- levels(ob$Developmental_stage)
n <- length(dev_stages)

unique(ob$Cluster_name)

all_groups_df <- data.frame()
for (i in 1:(n-1)) {
  current_stage <- dev_stages[i + 1]
  previous_stage <- dev_stages[i]
  print(current_stage)  
  print(previous_stage)
  output_folder <- file.path(paste0(image_folder,"/", "statistics/between_groups/", current_stage, " vs ", previous_stage))
  dir.create(output_folder, recursive = TRUE)
  print(output_folder)
  celltype.df <- data.frame(web_post = character(),
                            web_view = character(),
                            stringsAsFactors = FALSE)

  group_df <- data.frame(group = character(), stringsAsFactors = FALSE)
  marker_groups <- data.frame()

  for ( ci in sort(as.character(unique(ob@meta.data$Cluster_name))) ) { 
    cat("Processing cluster:", ci, "\n")
    ident.1 <- paste0(ci, "_", current_stage)
    ident.2 <- paste0(ci, "_", previous_stage)
    
    cells_in_ident.1 <- sum(Idents(ob) == ident.1)
    cells_in_ident.2 <- sum(Idents(ob) == ident.2)
    
    if (ident.1 %in% levels(Idents(ob)) && ident.2 %in% levels(Idents(ob)) && cells_in_ident.1 >= 3 && cells_in_ident.2 >= 3) {
      
      groups.marker <- FindMarkers(
        ob, logfc.threshold = 0.25, test.use = "MAST",
        only.pos = FALSE, 
        ident.1 = ident.1, ident.2 = ident.2
      )
      
      groups.marker$Gene <- rownames(groups.marker)
      groups.marker$Change <- ifelse(groups.marker$avg_log2FC > 0, "Up", "Down") 
      groups.marker$Celltype <- ci
      
      groups.marker <- groups.marker %>% filter(p_val < 0.05)
      groups.marker <- as.data.frame(groups.marker)
      groups.marker <- groups.marker %>% arrange(desc(avg_log2FC))
      
      new_order <- c("Celltype", "Gene", "Change", "avg_log2FC", "pct.1", "pct.2", "p_val", "p_val_adj")
      groups.marker <- groups.marker[, new_order]
      
      file_name <- gsub("/", "_", paste0(ci, '_DEG.csv'))
      print(file_name)
      file_path <- file.path(output_folder, file_name)
      print(file_path)
      write.csv(groups.marker, file = file_path, row.names = FALSE)

      marker_groups <- marker_groups %>% rbind(groups.marker) 
      
    } else {
      cat("Skipping cluster:", ci, "due to missing ident.1 or ident.2\n")
    }
  }
    write.csv(marker_groups, paste0(output_folder, "/All_DEG.csv"), row.names = FALSE)

    result_row <- data.frame(web_post =gsub("/", "_", unique(marker_groups$Celltype)), web_view =unique(marker_groups$Celltype))
    all_row <- data.frame(web_post = "All", web_view = "All", stringsAsFactors = FALSE)
    celltype.df <- rbind(result_row, all_row)
    write.csv(celltype.df, paste0(output_folder, "/celltype.csv"), row.names = FALSE)

    group_df <- data.frame(group = paste0(current_stage, " vs ", previous_stage))
    write.csv(group_df, file = file.path(output_folder, "group.csv"), row.names = FALSE)

    all_groups_df <- all_groups_df%>% rbind(group_df) 
}
write.csv(all_groups_df, file = file.path(paste0(image_folder,"/statistics/between_groups"), "group.csv"), row.names = FALSE)




#module5:GO/KEGG enrichment Human ###############################################################################

dev_stages <- levels(ob$Developmental_stage)
n <- length(dev_stages)

unique(ob$Cluster_name)
all_groups_df <- data.frame()
for (i in 1:(n-1)) {

  current_stage <- dev_stages[i + 1]
  previous_stage <- dev_stages[i]
  print(current_stage)  
  print(previous_stage)

output_folder <- file.path(paste0(image_folder,"/","enrichment/", current_stage, " vs ", previous_stage))
dir.create(output_folder, recursive = TRUE)

all_deg_file_path <- file.path(paste0(image_folder,"/statistics/between_groups/", current_stage, " vs ", previous_stage, "/All_DEG.csv"))
marker_groups <- read.csv(all_deg_file_path, header = TRUE, stringsAsFactors = FALSE)
marker_groups$celltype_change <- paste(marker_groups$Celltype,marker_groups$Change,sep = "_")

cell_types <- unique(marker_groups$Celltype)

celltype.df <- data.frame(web_post = character(),
                          web_view = character(),
                          stringsAsFactors = FALSE)
group_df <- data.frame(group = character(), stringsAsFactors = FALSE)


result_list <- list()
for (cell_type in cell_types) {
  up_genes <- marker_groups$Gene[grepl(paste0(cell_type, "_Up"), marker_groups$celltype_change)]
  down_genes <- marker_groups$Gene[grepl(paste0(cell_type, "_Down"), marker_groups$celltype_change)]
  up_genes_ensembl <- bitr(up_genes, fromType = "SYMBOL", toType = c("ENSEMBL", "ENTREZID"), OrgDb = "org.Hs.eg.db") #根据不同物种选择
  down_genes_ensembl <- bitr(down_genes, fromType = "SYMBOL", toType = c("ENSEMBL", "ENTREZID"), OrgDb = "org.Hs.eg.db")

  go_up_enrich <- enrichGO(gene = up_genes_ensembl$ENTREZID,
                           OrgDb = org.Hs.eg.db, 
                           ont = "ALL", 
                           pAdjustMethod = "BH", 
                           pvalueCutoff = 0.05, 
                           qvalueCutoff = 1,
                           readable = TRUE)
  kegg_up_enrich <- enrichKEGG(gene = up_genes_ensembl$ENTREZID,
                               organism  = "hsa",
                               keyType = "kegg",
                               pAdjustMethod = "BH",
                               pvalueCutoff = 0.05,
                               qvalueCutoff = 1,
                               use_internal_data=T)

  kegg_up_enrich <- setReadable(kegg_up_enrich, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  
  kegg_up_enrich <- as.data.frame(kegg_up_enrich)
  
  try({
    kegg_up_enrich$category <- NULL
    kegg_up_enrich$subcategory <- NULL
  }, silent = TRUE)
  

  go_down_enrich <- enrichGO(gene = down_genes_ensembl$ENTREZID,
                             OrgDb = org.Hs.eg.db, 
                             ont = "ALL", 
                             pAdjustMethod = "BH", 
                             pvalueCutoff = 0.05, 
                             qvalueCutoff = 1,
                             readable = TRUE)
  kegg_down_enrich <- enrichKEGG(gene = down_genes_ensembl$ENTREZID,
                                 organism  = "hsa",
                                 keyType = "kegg",
                                 pAdjustMethod = "BH",
                                 pvalueCutoff = 0.05,
                                 qvalueCutoff = 1,
                                 use_internal_data=T)
  kegg_down_enrich <- setReadable(kegg_down_enrich, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  kegg_down_enrich <- as.data.frame(kegg_down_enrich)
  
  try({
    kegg_down_enrich$category <- NULL
    kegg_down_enrich$subcategory <- NULL
  }, silent = TRUE)
  
  
  result_list[[cell_type]] <- list(go_up = go_up_enrich, kegg_up = kegg_up_enrich, go_down = go_down_enrich, kegg_down = kegg_down_enrich)
  write.csv(go_up_enrich, file = file.path(output_folder, paste0(gsub("/", "_",cell_type),"_GO_up_enrichment.csv")),row.names =FALSE)
  write.csv(kegg_up_enrich, file = file.path(output_folder, paste0(gsub("/", "_",cell_type), "_KEGG_up_enrichment.csv")),row.names =FALSE)
  write.csv(go_down_enrich, file = file.path(output_folder, paste0(gsub("/", "_",cell_type), "_GO_down_enrichment.csv")),row.names =FALSE)
  write.csv(kegg_down_enrich, file = file.path(output_folder, paste0(gsub("/", "_",cell_type), "_KEGG_down_enrichment.csv")),row.names =FALSE)
}


result_row <- data.frame(web_post =gsub("/", "_", unique(marker_groups$Celltype)), web_view =unique(marker_groups$Celltype))
all_row <- data.frame(web_post = "All", web_view = "All", stringsAsFactors = FALSE)
celltype.df <- rbind(result_row, all_row)
write.csv(celltype.df, paste0(output_folder, "/celltype.csv"), row.names = FALSE)

group_df <- data.frame(group = paste0(current_stage, " vs ", previous_stage))
write.csv(group_df, file = file.path(output_folder, "group.csv"), row.names = FALSE)
all_groups_df <- rbind(all_groups_df, group_df)
}
write.csv(all_groups_df, file = file.path(paste0(image_folder,"/","enrichment"), "group.csv"), row.names = FALSE)





