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

ob <- readRDS(rds_path)
DefaultAssay(ob) <- "RNA"

if(!dir.exists(image_folder)) {
  dir.create(image_folder, recursive = TRUE)
}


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


if(length(unique(ob$Condition))>12){
  p <- DimPlot(ob,reduction = "tsne",label = F,pt.size = 0.3, group.by = "Condition")+
    theme(axis.text = element_blank(),panel.border = element_rect(colour = "black", fill=NA, size=0.5),
          axis.ticks = element_blank(),axis.line =element_blank(),
          axis.title=element_text(size =14,colour = "black"),
          legend.text =element_text(size =14,colour = "black") ,legend.position = "bottom",legend.justification = "center",plot.title = element_blank() )+
    scale_color_brewer(palette="Paired") 
  p+scale_color_manual(values = mycol2) +
    scale_fill_manual(values = mycol2)
  
  p <- p + theme(legend.position = "none")
}else{
  p <- DimPlot(ob,reduction = "tsne",label = F,pt.size = 0.3, group.by = "Condition")+
    theme(axis.text = element_blank(),panel.border = element_rect(colour = "black", fill=NA, size=0.5),
          axis.ticks = element_blank(),axis.line =element_blank(),
          axis.title=element_text(size =14,colour = "black"),
          legend.text =element_text(size =14,colour = "black") ,legend.position = "bottom",legend.justification = "center",plot.title = element_blank() )+
    scale_color_brewer(palette="Paired") 
  
  p <- p + theme(legend.position = "none")
}
ggsave(paste0(image_folder, "/tSNE_group.png"),dpi = 300,width = 8, height = 8)

legends.group <- unique(ob$Condition)
if (length(legends.group) > 12) {
  colors <- mycol2[1:length(legends.group)]
} else {
  colors <- mycol[1:length(legends.group)]
}

legend_color_df <- data.frame(legend = legends.group, color = colors[1:length(legends.group)])
expected_order <- levels(ob$Condition)
legend_color_df <- legend_color_df[match(expected_order, legend_color_df$legend), ]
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


if(length(unique(ob$Condition))>12){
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
  p <- DimPlot(ob,reduction = "umap",label = F,pt.size = 0.3, group.by = "Condition")+
    theme(axis.text = element_blank(),panel.border = element_rect(colour = "black", fill=NA, size=0.5),
          axis.ticks = element_blank(),axis.line =element_blank(),
          axis.title=element_text(size =14,colour = "black"),
          legend.text =element_text(size =14,colour = "black") ,legend.position = "bottom",legend.justification = "center",plot.title = element_blank() )+
    scale_color_brewer(palette="Paired") 
  
  p <- p + theme(legend.position = "none")
}
ggsave(paste0(image_folder, "/UMAP_group.png"),dpi = 300,width = 8, height = 8)


your_seurat <- ob
genes <- data.frame(symbol = rownames(your_seurat)) 
gene_path <- file.path(image_folder,"genes.txt")
write.table(genes,gene_path, row.names = FALSE, col.names = FALSE, quote = FALSE)

#module2: Cell type statistics=============================================
library(openxlsx)
Conditions <- unique(ob@meta.data$Condition)

for (Condition in Conditions) {
  prop.table(table(Idents(ob)))
  cell.prop <- as.data.frame(prop.table(table(Idents(ob)[ob$Condition %in% Condition])))
  colnames(cell.prop) <- c("cluster", "prop")
  num_rows<-nrow(cell.prop)
  if(num_rows>12){
    num_rows <- nrow(cell.prop)
    colors_for_ob <- head(mycol2, num_rows)
    cell.prop$color <- colors_for_ob
    cell.prop <- cell.prop[order(-cell.prop$prop), ]
    library(openxlsx)
    write.xlsx(cell.prop, paste0(image_folder,"/",Condition,"_","pie.xlsx"))
  }else{
    num_rows <- nrow(cell.prop)
    colors_for_ob <- head(mycol, num_rows)
    cell.prop$color <- colors_for_ob
    cell.prop <- cell.prop[order(-cell.prop$prop), ]
    write.xlsx(cell.prop, paste0(image_folder,"/",Condition,"_","pie.xlsx"))
  }
  
  cell.num <- as.data.frame(table(Idents(ob)[ob$Condition %in% Condition]))
  colnames(cell.num) <- c("cluster","number")
  cell.num$cluster <- factor(cell.num$cluster,levels= rev(cell.num$cluster))
  
  num_rows<-nrow(cell.num)
  if(num_rows>12){
    num_rows <- nrow(cell.num)
    colors_for_ob <- head(mycol2, num_rows)
    
    cell.num$color <- colors_for_ob
    cell.num <- cell.num[order(-cell.num$number), ]
    write.xlsx(cell.num, paste0(image_folder,"/",Condition,"_","bar.xlsx"))
  }else{
    num_rows <- nrow(cell.num)
    colors_for_ob <- head(mycol, num_rows)
    cell.num$color <- colors_for_ob
    cell.num <- cell.num[order(-cell.num$number), ]
    write.xlsx(cell.num, paste0(image_folder,"/",Condition,"_","bar.xlsx"))
  }}


#module3: Cell type signature  ==============================================

output_folder <- file.path(paste0(image_folder,"/","statistics/across_celltypes"))
dir.create(output_folder, showWarnings = FALSE,recursive = TRUE)

Top.markers  <- FindAllMarkers(ob, only.pos = TRUE,  logfc.threshold = 0.25)
colnames(Top.markers)[6] <- "celltype"
Top.markers <- Top.markers[, c(6, 7, 2, 3, 4, 1, 5)] 
write.csv(Top.markers, paste0(output_folder,"/All_topgene.csv"), row.names = F)

cell_types <- unique(Top.markers$celltype)
for (cell_type in cell_types) {
  cell_type_Top.markers <- subset(Top.markers, celltype == cell_type)
  file_name <-  paste0(gsub("/", "_",cell_type), "_topgene.csv")
  file_path <- file.path(output_folder, file_name)
  write.csv(cell_type_Top.markers, file = file_path, row.names = FALSE)
}

result_row <- data.frame(web_post =gsub("/", "_", unique(Top.markers$celltype)), web_view =unique(Top.markers$celltype))
all_row <- data.frame(web_post = "All", web_view = "All", stringsAsFactors = FALSE)
celltype.df <- rbind(result_row, all_row)
write.csv(celltype.df, paste0(output_folder, "/celltype.csv"), row.names = FALSE)



#module4: DEG between group==============================================
output_folder <- file.path(paste0(image_folder,"/","statistics/between_groups"))
dir.create(output_folder, showWarnings = FALSE,recursive = TRUE)

ob$Celltype_group <- paste(ob$Cluster_name, ob$Condition, sep = "_")  
Idents(ob) <- ob$Celltype_group 
levels(Idents(ob))

group <-  data.frame(group=paste0(levels(ob$Condition)[2]," vs ",levels(ob$Condition)[1]))
write.csv(group, paste0(output_folder,"/group.csv"), row.names = F)

output_folder <- file.path(paste0(image_folder,"/","statistics/between_groups/",paste0(levels(ob$Condition)[2]," vs ",levels(ob$Condition)[1])))
dir.create(output_folder, showWarnings = FALSE,recursive = TRUE)

marker_groups=data.frame()
celltype.df <- data.frame(web_post = character(),
                          web_view = character(),
                          stringsAsFactors = FALSE)

for ( ci in sort(as.character(unique(ob@meta.data$Cluster_name))) ) { 
  cat("Processing cluster:", ci, "\n")

  ident.1 <- paste0(ci, "_", levels(ob$Condition)[2])
  ident.2 <- paste0(ci, "_", levels(ob$Condition)[1])
  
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

write.csv(marker_groups, paste0(output_folder,"/","All_DEG.csv"),row.names = FALSE)

result_row <- data.frame(web_post =gsub("/", "_", unique(marker_groups$Celltype)), web_view =unique(marker_groups$Celltype))
all_row <- data.frame(web_post = "All", web_view = "All", stringsAsFactors = FALSE)
celltype.df <- rbind(result_row, all_row)
write.csv(celltype.df, paste0(output_folder, "/celltype.csv"), row.names = FALSE)




#module5:GO/KEGG enrichment Mouse #####################################################################
output_folder <- file.path(paste0(image_folder,"/","enrichment"))
dir.create(output_folder,recursive = TRUE)
  

group <-  data.frame(group=paste0(levels(ob$Condition)[2]," vs ",levels(ob$Condition)[1])) 
write.csv(group, paste0(output_folder,"/group.csv"), row.names = F)

celltype.df <- data.frame(web_post = character(),
                          web_view = character(),
                          stringsAsFactors = FALSE)
result_row <- data.frame(web_post =gsub("/", "_", unique(marker_groups$Celltype)), web_view =unique(marker_groups$Celltype))
all_row <- data.frame(web_post = "All", web_view = "All", stringsAsFactors = FALSE)
celltype.df <- rbind(result_row, all_row)
write.csv(celltype.df, paste0(output_folder, "/celltype.csv"), row.names = FALSE)

output_folder <- file.path(paste0(image_folder,"/","enrichment/",paste0(levels(ob$Condition)[2]," vs ",levels(ob$Condition)[1])))
dir.create(output_folder, showWarnings = FALSE,recursive = TRUE)


marker_groups$celltype_change <- paste(marker_groups$Celltype,marker_groups$Change,sep = "_")

cell_types <- unique(marker_groups$Celltype)
result_list <- list()

for (cell_type in cell_types) {
  cat("Processing cluster:", cell_type, "\n")
  up_genes <- marker_groups$Gene[grepl(paste0(cell_type, "_Up"), marker_groups$celltype_change)]
  down_genes <- marker_groups$Gene[grepl(paste0(cell_type, "_Down"), marker_groups$celltype_change)]
  
  up_genes_ensembl <- bitr(up_genes, fromType = "SYMBOL", toType = c("ENSEMBL", "ENTREZID"), OrgDb = "org.Mm.eg.db") 
  down_genes_ensembl <- bitr(down_genes, fromType = "SYMBOL", toType = c("ENSEMBL", "ENTREZID"), OrgDb = "org.Mm.eg.db")
  
  go_up_enrich <- enrichGO(gene = up_genes_ensembl$ENTREZID,
                           OrgDb = org.Mm.eg.db, 
                           ont = "ALL", 
                           pAdjustMethod = "BH", 
                           pvalueCutoff = 0.05, 
                           qvalueCutoff = 1,
                           readable = TRUE)
  
  kegg_up_enrich <- enrichKEGG(gene = up_genes_ensembl$ENTREZID,
                               organism  = "mmu", 
                               keyType = "kegg",
                               pAdjustMethod = "BH",
                               pvalueCutoff = 0.05,
                               qvalueCutoff = 1
  )
  
  kegg_up_enrich <- setReadable(kegg_up_enrich, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
  kegg_up_enrich <- as.data.frame(kegg_up_enrich)
  
  try({
    kegg_up_enrich$category <- NULL
    kegg_up_enrich$subcategory <- NULL
  }, silent = TRUE)
  
  go_down_enrich <- enrichGO(gene = down_genes_ensembl$ENTREZID,
                             OrgDb = org.Mm.eg.db, 
                             ont = "ALL", 
                             pAdjustMethod = "BH", 
                             pvalueCutoff = 0.05, 
                             qvalueCutoff = 1,
                             readable = TRUE)
  kegg_down_enrich <- enrichKEGG(gene = down_genes_ensembl$ENTREZID,
                                 organism  = "mmu",
                                 keyType = "kegg",
                                 pAdjustMethod = "BH",
                                 pvalueCutoff = 0.05,
                                 qvalueCutoff = 1)
  
  kegg_down_enrich <- setReadable(kegg_down_enrich, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
  
  kegg_down_enrich <- as.data.frame(kegg_down_enrich)
  
  try({
    kegg_down_enrich$category <- NULL
    kegg_down_enrich$subcategory <- NULL
  }, silent = TRUE)
  
  cell_type <- gsub("/", "_", cell_type)
  write.csv(go_up_enrich, file = file.path(output_folder, paste0(cell_type,"_GO_up_enrichment.csv")),row.names =FALSE)
  write.csv(kegg_up_enrich, file = file.path(output_folder, paste0(cell_type, "_KEGG_up_enrichment.csv")),row.names =FALSE)
  write.csv(go_down_enrich, file = file.path(output_folder, paste0(cell_type, "_GO_down_enrichment.csv")),row.names =FALSE)
  write.csv(kegg_down_enrich, file = file.path(output_folder, paste0(cell_type, "_KEGG_down_enrichment.csv")),row.names =FALSE)
}
   


