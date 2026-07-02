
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


#test
# rds_path <- "/Volumes/joker/眼科数据/Human/20221117.KCN.SCENIC.rds"
# image_folder <- "/Volumes/joker/眼科数据/group_tempimg/20221117.KCN.SCENIC.rds"

ob<- readRDS("/170T/datasharing/demo2/Singlecell.database/GSE182582/Group_PNAS2023.GSE182582.rds")
image_folder <- "/20TB/user9_projs/database/database_group/GSE182582"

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


#genes.txt
your_seurat <- ob
genes <- data.frame(symbol = rownames(your_seurat))  
gene_path <- file.path(image_folder,"genes.txt")
write.table(genes,gene_path, row.names = FALSE, col.names = FALSE, quote = FALSE)

#module2: Cell type statistics=============================================

library(openxlsx)
prop.table(table(Idents(ob)))
cell.prop <- as.data.frame(prop.table(table(Idents(ob))))
colnames(cell.prop) <- c("cluster", "prop")
num_rows<-nrow(cell.prop)
if(num_rows>12){
  num_rows <- nrow(cell.prop)
  colors_for_ob <- head(mycol2, num_rows)
  cell.prop$color <- colors_for_ob
  cell.prop <- cell.prop[order(-cell.prop$prop), ]

  library(openxlsx)
  write.xlsx(cell.prop, paste0(image_folder,"/pie.xlsx"))
}else{
  num_rows <- nrow(cell.prop)
  colors_for_ob <- head(mycol, num_rows)
  
  cell.prop$color <- colors_for_ob
  cell.prop <- cell.prop[order(-cell.prop$prop), ]
  library(openxlsx)
  write.xlsx(cell.prop, paste0(image_folder,"/pie.xlsx"))
}

cell.num <- as.data.frame(table(Idents(ob)))
colnames(cell.num) <- c("cluster","number")
cell.num$cluster <- factor(cell.num$cluster,levels= rev(cell.num$cluster))

num_rows<-nrow(cell.num)
if(num_rows>12){
  num_rows <- nrow(cell.num)
  colors_for_ob <- head(mycol2, num_rows)
  cell.num$color <- colors_for_ob
  cell.num <- cell.num[order(-cell.num$number), ]
  write.xlsx(cell.num, paste0(image_folder,"/bar.xlsx"))
}else{
  num_rows <- nrow(cell.num)
  colors_for_ob <- head(mycol, num_rows)
  cell.num$color <- colors_for_ob
  cell.num <- cell.num[order(-cell.num$number), ]
  write.xlsx(cell.num, paste0(image_folder,"/bar.xlsx"))
}



#module3: Cell type signature==============================================
Top.markers  <- FindAllMarkers(ob, only.pos = TRUE,  logfc.threshold = 0.25)
colnames(Top.markers)[6] <- "celltype"
Top.markers <- Top.markers[, c(6, 7, 2, 3, 4, 1, 5)] 
write.table(Top.markers, paste0(image_folder,"/Cell_type_signature.txt"), row.names = F, quote = F, sep = "\t") 

output_folder <- file.path(paste0(image_folder,"/","statistics"))
dir.create(output_folder, showWarnings = FALSE,recursive = TRUE)
write.csv(Top.markers, paste0(output_folder,"/All_topgene.csv"), row.names = F)
cell_types <- unique(Top.markers$celltype)

for (cell_type in cell_types) {
  cell_type_Top.markers <- subset(Top.markers, celltype == cell_type)
  file_name <- paste0(gsub("/", "_",cell_type), "_topgene.csv")
  file_path <- file.path(output_folder, file_name)
  write.csv(cell_type_Top.markers, file = file_path, row.names = FALSE)
}
result_row <- data.frame(web_post =gsub("/", "_", unique(Top.markers$celltype)), web_view =unique(Top.markers$celltype))
all_row <- data.frame(web_post = "All", web_view = "All", stringsAsFactors = FALSE)
celltype.df <- rbind(result_row, all_row)
write.csv(celltype.df, paste0(output_folder, "/celltype.csv"), row.names = FALSE)
