library(readxl)
library(limma)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(ComplexHeatmap)
library(circlize)
library(clusterProfiler)
library(org.Mm.eg.db)
library(org.Hs.eg.db)
library(tibble)
library(gtools)
library(edgeR)
#library(sva)

proj_num<-"GSE38190"
wd<-paste("/20TB/user14_projs/database/assay_RNA_limma/",proj_num,sep = "")
setwd(wd)
rawcount <- read_xlsx("GSE38190-counts.xlsx")
colnames(rawcount)<-c("id","Conjunctiva_1","Conjunctiva_2","Conjunctiva_3",
                      "Cornea_1","Cornea_2","Cornea_3","Conjunctiva_4",
                      "Limbus_1","Limbus_2","Limbus_3","Limbus_4")
rawcount<-na.omit(rawcount)
rawcount<-column_to_rownames(rawcount, "id")
##group information
compare_list<-c("Cornea_VS_Conjunctiva","Limbus_VS_Conjunctiva","Limbus_VS_Cornea")
sample_group_list<-list(Cornea=c("Cornea_1","Cornea_2","Cornea_3"),
                        Limbus=c("Limbus_1","Limbus_2","Limbus_3","Limbus_4"),
                        Conjunctiva=c("Conjunctiva_1","Conjunctiva_2","Conjunctiva_3","Conjunctiva_4"))
select_col<-function(rawcount,Control,Exper){
  ctrl_col<-grep(Control,colnames(rawcount),ignore.case = TRUE)
  rawcount_del<-rawcount[,-ctrl_col]
  case_col<-grep(Exper,colnames(rawcount[,-ctrl_col]),ignore.case = TRUE)
  ctrl_col_sel<- rawcount[,ctrl_col][,mixedsort(names(rawcount[,ctrl_col]))]
  case_col_sel<- rawcount_del[,case_col][,mixedsort(names(rawcount_del[,case_col]))]
  rawcount_sel=cbind(ctrl_col_sel,case_col_sel)
  df_subset<-colnames(rawcount_sel)
  
  sample_num<-c(length(ctrl_col), length(case_col))
  Group = rep(c(Control, Exper), times = sample_num)
  group_list=factor(Group,levels = c(Control,Exper))
  table(group_list)
  out<-list(a=group_list,b=rawcount_sel,c=df_subset,d=Group)
  return(out)
}
deg_fun<-function(Control,Exper,rawcount_sel,Group){
  design <- model.matrix(~0 + factor(Group))
  colnames(design) = levels(factor(Group))
  rownames(design) = colnames(rawcount_sel)
  dge <- DGEList(counts = rawcount_sel)
  keep <- filterByExpr(dge)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge)
  v <- voom(dge, design, plot = TRUE, normalize = "quantile")
  fit <- lmFit(v, design)
  con <- gsub("_VS_","-",i)
  cont.matrix <- makeContrasts(contrasts = c(con), levels = design)
  fit2 <- contrasts.fit(fit, cont.matrix)
  fit2 <- eBayes(fit2)
  tempOutput <- topTable(fit2, coef = con, n = Inf)
  DEG_limma_voom <- na.omit(tempOutput)
  DEG_limma_voom$Change <- "Normal"
  loc_up <- intersect(which(DEG_limma_voom$logFC> 1),
                      which(DEG_limma_voom$P.Value<0.05))
  loc_down <- intersect(which(DEG_limma_voom$logFC< -1),
                        which(DEG_limma_voom$P.Value<0.05))
  DEG_limma_voom$Change[loc_up] <- "Up"
  DEG_limma_voom$Change[loc_down] <- "Down"
  table(DEG_limma_voom$Change)
  DEG_limma_voom$Gene <- rownames(DEG_limma_voom)
  DEG_limma_voom = na.omit(DEG_limma_voom)
  express_quanti<-data.frame(v)
  return(list(DEG_limma_voom,express_quanti))
}
##volcano
volcano_fun<-function(DEG,legend_x,legend_y){
  data<-DEG
  up_label <- paste("Up (", sum(data$Change ==  "Up"), ")", sep = "")
  down_label<- paste("Down (", sum(data$Change == "Down"), ")", sep = "")
  NOT_label<-paste("Unchanged", sep = "")
  
  top_20 <- bind_rows(  
    data %>% filter(Change == 'Up')  %>% 
      top_n(n=10,wt=logFC),
    data %>%filter(Change == 'Down')  %>% 
      top_n(n=-10,wt=logFC)
  )
  data$Gene <- as.character(data$Gene)
  data$label <- ifelse(data$Gene %in% top_20[,8], data$Gene, "")
  p<-ggplot(data = data, aes(x = logFC, y = -log10(P.Value), color = Change)) +
    geom_point(alpha=0.4, size=4)+
    geom_vline(xintercept=c(-1,1),lty="dashed",col="black",lwd=0.5)+geom_hline(yintercept = -log10(0.05),lty="dashed",col="black",lwd=0.5)+
    labs(x="log(fold change)",y="-log10(pvalue)")+theme_classic()+
    theme(panel.border = element_rect(colour = "black", fill=NA, size=0.5),
          axis.line =element_blank(),
          axis.text = element_text(size = 14), 
          axis.text.x = element_text(size = 14),
          axis.text.y = element_text(size = 14),
          axis.title = element_text(size = 14), 
          legend.text = element_text(size = 14), 
          legend.position = c(legend_x,legend_y),
          legend.title = element_blank())+
    scale_x_continuous(limits = c(-(max(data$logFC)+8), max(data$logFC)+8))+
    geom_label_repel(
      data = data,
      aes(label = label),
      size = 4,
      box.padding = unit(0.8, "lines"),
      point.padding = unit(0.8, "lines"),
      segment.color = "black",
      show.legend = FALSE, max.overlaps= Inf)+
    scale_color_manual(values=c("red", "grey","blue"), 
                       breaks = c("Up", "Normal", "Down"),
                       labels = c(up_label,  NOT_label, down_label))
  return(p)
}
##heatmap
heatmap_fun<-function(data,express,Control,Exper,df_subset,legend_max,legend_min){
  express=express[,df_subset]
  express$id=rownames(express)
  express <- express[, c("id", setdiff(names(express), "id"))]
  express$id <- NULL
  data$Gene <- rownames(data)
  up_gene<-data[data$Change=="Up",]
  down_gene<-data[data$Change=="Down",]
  up10<-up_gene[order(-up_gene$logFoldChange),][1:10,]
  down10<-down_gene[order(down_gene$logFoldChange),][1:10,]
  top20<-bind_rows(up10,down10)
  choose_diff <- express[match(top20[,"Gene"], rownames(express)), ]
  sort_merge_data<-as.matrix(choose_diff)
  data <- sort_merge_data
  exp <- apply(data, 1, scale)
  rownames(exp) <- colnames(data)
  exp <- t(exp)
  groupcolor<-c("#4D93F7","#EEAD0E")
  names(groupcolor) <- c(Control,Exper)
  col_fun <- colorRamp2(c(legend_min, 0, legend_max), c("navy", "white", "firebrick2"))
  lgd1 = HeatmapAnnotation(Group = factor(Group,levels = c(Control,Exper)),annotation_legend_param = list(Group = list(nrow = 1)), col = list(Group = groupcolor))
  ht_list <- Heatmap(exp, 
                     name = "Expression", 
                     border = "white",
                     col = col_fun,
                     rect_gp = gpar(col = "white", lwd = 1),  
                     width = ncol(exp)*unit(10, "mm"), 
                     height = nrow(exp)*unit(5, "mm"),
                     column_order = colnames(exp),row_order = rownames(exp),
                     top_annotation = lgd1, heatmap_legend_param = list(direction = "horizontal"),column_names_rot = 45) 
  p<-draw(ht_list, merge_legend = TRUE, heatmap_legend_side = "top", annotation_legend_side = "top")
  return(p)
}
##GO
GO_fun<-function(deg,orgdb,up_down){
  deg$genenames<-rownames(deg)
  if(up_down=="up"){
    deg.list <- deg[deg$Change == 'Up',"genenames"]
  }else if(up_down=="down"){
    deg.list <- deg[deg$Change == 'Down',"genenames"]
  }
  enrich.go.ALL <- enrichGO(gene = deg.list,
                            OrgDb = orgdb,
                            keyType = "SYMBOL",
                            ont = "ALL",
                            #universe = deg$row,
                            qvalueCutoff = 1,pvalueCutoff = 1)
  enrich.go.ALL<-data.frame(enrich.go.ALL)
  enrich.go.ALL$Description <- paste(toupper(substring(enrich.go.ALL$Description, 1, 1)), substring(enrich.go.ALL$Description, 2, nchar(enrich.go.ALL$Description)), sep = "")
  enrich.go.ALL_sort <- enrich.go.ALL %>% arrange(pvalue)
  enrich.go.ALL_sort<-enrich.go.ALL_sort[which(enrich.go.ALL_sort$pvalue<0.05), ]
  return(enrich.go.ALL_sort)
}
##KEGG
KEGG_fun<-function(deg,orgdb,up_down,organ){
  #  deg<-read.csv(paste(savewd,'/DEG_',Exper,'_VS_',Control,".csv",sep = ''),row.names = 1, check.names = FALSE)
  deg$genenames<-rownames(deg)
  if(up_down=="up"){
    deg.list <- deg[deg$Change == 'Up',"genenames"]
  }else if(up_down=="down"){
    deg.list <- deg[deg$Change == 'Down',"genenames"]
  }
  enrich.entrez_id <- mapIds(x =orgdb ,
                             keys = deg.list,
                             keytype = "SYMBOL",
                             column = "ENTREZID")
  enrich.kegg <- enrichKEGG(gene = enrich.entrez_id,
                            organism = organ,
                            keyType = "kegg",
                            pAdjustMethod = "BH",
                            pvalueCutoff = 1, qvalueCutoff = 1)
  enrich.kegg.gene<-setReadable(enrich.kegg, OrgDb = orgdb, keyType="ENTREZID")
  kegg_result <- enrich.kegg.gene@result 
  kegg_result_sort <- kegg_result %>% arrange(pvalue)
  kegg_result_sort<-kegg_result_sort[which(kegg_result_sort$pvalue<0.05), ]
  return(kegg_result_sort)
}

####save path####
outwd<-wd
logFC<-1
i="Limbus_VS_Cornea"
Exper<-strsplit(i,"_VS_")[[1]][1]
Control<-strsplit(i,"_VS_")[[1]][2]
savewd<-paste(outwd,i,sep = "/")
staticimg <- file.path(savewd, "staticimg")
if (!file.exists(staticimg)) {
  dir.create(staticimg,recursive = TRUE)
  print(paste("staticimg文件夹", staticimg, "已创建"))
} else {
  print(paste("staticimg文件夹", staticimg, "已存在"))
}
result_list<-select_col(rawcount,Control,Exper)
group_list<-result_list[[1]]
rawcount_sel<-result_list[[2]]
df_subset<-result_list[[3]]
Group<-result_list[[4]]
#deg_result<-deg_fun(Control,Exper,logFC,rawcount_sel,Group)
deg_result<-list(DEG_limma_voom,express_quanti)
DEG<-deg_result[[1]]
data<-DEG
Change<-data[data$Change!="Normal",]
Change <- cbind(Change$Gene,Change[,-ncol(Change)] )
colnames(Change)[1]<-"Gene"
rownames(Change) <- NULL
Change_sub<-Change[,c("Gene","logFC","AveExpr","P.Value","adj.P.Val","Change")]
colnames(Change_sub)<-c("Gene","logFoldChange","AverageExpression","pvalue","padj","Change")
write.csv(DEG,paste(savewd,"DEG_limma.csv",sep = '/'),row.names = FALSE,quote = FALSE)
write.csv(Change_sub,paste(savewd,'/DEG_',Exper,'_VS_',Control,".csv",sep = ''),row.names = FALSE,quote = FALSE)
###volcano
DEG<-read.csv(paste(savewd,"DEG_limma.csv",sep = '/'),check.names = FALSE)
volcano_p<-volcano_fun(DEG,0.8,0.9)
png(paste(staticimg,"/Volcano.png",sep = ""), width = 9, height =8.7, units = "in", res = 300)  
print(volcano_p)  
dev.off()
##heatmap
deg<-read.csv(paste(savewd,'/DEG_',Exper,'_VS_',Control,".csv",sep = ''),row.names = 1, check.names = FALSE)
express_quanti<-deg_result[[2]]
#colnames(express_quanti)<-gsub("\\.","-",colnames(express_quanti))
heatmap_p<-heatmap_fun(deg,express_quanti,Control,Exper,df_subset,2,-2)
png(paste(staticimg,"/Heatmap.png",sep = ""), width =7, height = 7, units = "in", res = 300) 
print(heatmap_p)  
dev.off()
##GO enrichment
GO_up<-GO_fun(deg,org.Hs.eg.db,"up")
write.csv(GO_up,paste(savewd,"GO_up.csv",sep = "/"),row.names = FALSE)
GO_down<-GO_fun(deg,org.Hs.eg.db,"down")
write.csv(GO_down,paste(savewd,"GO_down.csv",sep = "/"),row.names = FALSE)
##KEGG enrichment
KEGG_up<-KEGG_fun(deg,org.Hs.eg.db,"up","hsa")
write.csv(KEGG_up,paste(savewd,"KEGG_up.csv",sep = "/"),row.names = FALSE)
KEGG_down<-KEGG_fun(deg,org.Hs.eg.db,"down","hsa")
write.csv(KEGG_down,paste(savewd,"KEGG_down.csv",sep = "/"),row.names = FALSE)

