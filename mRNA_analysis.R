
library(DESeq2)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(ComplexHeatmap)
library(circlize)
library(clusterProfiler)
library(org.Mm.eg.db)library(tibble)
library(gtools)
library(sva)
wd<-"/170T/ouyi/database/ouyi_mRNA/GSE101872"
setwd(wd)
rawcount <- read.csv("counts_anno.xls",row.names = 1, sep = '\t', check.names = FALSE)
rawcount<-rawcount[rawcount$coding_type=="protein_coding",]
express_cpm<-read.csv("gene_fpkm.xls",row.names = 1, sep = '\t', check.names = FALSE)
batch<-c("batch1","batch1","batch1","batch1","batch2","batch1","batch4",
         "batch2","batch4","batch2","batch2","batch2","batch2","batch4",
         "batch2","batch3","batch3","batch2","batch4","batch3","batch3",
         "batch3","batch3","batch2","batch2","batch2","batch2","batch1")
total_batch<-c("batch1","batch1","batch1","batch1","batch2","batch1",
               "batch2","batch2","batch2","batch2","batch2",
               "batch2","batch3","batch3","batch2","batch3","batch3",
               "batch3","batch3","batch2","batch2","batch2","batch2","batch1")

rawcount_test<-rawcount
colnames(rawcount_test)[c(3,6,18,17,21,20)]<-c("FECD_NO_expansion1","FECD_NO_expansion2","FECD_NO_expansion3","FECD_NO_expansion4","FECD_NO_expansion5","FECD_NO_expansion6")
colnames(rawcount_test)[c(2,4,28,1,26,12,27,5,11,8,24,25,15,13,10,22,23,16)]<-c("FECD_with_expansion1","FECD_with_expansion2","FECD_with_expansion3","FECD_with_expansion4","FECD_with_expansion5","FECD_with_expansion6","FECD_with_expansion7","FECD_with_expansion8","FECD_with_expansion9","FECD_with_expansion10","FECD_with_expansion11","FECD_with_expansion12","FECD_with_expansion13","FECD_with_expansion14","FECD_with_expansion15","FECD_with_expansion16","FECD_with_expansion17","FECD_with_expansion18")
colnames(rawcount_test)[c(14,19,9,7)]<-c("Control1","Control2","Control3","Control4")
total_group<-c("FECD_with_expansion","FECD_with_expansion","FECD_NO_expansion","FECD_with_expansion" , "FECD_with_expansion",
               "FECD_NO_expansion", "FECD_with_expansion", "FECD_with_expansion",
               "FECD_with_expansion","FECD_with_expansion","FECD_with_expansion","FECD_with_expansion",
               "FECD_with_expansion" ,"FECD_NO_expansion" ,"FECD_NO_expansion","FECD_NO_expansion",
               "FECD_NO_expansion", "FECD_with_expansion" ,"FECD_with_expansion", "FECD_with_expansion", "FECD_with_expansion",
               "FECD_with_expansion" , "FECD_with_expansion" , "FECD_with_expansion")
rawcount_sample<-rawcount[c(1:6,8,10:13,15:18,20:28)]
exp2 = ComBat_seq(counts = as.matrix(rawcount_sample), batch=total_batch,group = total_group)
rawcount_final<-cbind(rawcount[c(14,19,9,7)],exp2)

#GSE112201
#colnames(rawcount)[c(3,6,18,17,21,20)]<-c("FECD_NO_expansion1","FECD_NO_expansion2","FECD_NO_expansion3","FECD_NO_expansion4","FECD_NO_expansion5","FECD_NO_expansion6")
#colnames(rawcount)[c(2,4,28,1,26,12,27,5,11,8,24,25,15,13,10,22,23,16)]<-c("FECD_with_expansion1","FECD_with_expansion2","FECD_with_expansion3","FECD_with_expansion4","FECD_with_expansion5","FECD_with_expansion6","FECD_with_expansion7","FECD_with_expansion8","FECD_with_expansion9","FECD_with_expansion10","FECD_with_expansion11","FECD_with_expansion12","FECD_with_expansion13","FECD_with_expansion14","FECD_with_expansion15","FECD_with_expansion16","FECD_with_expansion17","FECD_with_expansion18")
#colnames(rawcount)[c(14,19,9,7)]<-c("Control1","Control2","Control3","Control4")
#colnames(express_cpm)[c(3,6,18,17,21,20)]<-c("FECD_NO_expansion1","FECD_NO_expansion2","FECD_NO_expansion3","FECD_NO_expansion4","FECD_NO_expansion5","FECD_NO_expansion6")
#colnames(express_cpm)[c(2,4,28,1,26,12,27,5,11,8,24,25,15,13,10,22,23,16)]<-c("FECD_with_expansion1","FECD_with_expansion2","FECD_with_expansion3","FECD_with_expansion4","FECD_with_expansion5","FECD_with_expansion6","FECD_with_expansion7","FECD_with_expansion8","FECD_with_expansion9","FECD_with_expansion10","FECD_with_expansion11","FECD_with_expansion12","FECD_with_expansion13","FECD_with_expansion14","FECD_with_expansion15","FECD_with_expansion16","FECD_with_expansion17","FECD_with_expansion18")
#colnames(express_cpm)[c(14,19,9,7)]<-c("Control1","Control2","Control3","Control4")
#GSE101872
#colnames(rawcount)[1:7]<-c("FECD1","FECD2","FECD3","FECD4","FECD5","Control1","Control2")
#colnames(express_cpm)<-c("FECD1","FECD2","FECD3","FECD4","FECD5","Control1","Control2")

#GSE65991
#GSE150008
#colnames(rawcount)[1:6]<-c("MSC1","MSC2","MSC3","TGFB-MSC1","TGFB-MSC2","TGFB-MSC3")
#colnames(express_cpm)<-c("MSC1","MSC2","MSC3","TGFB-MSC1","TGFB-MSC2","TGFB-MSC3")


compare_list<-c("FECD_with_expansion_VS_Control","FECD_NO_expansion_VS_Control","FECD_with_expansion_VS_FECD_NO_expansion")
sample_group_list<-list(Control=c("2011-376_RNA115_control","2011-409_RNA136_control","2011-325_RNA84_control" ,"2011-305_RNA89_control"),FECD_with_expansion=c("2011-024_RNA16","2011-041_RNA15","6004_RNA19","2011-020_RNA10","2286_RNA90","2011-359_RNA100","4827_RNA102","2011-096_RNA111","2011-353_RNA112" ,"2011-313_RNA_120","2253_RNA27","2255_RNA28","2011-392_RNA124","2011-369_RNA121","2011-344_RNA114","2011-553_RNA183","2011-573_RNA193", "2011-395_RNA141"),FECD_NO_expansion=c("2011-038_RNA20","2011-291_RNA79","2011-398_RNA87","2011-395_RNA142","2011-492_RNA166","2011-491_RNA167"))

#compare_list<-c("DM_VS_Ctrl")
compare_list<-c("FECD_VS_Control")
#compare_list<-c("pHCEnC_VS_evHCEnC","HCEnC-21T_VS_evHCEnC","HCEC-12_VS_evHCEnC","HCEC-B4G12_VS_evHCEnC")
#compare_list<-c("hESCs-CECs_VS_hiPSCs-CECs")
select_col<-function(rawcount,Control,Exper){
  ctrl_col<-grep(Control,colnames(rawcount),ignore.case = TRUE)
  rawcount_sel<-rawcount[,-ctrl_col]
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
select_col_test<-function(rawcount,Control,Exper){
  exper_sample<-sample_group_list[[Exper]]
  exper_col<-rawcount[,exper_sample]

  express_sub<-cbind(control_col,exper_col)
  sample_num<-c(length(control_sample), length(exper_sample))
  Group = rep(c(Control, Exper), times = sample_num)
  rawcount_sel=cbind(control_col,exper_col)
  df_subset<-colnames(rawcount_sel)
  group_list=factor(Group,levels = c(Control,Exper))
  out<-list(a=group_list,b=rawcount_sel,c=df_subset,d=Group)
  return(out)
}
##differential analysis
log2FC<-1#0.5 or 0.25
deg_fun<-function(Control,Exper,rawcount,group_list){
  colData <- data.frame(row.names=colnames(rawcount),group_list=group_list)
  dds <- DESeqDataSetFromMatrix(countData = rawcount,colData = colData,design = ~ group_list)
  dds <- dds[rowSums(counts(dds) >= 10) >=  nrow(colData(dds))/2, ]
  dds2 <- DESeq(dds)
  tmp <- results(dds2,contrast=c("group_list",Exper,Control))
  DEG_DESeq2 <- as.data.frame(tmp[order(tmp$padj),])
  DEG_DESeq2 = na.omit(DEG_DESeq2)
  DEG_DESeq2$Change <- "Normal"
  loc_up <- intersect(which(DEG_DESeq2$log2FoldChange>log2FC),
                      which(DEG_DESeq2$padj<0.05))
  loc_down <- intersect(which(DEG_DESeq2$log2FoldChange< (-log2FC)),
                        which(DEG_DESeq2$padj<0.05))
  DEG_DESeq2$Change[loc_up] <- "Up"
  DEG_DESeq2$Change[loc_down] <- "Down"
  table(DEG_DESeq2$Change)
  DEG_DESeq2$Gene <- rownames(DEG_DESeq2)
  DEG_DESeq2 = na.omit(DEG_DESeq2)
  return(DEG_DESeq2)
}

##Volcano
volcano_fun<-function(DEG_DESeq2,legend_x,legend_y){
  data<-DEG_DESeq2
  up_label <- paste("Up (", sum(data$Change ==  "Up"), ")", sep = "")
  down_label<- paste("Down (", sum(data$Change == "Down"), ")", sep = "")
  NOT_label<-paste("Unchanged", sep = "")
  top_20 <- bind_rows(  
    data %>% filter(Change == 'Up')  %>% 
      top_n(n=10,wt=log2FoldChange),
    data %>%filter(Change == 'Down')  %>% 
      top_n(n=-10,wt=log2FoldChange)
  )
  data$Gene <- as.character(data$Gene)
  data$label <- ifelse(data$Gene %in% top_20[,8], data$Gene, "")
  p<-ggplot(data = data, aes(x = log2FoldChange, y = -log10(padj), color = Change)) +
    geom_point(alpha=0.4, size=4)+
    geom_vline(xintercept=c(-log2FC,log2FC),lty="dashed",col="black",lwd=0.5)+geom_hline(yintercept = -log10(0.05),lty="dashed",col="black",lwd=0.5)+
    labs(x="log2(fold change)",y="-log10(padj)")+theme_classic()+
    theme(panel.border = element_rect(colour = "black", fill=NA, size=0.5),
          axis.line =element_blank(),
          axis.text = element_text(size = 14), 
          axis.text.x = element_text(size = 14),
          axis.text.y = element_text(size = 14),
          axis.title = element_text(size = 14), 
          legend.text = element_text(size = 14), 
          legend.position = c(legend_x,legend_y),
          legend.title = element_blank())+
    scale_x_continuous(limits = c(-(max(data$log2FoldChange)+8), max(data$log2FoldChange)+8))+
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
heatmap_fun<-function(data,Control,Exper,df_subset,legend_max,legend_min){
  #data<-read.csv(paste(savewd,'/DEG_',Exper,'_VS_',Control,".csv",sep = ''),row.names = 1, check.names = FALSE)
  #express_cpm<-read.csv("gene_fpkm.xls",row.names = 1, sep = '\t', check.names = FALSE)
  express_cpm=express_cpm[,df_subset]
  express_cpm$id=rownames(express_cpm)
  express_cpm <- express_cpm[, c("id", setdiff(names(express_cpm), "id"))]
  express_cpm$id <- NULL
  data$Gene <- rownames(data)
  up_gene<-data[data$Change=="Up",]
  down_gene<-data[data$Change=="Down",]
  up10<-up_gene[order(-up_gene$log2FoldChange),][1:10,]
  down10<-down_gene[order(down_gene$log2FoldChange),][1:10,]
  top20<-bind_rows(up10,down10)
  choose_diff <- express_cpm[match(top20[,"Gene"], rownames(express_cpm)), ]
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
#  deg<-read.csv(paste(savewd,'/DEG_',Exper,'_VS_',Control,".csv",sep = ''),row.names = 1, check.names = FALSE)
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
                               pvalueCutoff = 1, qvalueCutoff = 1,use_internal_data = T)
  enrich.kegg.gene<-setReadable(enrich.kegg, OrgDb = orgdb, keyType="ENTREZID")
  kegg_result <- enrich.kegg.gene@result 
  kegg_result_sort <- kegg_result %>% arrange(pvalue)
  kegg_result_sort<-kegg_result_sort[which(kegg_result_sort$pvalue<0.05), ]
  return(kegg_result_sort)
}

outwd<-"/20TB/user13_projs/database/GSE101872"
for (i in compare_list){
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
  ##DEG list
  DEG_DESeq2<-deg_fun(Control,Exper,rawcount_sel,group_list)
  data<-DEG_DESeq2
  Change<-data[data$Change!="Normal",]
  Change <- cbind(Change$Gene,Change[,-ncol(Change)] )
  colnames(Change)[1]<-"Gene"
  rownames(Change) <- NULL
  write.csv(DEG_DESeq2,paste(savewd,"DEG_DESeq2.csv",sep = '/'),row.names = FALSE,quote = FALSE)
  write.csv(Change,paste(savewd,'/DEG_',Exper,'_VS_',Control,".csv",sep = ''),row.names = FALSE,quote = FALSE)
  deg<-read.csv(paste(savewd,'/DEG_',Exper,'_VS_',Control,".csv",sep = ''),row.names = 1, check.names = FALSE)
  ##volcano
  volcano_p<-volcano_fun(DEG_DESeq2,0.15,0.8)
  png(paste(staticimg,"/Volcano.png",sep = ""), width = 8, height =7.7, units = "in", res = 300) 
  print(volcano_p)  
  dev.off()  
  ##heatmap
  heatmap_p<-heatmap_fun(deg,Control,Exper,df_subset,2,-2)
  png(paste(staticimg,"/Heatmap.png",sep = ""), width = 12.5, height = 6.5, units = "in", res = 300) 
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
}

mRNA_boxplot<-rownames_to_column(express_cpm)
colnames(mRNA_boxplot)[1]<-"Gene"
write.csv(mRNA_boxplot,paste(outwd,"mRNA_boxplot.csv",sep = "/"),row.names = FALSE,quote = FALSE)


##Volcano
DEG_DESeq2<-read.csv("/20TB/user13_projs/database/GSE101872/FECD_VS_Control/DEG_DESeq2.csv", check.names = FALSE)
volcano_p<-volcano_fun_test(DEG_DESeq2,0.15,0.9)
png(paste(staticimg,"/Volcano.png",sep = ""), width = 8, height =7.7, units = "in", res = 300)  
print(volcano_p) 
dev.off()  # 

##heatmap
deg<-read.csv("/20TB/user13_projs/database/GSE110872/hESCs-CECs_VS_hiPSCs-CECs/DEG_hESCs-CECs_VS_hiPSCs-CECs.csv",row.names = 1, check.names = FALSE)
heatmap_p<-heatmap_fun(deg,Control,Exper,df_subset,2,-2)
png(paste(staticimg,"/Heatmap.png",sep = ""), width =5 , height = 6, units = "in", res = 300)  
print(heatmap_p)  
dev.off()





