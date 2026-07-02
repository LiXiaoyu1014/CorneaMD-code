setwd("/20TB/user13_projs/database/proteomics")
#volcano
volcano_fun<-function(dep_list,legend_x,legend_y){
  data<-dep_list
  up_label <- paste("Up (", sum(data$Change ==  "Up"), ")", sep = "")
  down_label<- paste("Down (", sum(data$Change == "Down"), ")", sep = "")
  NOT_label<-paste("Unchanged", sep = "")
  
  top_20 <- bind_rows(  
    data %>% filter(Change == 'Up')  %>% 
      top_n(n=10,wt=log2FoldChange),
    data %>%filter(Change == 'Down')  %>% 
      top_n(n=-10,wt=log2FoldChange)
  )
  data$UniprotID <- as.character(data$UniprotID)
  data$label <- ifelse(data$UniprotID %in% top_20[,1], data$UniprotID, "")
  p<-ggplot(data = data, aes(x = log2FoldChange, y = -log10(pvalue), color = Change)) +
    geom_point(alpha=0.4, size=4)+
    geom_vline(xintercept=c(-log2FC,log2FC),lty="dashed",col="black",lwd=0.5)+geom_hline(yintercept = -log10(0.05),lty="dashed",col="black",lwd=0.5)+
    labs(x="log2(fold change)",y="-log10(pvalue)")+theme_classic()+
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
#heatmap
heatmap_fun<-function(data,Control,Exper,df_subset,legend_max,legend_min){
  count_sub=count[,c("UniprotID",df_subset)]
  up_gene<-data[data$Change=="Up",]
  down_gene<-data[data$Change=="Down",]
  up10<-up_gene[order(-up_gene$log2FoldChange),][1:10,]
  down10<-down_gene[order(down_gene$log2FoldChange),][1:10,]
  top20<-bind_rows(up10,down10)
  choose_diff <- count_sub[match(top20[,"UniprotID"], count_sub$UniprotID), ]
  choose_diff<-na.omit(choose_diff)
  rownames(choose_diff)<-choose_diff$UniprotID
  choose_diff<-choose_diff[,-1]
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
#GO enrichment
GO_fun<-function(deg,orgdb,up_down){
  if(up_down=="up"){
    deg.list <- deg[deg$Change == 'Up',"geneid"]
  }else if(up_down=="down"){
    deg.list <- deg[deg$Change == 'Down',"geneid"]
  }
  enrich.go.ALL <- enrichGO(gene = deg.list,
                            OrgDb = orgdb,##根据物种不同选择不同的库
                            keyType = "ENTREZID",
                            ont = "ALL",
                            qvalueCutoff = 1,pvalueCutoff = 1,
                            readable = T)
  enrich.go.ALL<-data.frame(enrich.go.ALL)
  enrich.go.ALL$Description <- paste(toupper(substring(enrich.go.ALL$Description, 1, 1)), substring(enrich.go.ALL$Description, 2, nchar(enrich.go.ALL$Description)), sep = "")
  enrich.go.ALL_sort <- enrich.go.ALL %>% arrange(pvalue)
  enrich.go.ALL_sort<-enrich.go.ALL_sort[which(enrich.go.ALL_sort$pvalue<0.05), ]
  return(enrich.go.ALL_sort)
}
#KEGG enrichment
KEGG_fun<-function(deg,orgdb,up_down,organ){
  if(up_down=="up"){
    deg.list <- deg[deg$Change == 'Up',"geneid"]
  }else if(up_down=="down"){
    deg.list <- deg[deg$Change == 'Down',"geneid"]
  }
  enrich.kegg <- enrichKEGG(gene = deg.list,
                            organism = organ,
                            keyType = "kegg",
                            pAdjustMethod = "BH",
                            pvalueCutoff = 1, qvalueCutoff = 1,use_internal_data = F)
  enrich.kegg.gene<-setReadable(enrich.kegg, OrgDb = orgdb, keyType="ENTREZID")
  kegg_result <- enrich.kegg.gene@result ##将富集分析的结果提取出来
  kegg_result_sort <- kegg_result %>% arrange(pvalue)
  kegg_result_sort<-kegg_result_sort[which(kegg_result_sort$pvalue<0.05), ]
  return(kegg_result_sort)
}

dataset="PMC6857467"
sample_group_list<-list(DN=c("DonorON1","DonorON3","DonorON5","DonorON8","DonorON9"),
                        KCN=c("KCNKCN2", "KCNKCN8","KCNKCN9","KCNKCN10","KCNKCN12"))
compare_list<-c("KCN_VS_DN")
outwd<-paste("/20TB/user13_projs/database/proteomics/result",dataset,sep = "/")
species<-"human"#/mouse
if (species=="human") {
  library(org.Hs.eg.db)
  orgdb<-"org.Hs.eg.db"
  kegg_tag<-"hsa"
}else{
  library(org.Mm.eg.db)
  orgdb<-"org.Mm.eg.db"
  kegg_tag<-"mmu"
}

#input protein counts
count<-read.csv(paste(outwd,"protein_counts.csv",sep = "/"))
count<-count[,c(2:14)]
colnames(count)<-c("GeneSymbol","GeneID","Description","DonorON1","DonorON3","DonorON5","DonorON8","DonorON9","KCNKCN2",
                   "KCNKCN8","KCNKCN9","KCNKCN10","KCNKCN12")
count_Uniprot<-bitr(count$GeneSymbol,fromType = "SYMBOL",toType = "UNIPROT", OrgDb = org.Hs.eg.db)
count_Uniprot <- count_Uniprot[!duplicated(count_Uniprot$SYMBOL),]
count_sub<-count[match(count_Uniprot$SYMBOL,count$GeneSymbol),]
count_sub$UniprotID<-count_Uniprot$UNIPROT
count<-count_sub
write.table(count,"/20TB/user13_projs/database/proteomics/result/PMC6857467/protein_counts_new.csv",quote = F,sep = "\t")
count<-read.csv("/20TB/user13_projs/database/proteomics/result/PMC6857467/protein_counts_new.csv")

library(clusterProfiler)
log2FC<-0.25
for (i in compare_list) {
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
  dep<-read.csv(paste(outwd,"/",i,"/DEP_",i,".csv",sep = ""))[,c(1:5)]
  dep$Change<-ifelse(dep$p.value<0.05 & dep$Log2..Fold.change.>log2FC,"Up",ifelse(dep$p.value<0.05 & dep$Log2..Fold.change. < -log2FC,"Down","Normal"))
  UniprotID<-bitr(dep$GeneSymbol.x,fromType = "SYMBOL",toType = "UNIPROT", OrgDb = org.Hs.eg.db)
  UniprotID <- UniprotID[!duplicated(UniprotID$SYMBOL),]
  dep_sub<-dep[match(UniprotID$SYMBOL,dep$GeneSymbol.x),]
  dep_sub$UniprotID<-UniprotID$UNIPROT
  dep_new<-dep_sub[,c(7,1,3,5,4,6)]
  colnames(dep_new)<-c("UniprotID","Gene","Protein name","log2FoldChange","pvalue","Change")
  dep_0.05<-dep_new[which(dep_new$pvalue<0.05),]
  write.table(dep_0.05,paste(savewd,"/DEP_",i,".xlsx",sep = ""),quote =F,row.names = F,sep = "\t")
  write.csv(dep_0.05,paste(savewd,"/DEP_",i,".csv",sep = ""),quote =F,row.names = F)
  
  #volcano
  volcano_p<-volcano_fun(dep_new,0.85,0.2)
  png(paste(staticimg,"/Volcano.png",sep = ""), width = 8, height =7.7, units = "in", res = 300) 
  print(volcano_p) 
  dev.off()  # 关闭设备
  #heatmap
  df_subset<- c(sample_group_list[[Control]],sample_group_list[[Exper]])
  Group=rep(c(Control,Exper),times=c(length(sample_group_list[[Control]]),length(sample_group_list[[Exper]])))
  heatmap_p<-heatmap_fun(dep_new,Control,Exper,df_subset,2,-2)
  png(paste(staticimg,"/Heatmap.png",sep = ""), width = 8, height = 6.5, units = "in", res = 300)  
  print(heatmap_p)  
  dev.off()
  #GO
  dep_genelist<-bitr(dep_new$Gene,fromType = "SYMBOL",toType = "ENTREZID",OrgDb = "org.Hs.eg.db")
  dep_list_sub <- dep_new[match(dep_genelist$SYMBOL,dep_new$Gene), ]
  dep_list_sub$geneid<-dep_genelist$ENTREZID
  GO_up<-GO_fun(dep_list_sub,orgdb,"up")
  write.csv(GO_up,paste(savewd,"GO_up.csv",sep = "/"),row.names = FALSE)
  GO_down<-GO_fun(dep_list_sub,orgdb,"down")
  write.csv(GO_down,paste(savewd,"GO_down.csv",sep = "/"),row.names = FALSE)
  #KEGG
  KEGG_up<-KEGG_fun(dep_list_sub,orgdb,"up",kegg_tag)#人hsa鼠mmu
  write.csv(KEGG_up,paste(savewd,"KEGG_up.csv",sep = "/"),row.names = FALSE)
  KEGG_down<-KEGG_fun(dep_list_sub,orgdb,"down",kegg_tag)#人hsa鼠mmu
  write.csv(KEGG_down,paste(savewd,"KEGG_down.csv",sep = "/"),row.names = FALSE)
}