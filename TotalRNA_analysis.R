
library(DESeq2)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(ComplexHeatmap)
library(circlize)
library(clusterProfiler)
library(org.Hs.eg.db)
library(tibble)
library(gtools)
library(stringr)

gse_num="1.GSE142538"
species="human"
log2FC=1
rnalist<-c("circRNA","lncRNA","mRNA")
sample_list<-list(FECD_NR=c("FECD-NR_0","FECD-NR_1","FECD-NR_2","FECD-NR_3"),
                 FECD_REP=c("FECD_REP_0","FECD_REP_1","FECD_REP_2","FECD_REP_3","FECD_REP_4","FECD_REP_5"),
                 Pre_S=c("Pre_S_0","Pre_S_1","Pre_S_2","Pre_S_3","Pre_S_4","Pre_S_5"),
                 Control=c("Control_0","Control_1","Control_2","Control_3","Control_4","Control_5","Control_6","Control_7","Control_8"))

compare_list<-c("FECD_NR_VS_Control","FECD_NR_VS_Pre_S","FECD_REP_VS_Control","FECD_REP_VS_FECD_NR","FECD_REP_VS_Pre_S","Pre_S_VS_Control")

outwd=file.path("/20TB/user13_projs/database/total_mRNA",gse_num)

#DEGSeq analysis
select_deseq<-function(rawcount,Control,Exper,log2FC,protein_coding_gene=NULL){
  ctrl_col<-sample_list[[Control]]
  case_col<-sample_list[[Exper]]
  rawcount_sel<- rawcount[,c(ctrl_col,case_col)]
  df_subset<-colnames(rawcount_sel)

  sample_num<-c(length(ctrl_col), length(case_col))
  Group = rep(c(Control, Exper), times = sample_num)
  group_list=factor(Group,levels = c(Control,Exper))
  colData <- data.frame(row.names=colnames(rawcount_sel),group_list=group_list)
  rawcount_sel<-round(rawcount_sel)
  dds <- DESeqDataSetFromMatrix(countData = rawcount_sel,colData = colData,design = ~ group_list)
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
  if(!is.null(protein_coding_gene)){
    DEG_DESeq2 <- DEG_DESeq2[match(protein_coding_gene$id,rownames(DEG_DESeq2)),]
  }
  DEG_DESeq2 = na.omit(DEG_DESeq2)
  out<-list(a=DEG_DESeq2,b=df_subset,c=Group)
  return(out)
}
#Volcano
volcano_fun<-function(DEG_DESeq2,legend_x,legend_y,xlimit,type){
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
  if(type=="mRNA"){
    data$label <- ifelse(data$Gene %in% top_20[,8], data$Gene, "")
  }else if(type=="lncRNA"){
    merge_data<-merge(data,lncrna,by.x = "Gene", by.y = "id", all.x = TRUE)
    merge_data$lncrna_symbol <- as.character(merge_data$lncrna_symbol)
    merge_data$Gene <- as.character(merge_data$Gene)
    merge_data$lncrna_symbol[merge_data$lncrna_symbol == ""] <- merge_data$Gene[merge_data$lncrna_symbol == ""]
    merge_data$label <- ifelse(merge_data$Gene %in% top_20[,8], merge_data$lncrna_symbol, "")
    data<-merge_data
  }else{
    merge_data<-merge(data,circrna,by.x = "Gene", by.y = "id", all.x = TRUE)
    merge_data$Atlas_id <- as.character(merge_data$Atlas_id)
    merge_data$Gene <- as.character(merge_data$Gene)
    merge_data$Atlas_id[merge_data$Atlas_id == ""] <- merge_data$Gene[merge_data$Atlas_id == ""]
    merge_data$label <- ifelse(merge_data$Gene %in% top_20[,8], merge_data$Atlas_id, "")
    data<-merge_data
  }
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
    scale_x_continuous(limits = c(-(max(data$log2FoldChange)+xlimit), max(data$log2FoldChange)+xlimit))+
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
heatmap_fun<-function(data,Control,Exper,df_subset,legend_max,legend_min,type){
  #data<-read.csv(paste(savewd,'/DEG_',Exper,'_VS_',Control,".csv",sep = ''),row.names = 1, check.names = FALSE)
  #express_cpm<-read.csv("gene_fpkm.xls",row.names = 1, sep = '\t', check.names = FALSE)
  express_cpm=express_cpm[,df_subset]
  express_cpm$id=rownames(express_cpm)
  express_cpm <- express_cpm[, c("id", setdiff(names(express_cpm), "id"))]
  express_cpm$id <- NULL
  up_gene<-data[data$Change=="Up",]
  down_gene<-data[data$Change=="Down",]
  uprow<-ifelse(nrow(up_gene)>=10,10,nrow(up_gene))
  downrow<-ifelse(nrow(down_gene)>=10,10,nrow(down_gene))
  up10<-up_gene[order(-up_gene$log2FoldChange),][1:uprow,]
  down10<-down_gene[order(down_gene$log2FoldChange),][1:downrow,]
  top20<-bind_rows(up10,down10)
  top20<-na.omit(top20)
  if(type=="mRNA"){
    choose_diff <- express_cpm[match(top20[,"Gene"], rownames(express_cpm)), ]
    sort_merge_data<-as.matrix(choose_diff)
  }else if(type=="lncRNA"){
    choose_diff <- express_cpm[match(top20[,"id"], rownames(express_cpm)), ]
    choose_diff$id<-rownames(choose_diff)
    id_order <- choose_diff$id
    merge_data<-merge(choose_diff,lncrna,by.x = "id", by.y = "id", all.x = TRUE)
    merge_data$lncrna_symbol <- as.character(merge_data$lncrna_symbol)
    merge_data$id <- as.character(merge_data$id)
    merge_data$lncrna_symbol[merge_data$lncrna_symbol == ""] <- merge_data$id[merge_data$lncrna_symbol == ""]
    rownames(merge_data) <- ifelse(duplicated(merge_data$lncrna_symbol), as.character(merge_data$id), as.character(merge_data$lncrna_symbol))
    sort_merge_data <- merge_data[match(id_order, merge_data$id), ]
    sort_merge_data$id<-NULL
    sort_merge_data$lncrna_symbol <- NULL
  }else{
    choose_diff <- express_cpm[match(top20[,"id"], rownames(express_cpm)), ]
    choose_diff$id<-rownames(choose_diff)
    id_order <- choose_diff$id
    merge_data<-merge(choose_diff,circrna,by.x = "id", by.y = "id", all.x = TRUE)
    merge_data$Atlas_id <- as.character(merge_data$Atlas_id)
    merge_data$id <- as.character(merge_data$id)
    merge_data$Atlas_id[merge_data$Atlas_id == ""] <- merge_data$id[merge_data$Atlas_id == ""]
    rownames(merge_data) <- ifelse(duplicated(merge_data$Atlas_id), as.character(merge_data$id), as.character(merge_data$Atlas_id))
    sort_merge_data <- merge_data[match(id_order, merge_data$id), ]
    sort_merge_data$id<-NULL
    sort_merge_data$Atlas_id <- NULL
    sort_merge_data$gene<-NULL
  }
  
  data <- sort_merge_data
  exp <- apply(data, 1, scale)
  rownames(exp) <- colnames(data)
  exp <- t(exp)
  groupcolor<-c("#4D93F7","#EEAD0E")
  names(groupcolor) <- c(Control,Exper)
  col_fun <- colorRamp2(c(-2, 0, 2), c("navy", "white", "firebrick2"))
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
    deg.list <- deg[deg$Change == 'Up',"Gene"]
  }else if(up_down=="down"){
    deg.list <- deg[deg$Change == 'Down',"Gene"]
  }
  enrich.go.ALL <- enrichGO(gene = deg.list,
                            OrgDb = orgdb,
                            keyType = "SYMBOL",
                            ont = "ALL",
                            qvalueCutoff = 1,pvalueCutoff = 1)
  enrich.go.ALL<-data.frame(enrich.go.ALL)
  enrich.go.ALL$Description <- paste(toupper(substring(enrich.go.ALL$Description, 1, 1)), substring(enrich.go.ALL$Description, 2, nchar(enrich.go.ALL$Description)), sep = "")
  enrich.go.ALL_sort <- enrich.go.ALL %>% arrange(pvalue)
  enrich.go.ALL_sort<-enrich.go.ALL_sort[which(enrich.go.ALL_sort$pvalue<0.05), ]
  return(enrich.go.ALL_sort)
}
#KEGG enrichment
KEGG_fun<-function(deg,orgdb,up_down,organ){
  #  deg<-read.csv(paste(savewd,'/DEG_',Exper,'_VS_',Control,".csv",sep = ''),row.names = 1, check.names = FALSE)
  if(up_down=="up"){
    deg.list <- as.character(deg[deg$Change == 'Up',"Gene"])
  }else if(up_down=="down"){
    deg.list <- as.character(deg[deg$Change == 'Down',"Gene"])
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


for(i in rnalist){
  for (j in compare_list){
    savewd<-file.path(outwd,i,j)
    staticimg <- file.path(savewd, "staticimg")
    if (!file.exists(staticimg)) {
      dir.create(staticimg,recursive = TRUE)
      print(paste("staticimg文件夹", staticimg, "已创建"))
    } else {
      print(paste("staticimg文件夹", staticimg, "已存在"))
    }
    Exper<-strsplit(j,"_VS_")[[1]][1]
    Control<-strsplit(j,"_VS_")[[1]][2]
    if(i=="mRNA"){
      filename<-paste("/170T/ouyi/database/ouyi_TotalRNA/Total_RNA/",gse_num,"/",i,"/gene_counts.xls",sep="")
      rawcount <- read.csv(filename,row.names = 1, sep = '\t', check.names = FALSE)
      colnames(rawcount)<-c("Control_0","Control_1","Control_2","Control_3","Control_4","Control_5","Control_6","Control_7","Control_8",
                            "Pre_S_0","Pre_S_1","Pre_S_2","Pre_S_3","Pre_S_4","Pre_S_5",
                            "FECD_REP_0",'FECD_REP_1','FECD_REP_2','FECD_REP_3','FECD_REP_4' ,'FECD_REP_5',
                            'FECD-NR_0','FECD-NR_1','FECD-NR_2','FECD-NR_3')
      express_cpm<-read.csv(paste("/170T/ouyi/database/ouyi_TotalRNA/Total_RNA/",gse_num,"/",i,"/protein_coding_gene_fpkm.xls",sep=""),row.names = 1, sep = '\t', check.names = FALSE)
      colnames(express_cpm)<-c("Control_0","Control_1","Control_2","Control_3","Control_4","Control_5","Control_6","Control_7","Control_8",
                               "Pre_S_0","Pre_S_1","Pre_S_2","Pre_S_3","Pre_S_4","Pre_S_5",
                               "FECD_REP_0",'FECD_REP_1','FECD_REP_2','FECD_REP_3','FECD_REP_4' ,'FECD_REP_5',
                               'FECD-NR_0','FECD-NR_1','FECD-NR_2','FECD-NR_3')
      protein_coding_gene<-read.csv(paste("/170T/ouyi/database/ouyi_TotalRNA/Total_RNA/",gse_num,"/",i,"/protein_coding_gene_counts.xls",sep=""), sep = '\t', check.names = FALSE)

      select_deseq_list<-select_deseq(rawcount,Control,Exper,log2FC,protein_coding_gene)
      DEG_DESeq2<-select_deseq_list[[1]]
      df_subset<-select_deseq_list[[2]]
      Group<-select_deseq_list[[3]]
      loc_up <- intersect(which(DEG_DESeq2$log2FoldChange>log2FC),
                          which(DEG_DESeq2$pvalue<0.05))
      loc_down <- intersect(which(DEG_DESeq2$log2FoldChange< (-log2FC)),
                            which(DEG_DESeq2$pvalue<0.05))
      DEG_DESeq2$Change[loc_up] <- "Up"
      DEG_DESeq2$Change[loc_down] <- "Down"
      
      data<-DEG_DESeq2
      Change<-data[data$Change!="Normal",]
      Change <- cbind(Change$Gene,Change[,-ncol(Change)] )
      colnames(Change)[1]<-"Gene"
      rownames(Change) <- NULL
      Change %>% arrange(desc(log2FoldChange))-> Change_sort
      write.csv(DEG_DESeq2,paste(savewd,"DEG_DESeq2.csv",sep = '/'),row.names = FALSE,quote = FALSE)
      write.csv(Change_sort,paste(savewd,'/DEG_',Exper,'_VS_',Control,".csv",sep = ''),row.names = FALSE,quote = FALSE)

    volcano_p<-volcano_fun(DEG_DESeq2,0.15,0.8,30,"mRNA")
    png(paste(staticimg,"/Volcano.png",sep = ""), width = 8, height =7.7, units = "in", res = 300)  
    print(volcano_p) 
    dev.off()

    heatmap_p<-heatmap_fun(Change,Control,Exper,df_subset,2,-2,"mRNA")
    png(paste(staticimg,"/Heatmap.png",sep = ""), width = 6.5, height = 6.2, units = "in", res = 300)  
    print(heatmap_p)  
    dev.off()
#enrichment analysis
    if(species=="human"){
      godb=org.Hs.eg.db
      keggdb="hsa"
    }else if(species=="mouse"){
      godb=org.Mm.eg.db
      keggdb="mmu"
    }
#GO    
    GO_up<-GO_fun(Change,godb,"up")
    write.csv(GO_up,paste(savewd,"GO_up.csv",sep = "/"),row.names = FALSE)
    GO_down<-GO_fun(Change,godb,"down")
    write.csv(GO_down,paste(savewd,"GO_down.csv",sep = "/"),row.names = FALSE)
#KEGG
    KEGG_up<-KEGG_fun(Change,godb,"up",keggdb)
    write.csv(KEGG_up,paste(savewd,"KEGG_up.csv",sep = "/"),row.names = FALSE)
    KEGG_down<-KEGG_fun(Change,godb,"down",keggdb)
    write.csv(KEGG_down,paste(savewd,"KEGG_down.csv",sep = "/"),row.names = FALSE)
}
    else if(i=="lncRNA"){
      filename<-paste("/170T/ouyi/database/ouyi_TotalRNA/Total_RNA/",gse_num,"/",i,"/lncRNA_counts.xls",sep="")
      rawcount <- read.csv(filename,row.names = 1, sep = '\t', check.names = FALSE)
      colnames(rawcount)<-c("lncRNA_symbol","Control_0","Control_1","Control_2","Control_3","Control_4","Control_5","Control_6","Control_7","Control_8",
                            "Pre_S_0","Pre_S_1","Pre_S_2","Pre_S_3","Pre_S_4","Pre_S_5",
                            "FECD_REP_0",'FECD_REP_1','FECD_REP_2','FECD_REP_3','FECD_REP_4' ,'FECD_REP_5',
                            'FECD-NR_0','FECD-NR_1','FECD-NR_2','FECD-NR_3')
      express_cpm<-read.csv(paste("/170T/ouyi/database/ouyi_TotalRNA/Total_RNA/",gse_num,"/",i,"/lncRNA_fpkm.xls",sep=""),row.names = 1, sep = '\t', check.names = FALSE)
      colnames(express_cpm)<-c("lncRNA_symbol","Control_0","Control_1","Control_2","Control_3","Control_4","Control_5","Control_6","Control_7","Control_8",
                               "Pre_S_0","Pre_S_1","Pre_S_2","Pre_S_3","Pre_S_4","Pre_S_5",
                               "FECD_REP_0",'FECD_REP_1','FECD_REP_2','FECD_REP_3','FECD_REP_4' ,'FECD_REP_5',
                               'FECD-NR_0','FECD-NR_1','FECD-NR_2','FECD-NR_3')
      lncrna<-data.frame(rawcount[,"lncRNA_symbol"],row.names = rownames(rawcount))
      colnames(lncrna)<-c("lncrna_symbol")
      lncrna$id<-rownames(lncrna)

      select_deseq_list<-select_deseq(rawcount,Control,Exper,log2FC)
      DEG_DESeq2<-select_deseq_list[[1]]
      df_subset<-select_deseq_list[[2]]
      Group<-select_deseq_list[[3]]
      data<-DEG_DESeq2
      data_merge<-merge(data,lncrna,by.x = "Gene", by.y = "id", all.x = TRUE)
      Change<-data[data$Change!="Normal",]
      names(Change)[names(Change) == "Gene"] <- "id"
      Change <- cbind(Change$id,Change[,-ncol(Change)] )
      colnames(Change)[1]<-"id"
      merge<-merge(Change,lncrna,by.x = "id", by.y = "id", all.x = TRUE)
      merge <- merge[, c(1, which(names(merge) == "lncrna_symbol"), setdiff(seq_along(merge), c(which(names(merge) == "lncrna_symbol"), 1)))]
      write.csv(data_merge,paste(savewd,"DEG_DESeq2.csv",sep = '/'),row.names = FALSE,quote = FALSE)
      merge_sort<-merge %>% arrange(desc(log2FoldChange))
      write.csv(merge_sort,paste(savewd,'/DEG_',Exper,'_VS_',Control,".csv",sep = ''),row.names = FALSE,quote = FALSE)
#volcano
      volcano_p<-volcano_fun(DEG_DESeq2,0.15,0.8,8,"lncRNA")
      png(paste(staticimg,"/Volcano.png",sep = ""), width = 8, height =7.7, units = "in", res = 300) 
      print(volcano_p)
      dev.off()
#heatmap
      heatmap_p<-heatmap_fun(merge,Control,Exper,df_subset,2,-2,"lncRNA")
      png(paste(staticimg,"/Heatmap.png",sep = ""), width = 8, height = 6.2, units = "in", res = 300) 
      print(heatmap_p)
      dev.off()
#enrichment analysis
      if(species=="human"){
        godb=org.Hs.eg.db
        keggdb="hsa"
      }else if(species=="mouse"){
        godb=org.Mm.eg.db
        keggdb="mmu"
      }else if(species=="zebra"){
        gpdb=org.Dr.eg.db
        keggdb="dre"
      }else if(species=="rabbit"){
        gpdb=org.Dr.eg.db
        keggdb="ocu"
      }
#GO    
      Change<-merge[merge$lncrna_symbol != "", ]
      colnames(Change)[[2]]<-"Gene"
      tryCatch(
        {GO_up<-GO_fun(Change,godb,"up")
        write.csv(GO_up,paste(savewd,"GO_up.csv",sep = "/"),row.names = FALSE)},
        error=function(e){
          print(paste(gse_num,i,j,"GO_up is NULL",sep = "-"))
        })
      tryCatch(
        {GO_down<-GO_fun(Change,godb,"down")
        write.csv(GO_down,paste(savewd,"GO_down.csv",sep = "/"),row.names = FALSE)},
        error=function(e){
          print(paste(gse_num,i,j,"GO_up is NULL",sep = "-"))
        })
#KEGG
      tryCatch(
        {KEGG_up<-KEGG_fun(Change,godb,"up",keggdb)
        write.csv(KEGG_up,paste(savewd,"KEGG_up.csv",sep = "/"),row.names = FALSE)},
        error=function(e){
          print(paste(gse_num,i,j,"KEGG_up is NULL",sep = "-"))
        })
      tryCatch(
        {KEGG_down<-KEGG_fun(Change,godb,"down",keggdb)
        write.csv(KEGG_down,paste(savewd,"KEGG_down.csv",sep = "/"),row.names = FALSE)},
        error=function(e){
          print(paste(gse_num,i,j,"KEGG_up is NULL",sep = "-"))
        })
  
    }
    else{
      filename<-paste("/170T/ouyi/database/ouyi_TotalRNA/Total_RNA/",gse_num,"/",i,"/","circRNA_counts.xls",sep="")
      rawcount <- read.csv(filename,row.names = 1, sep = '\t', check.names = FALSE)
      colnames(rawcount)<-c("gene","circAtlas_id","Control_0","Control_1","Control_2","Control_3","Control_4","Control_5","Control_6","Control_7","Control_8",
                            "Pre_S_0","Pre_S_1","Pre_S_2","Pre_S_3","Pre_S_4","Pre_S_5",
                            "FECD_REP_0",'FECD_REP_1','FECD_REP_2','FECD_REP_3','FECD_REP_4' ,'FECD_REP_5',
                            'FECD-NR_0','FECD-NR_1','FECD-NR_2','FECD-NR_3')
      rawcount$gene<-as.character(rawcount$gene)
      rawcount$circAtlas_id<-as.character(rawcount$circAtlas_id)
      rawcount$circAtlas_id[rawcount$circAtlas_id==""] <- rawcount$gene[rawcount$circAtlas_id==""]
      rawcount[str_detect(rawcount$gene,"hsa-"),]$gene<-""
      rawcount[!str_detect(rawcount$circAtlas_id,"hsa-"),]$circAtlas_id<-""
      express_cpm<-read.csv(paste("/170T/ouyi/database/ouyi_TotalRNA/Total_RNA/",gse_num,"/",i,"/circRNA_RPM.xls",sep=""),row.names = 1, sep = '\t', check.names = FALSE)
      colnames(express_cpm)<-c("gene","circAtlas_id","Control_0","Control_1","Control_2","Control_3","Control_4","Control_5","Control_6","Control_7","Control_8",
                            "Pre_S_0","Pre_S_1","Pre_S_2","Pre_S_3","Pre_S_4","Pre_S_5",
                            "FECD_REP_0",'FECD_REP_1','FECD_REP_2','FECD_REP_3','FECD_REP_4' ,'FECD_REP_5',
                            'FECD-NR_0','FECD-NR_1','FECD-NR_2','FECD-NR_3')
      express_cpm$gene<-as.character(express_cpm$gene)
      express_cpm$circAtlas_id<-as.character(express_cpm$circAtlas_id)
      express_cpm$circAtlas_id[express_cpm$circAtlas_id==""] <- express_cpm$gene[express_cpm$circAtlas_id==""]
      express_cpm[str_detect(express_cpm$gene,"hsa-"),]$gene<-""
      express_cpm[!str_detect(express_cpm$circAtlas_id,"hsa-"),]$circAtlas_id<-""
      
      rawcount$id<-rownames(rawcount)
      circrna<-rawcount[,c("gene","circAtlas_id","id")]
      colnames(circrna)<-c("gene","Atlas_id","id")

      select_deseq_list<-select_deseq(rawcount,Control,Exper,log2FC)
      DEG_DESeq2<-select_deseq_list[[1]]
      df_subset<-select_deseq_list[[2]]
      Group<-select_deseq_list[[3]]
      data<-DEG_DESeq2
      data_merge<-merge(data,circrna,by.x = "Gene", by.y = "id", all.x = TRUE)
      Change<-data_merge[data_merge$Change!="Normal",]
      Change <- Change[, c(1, which(names(Change) == "Atlas_id"), setdiff(seq_along(Change), c(which(names(Change) == "Atlas_id"), 1)))]
      names(Change)[names(Change) == "Gene"] <- "id"
      Change <- Change[,-ncol(Change)]
      Change_sort<-Change %>% arrange(desc(log2FoldChange))
      write.csv(data_merge,paste(savewd,"DEG_DESeq2.csv",sep = '/'),row.names = FALSE,quote = FALSE)
      write.csv(Change_sort,paste(savewd,'/DEG_',Exper,'_VS_',Control,".csv",sep = ''),row.names = FALSE,quote = FALSE)
#volcano
      volcano_p<-volcano_fun(DEG_DESeq2,0.15,0.8,8,"circRNA")
      png(paste(staticimg,"/Volcano.png",sep = ""), width = 8, height =7.7, units = "in", res = 300)  
      print(volcano_p) 
      dev.off()
#heatmap
      heatmap_p<-heatmap_fun(Change,Control,Exper,df_subset,2,-2,"circRNA")
      png(paste(staticimg,"/Heatmap.png",sep = ""), width = 8, height = 6.2, units = "in", res = 300)
      print(heatmap_p) 
      dev.off()
#enrichment analysis
      if(species=="human"){
        godb=org.Hs.eg.db
        keggdb="hsa"
      }else if(species=="mouse"){
        godb=org.Mm.eg.db
        keggdb="mmu"
      }
#GO    
      Change_merge<-merge(Change,circrna,by.x = "id", by.y = "id", all.x = TRUE)
      colnames(Change_merge)[[10]]<-"Gene"
      tryCatch(
        {GO_up<-GO_fun(Change_merge,godb,"up")
        write.csv(GO_up,paste(savewd,"GO_up.csv",sep = "/"),row.names = FALSE)},
        error=function(e){
          print(paste(gse_num,i,j,"GO_up is NULL",sep = "-"))
        })
      tryCatch(
        {GO_down<-GO_fun(Change_merge,godb,"down")
        write.csv(GO_down,paste(savewd,"GO_down.csv",sep = "/"),row.names = FALSE)},
        error=function(e){
          print(paste(gse_num,i,j,"GO_up is NULL",sep = "-"))
        })
      
    
#KEGG
      tryCatch(
        {KEGG_up<-KEGG_fun(Change_merge,godb,"up",keggdb)
        write.csv(KEGG_up,paste(savewd,"KEGG_up.csv",sep = "/"),row.names = FALSE)},
        error=function(e){
          print(paste(gse_num,i,j,"KEGG_up is NULL",sep = "-"))
        })
      
      tryCatch(
        {KEGG_down<-KEGG_fun(Change_merge,godb,"down",keggdb)
        write.csv(KEGG_down,paste(savewd,"KEGG_down.csv",sep = "/"),row.names = FALSE)
        },
        error=function(e){
          print(paste(gse_num,i,j,"KEGG_down is NULL",sep = "-"))
        })
    }
  }
}
