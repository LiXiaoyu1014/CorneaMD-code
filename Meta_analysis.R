library(ggrepel)
library(ggplot2)
library(readxl)
library(httr)
library(xml2)
library(ComplexHeatmap)
library(circlize)
library(tibble)
library(ggplot2)
library(rlang)
library(limma)
library(ropls)

data<-read_xlsx("/20TB/user13_projs/database/Metabolomics/MTBLS444.xlsx")

####chebi id to kegg id####
chebi_to_kegg <- function(chebi_id) {
  chebi_id <- gsub("CHEBI:", "", chebi_id)
  # ChEBI Web Service
  url <- paste0("https://rest.kegg.jp/conv/compound/chebi:", chebi_id)
  response <- tryCatch({
    GET(url)
  }, error = function(e) {
    message("Failed to access ChEBI API")
    return(NULL)
  })
  
  if (is.null(response)) return(NA)
  
  content <- content(response, "text", encoding = "UTF-8")
  
  if (grepl("cpd", content)) {
    keggid_list<-strsplit(content,':')[[1]]
    kegg_id<-keggid_list[length(keggid_list)]
    kegg_id<-gsub("\\n","",kegg_id)
    return(kegg_id)
  }
  return(NA)
}

batch_chebi_to_kegg <- function(chebi_ids) {
  results <- sapply(chebi_ids, chebi_to_kegg)
  names(results) <- chebi_ids
  return(results)
}

##chebi id to kegg id
batch_chebi_to_kegg(data$database_identifier)
data$KEGG<-batch_chebi_to_kegg(data$database_identifier)
write.table(data,"/20TB/user13_projs/database/Metabolomics/MTBLS444_KEGG.xlsx",quote = F,sep = "\t",row.names = F)


group_list <- c(rep('KeratAH',7), rep('KeratCorn',11), rep('NormAH',13),rep('NormCorn',13))
compare_list<-c("KeratAH_VS_NormAH","KeratCorn_VS_NormCorn","KeratCorn_VS_KeratAH","NormCorn_VS_NormAH")
sample_group_list<-list(KeratAH=c("KeratAH1","KeratAH2","KeratAH3","KeratAH4","KeratAH5","KeratAH6","KeratAH7"),
                        NormAH=c("NormAH1","NormAH2","NormAH3","NormAH4","NormAH5","NormAH6","NormAH7","NormAH8",
                                 "NormAH9","NormAH10","NormAH11","NormAH12","NormAH13"),
                        KeratCorn=c("KeratCorn1","KeratCorn2","KeratCorn3","KeratCorn4","KeratCorn5",
                                    "KeratCorn6","KeratCorn7","KeratCorn8","KeratCorn9","KeratCorn10","KeratCorn11"),
                        NormCorn=c("NormCorn1","NormCorn2","NormCorn3","NormCorn4","NormCorn5","NormCorn6",
                                   "NormCorn7","NormCorn8","NormCorn9","NormCorn10","NormCorn11","NormCorn14","NormCorn15" ))

outwd<-"/20TB/user13_projs/database/Metabolomics/MTBLS444"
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
}

########matrix#########
count_all<-read.csv("/20TB/user13_projs/database/Metabolomics/MTBLS444_KEGG.xlsx",sep = "\t")
rownames(count_all)<-count_all$metabolite_identification

count_ah<-count_all[,c(1:9,21:33)]
count_corn<-count_all[,c(1:2,10:20,34:46)]

###########1.KeratAH_VS_NormAH############

##limma analysis##

expr_matrix<-count_all[,c(1:9,21:33)]
rownames(expr_matrix)<-expr_matrix$metabolite_identification
dataMatrix<-expr_matrix[,c(3:ncol(expr_matrix))]
rownames(dataMatrix)<-rownames(expr_matrix)

###OPLS-DA VIP###
oplsda <- opls(t(dataMatrix), group_list[c(1:7,19:31)], predI = 1, orthoI = NA)
VIP <- oplsda@vipVn  

group_str<-"KeratAH-NormAH"
design <- model.matrix(~0 + factor(group_list[c(1:7,19:31)]))
colnames(design) = levels(factor(group_list[c(1:7,19:31)]))
rownames(design) = colnames(dataMatrix)
contrast.matrix <- makeContrasts(contrasts = group_str, levels = design)

fit <- lmFit(dataMatrix, design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

tempOutput = topTable(fit2, coef = 1, n = Inf)
nrDEG = na.omit(tempOutput)

nrDEG <- merge(nrDEG, VIP, by = "row.names", all = TRUE)
nrDEG_nona = na.omit(nrDEG)
colnames(nrDEG_nona)[1] = "Metabolites"
colnames(nrDEG_nona)[ncol(nrDEG_nona)] = 'VIP'
View(nrDEG_nona)
nrDEG_nona$Change<-"Normal"
loc_up <- Reduce(intersect, list(which(nrDEG_nona$logFC>0.25),
                    which(nrDEG_nona$P.Value<0.05),which(nrDEG_nona$VIP>1)))
loc_down <- Reduce(intersect, list(which(nrDEG_nona$logFC< (-0.25)),
                      which(nrDEG_nona$P.Value<0.05),which(nrDEG_nona$VIP>1)))

nrDEG_nona$Change[loc_up] <- "Up"
nrDEG_nona$Change[loc_down] <- "Down"
write.table(nrDEG_nona,"/20TB/user13_projs/database/Metabolomics/MTBLS444/KeratAH_VS_NormAH/DEM_KeratAH_VS_NormAH_all.csv",quote = F,row.names = F,sep = "\t")
nrDEG_nona_deg<-nrDEG_nona[nrDEG_nona$Change!="Normal",]
nrDEG_nona_deg_sort<-nrDEG_nona_deg %>% arrange(desc(nrDEG_nona_deg$logFC))
colnames(nrDEG_nona_deg_sort)<-c("Metabolites","logFoldChange","AveExpr","t","pvalue","padj","B","VIP","Change")
write.table(nrDEG_nona_deg_sort,"/20TB/user13_projs/database/Metabolomics/MTBLS444/KeratAH_VS_NormAH/DEM_KeratAH_VS_NormAH.csv",quote = F,row.names = F,sep = "\t")


rownames(nrDEG_nona_deg)<-nrDEG_nona_deg$Metabolites
#nrDEG_nona_deg$Metabolites<-NULL
nrDEG_nona_deg$KEGG<-count_all[rownames(nrDEG_nona_deg),"KEGG"]
nrDEG_nona_deg$Metabolites<-rownames(nrDEG_nona_deg)
nrDEG_nona_deg$FC<-2^nrDEG_nona_deg$logFC
nrDEG_nona_deg_sub<-nrDEG_nona_deg[,c("Metabolites","FC","KEGG")]
colnames(nrDEG_nona_deg_sub)<-c("Metabolites","FoldChange","KEGG")
write.table(nrDEG_nona_deg_sub,"/20TB/user13_projs/database/Metabolomics/MTBLS444/KeratAH_VS_NormAH/KEGG_input.xlsx",quote = F,row.names = F,sep = "\t")

#####volcano#####
data<-nrDEG_nona
up_label <- paste("Up (", sum(data$Change ==  "Up"), ")", sep = "")
down_label<- paste("Down (", sum(data$Change == "Down"), ")", sep = "")
NOT_label<-paste("Unchanged", sep = "")


top_20 <- bind_rows(  
  data %>% filter(Change == 'Up')  %>% 
    top_n(n=10,wt=logFC),
  data %>%filter(Change == 'Down')  %>% 
    top_n(n=-10,wt=logFC)
)
data$Metabolites <- as.character(data$Metabolites)
data$label <- ifelse(data$Metabolites %in% top_20[,1], data$Metabolites, "")
volcano_p<-ggplot(data = data, aes(x = logFC, y = -log10(P.Value), color = Change)) +
  geom_point(alpha=0.4, size=4)+
  geom_vline(xintercept=c(-0.25,0.25),lty="dashed",col="black",lwd=0.5)+geom_hline(yintercept = -log10(0.05),lty="dashed",col="black",lwd=0.5)+
  labs(x="logFC",y="-log10(p-value)")+theme_classic()+
  theme(panel.border = element_rect(colour = "black", fill=NA, size=0.5),
        axis.line =element_blank(),
        axis.text = element_text(size = 14), 
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 14), 
        legend.text = element_text(size = 14), 
        legend.position = c(0.15,0.9),
        legend.title = element_blank())+
  scale_x_continuous(limits = c(min(data$logFC), -(min(data$logFC))))+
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
png("/20TB/user13_projs/database/Metabolomics/MTBLS444/KeratAH_VS_NormAH/staticimg/Volcano.png", width = 8, height =7.7, units = "in", res = 300)  
print(volcano_p) 
dev.off()
#####heatmap#####
data<-nrDEG_nona
Exper<-strsplit(group_str,"-")[[1]][1]
Control<-strsplit(group_str,"-")[[1]][2]
count_data<-cbind(count_all[,sample_group_list[[Control]]],count_all[,sample_group_list[[Exper]]])
up_meta<-data[data$Change=="Up",]
down_meta<-data[data$Change=="Down",]
up_max_row<-ifelse(nrow(up_meta)>10,10,nrow(up_meta))
down_max_row<-ifelse(nrow(down_meta)>10,10,nrow(down_meta))

up10<-up_meta[order(-up_meta$logFC),][1:up_max_row,]
down10<-down_meta[order(down_meta$logFC),][1:down_max_row,]
top20<-bind_rows(up10,down10)

choose_diff <- count_data[match(top20[,"Metabolites"], rownames(count_data)), ]
#choose_diff_df<-column_to_rownames(choose_diff,var = "metabolite_identification")
#choose_diff$database_identifier<-NULL
#choose_diff$metabolite_identification<-NULL
sort_merge_data<-as.matrix(choose_diff)
data <- sort_merge_data
exp <- apply(data, 1, scale)
rownames(exp) <- colnames(data)
exp <- t(exp)
groupcolor<-c("#4D93F7","#EEAD0E")
names(groupcolor) <- c("NormAH","KeratAH")
col_fun <- colorRamp2(c(-2, 0, 2), c("navy", "white", "firebrick2"))
Group = rep(c("NormAH", "KeratAH"), times = c(13,7))
lgd1 = HeatmapAnnotation(Group = factor(Group,levels = c("NormAH","KeratAH")),annotation_legend_param = list(Group = list(nrow = 1)), col = list(Group = groupcolor))
ht_list <- Heatmap(exp,
                   name = "Expression", 
                   border = "white",
                   col = col_fun,
                   rect_gp = gpar(col = "white", lwd = 1),
                   width = ncol(exp)*unit(10, "mm"), 
                   height = nrow(exp)*unit(5, "mm"),
                   column_order = colnames(exp),row_order = rownames(exp),
                   top_annotation = lgd1, heatmap_legend_param = list(direction = "horizontal"),column_names_rot = 45) 
heatmap_p<-draw(ht_list, merge_legend = TRUE, heatmap_legend_side = "top", annotation_legend_side = "top")
png("/20TB/user13_projs/database/Metabolomics/MTBLS444/KeratAH_VS_NormAH/staticimg/Heatmap.png", width =10 , height = 4, units = "in", res = 300)  
print(heatmap_p)  
dev.off()

#######2. KeratCorn_VS_NormCorn#######
##limma analysis##
group_str<-"KeratCorn-NormCorn"
Exper<-strsplit(group_str,"-")[[1]][1]
Control<-strsplit(group_str,"-")[[1]][2]

expr_matrix<-count_all[,c("database_identifier","metabolite_identification",sample_group_list[[Exper]],sample_group_list[[Control]])]
rownames(expr_matrix)<-expr_matrix$metabolite_identification
dataMatrix<-expr_matrix[,c(3:ncol(expr_matrix))]
rownames(dataMatrix)<-rownames(expr_matrix)
write.csv(dataMatrix,"/20TB/user13_projs/database/plot/meta_plotdata.csv",quote = F)
###OPLS-DA VIP###
oplsda <- opls(t(dataMatrix), group_list[c(8:18,32:44)], predI = 1, orthoI = NA)
VIP <- oplsda@vipVn 

design <- model.matrix(~0 + factor(group_list[c(8:18,32:44)]))
colnames(design) = levels(factor(group_list[c(8:18,32:44)]))
rownames(design) = colnames(dataMatrix)
contrast.matrix <- makeContrasts(contrasts = group_str, levels = design)

fit <- lmFit(dataMatrix, design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

tempOutput = topTable(fit2, coef = 1, n = Inf)
nrDEG = na.omit(tempOutput)

nrDEG <- merge(nrDEG, VIP, by = "row.names", all = TRUE)
nrDEG_nona = na.omit(nrDEG)
colnames(nrDEG_nona)[1] = "Metabolites"
colnames(nrDEG_nona)[ncol(nrDEG_nona)] = 'VIP'
View(nrDEG_nona)
nrDEG_nona$Change<-"Normal"
loc_up <- Reduce(intersect, list(which(nrDEG_nona$logFC>0.25),
                                 which(nrDEG_nona$P.Value<0.05),which(nrDEG_nona$VIP>1)))
loc_down <- Reduce(intersect, list(which(nrDEG_nona$logFC< (-0.25)),
                                   which(nrDEG_nona$P.Value<0.05),which(nrDEG_nona$VIP>1)))

nrDEG_nona$Change[loc_up] <- "Up"
nrDEG_nona$Change[loc_down] <- "Down"
write.table(nrDEG_nona,paste("/20TB/user13_projs/database/Metabolomics/MTBLS444/",Exper,"_VS_",Control,"/DEM_",Exper,"_VS_",Control,"_all.csv",sep = ""),quote = F,row.names = F,sep = "\t")
nrDEG_nona_deg<-nrDEG_nona[nrDEG_nona$Change!="Normal",]
nrDEG_nona_deg_sort<-nrDEG_nona_deg %>% arrange(desc(nrDEG_nona_deg$logFC))
colnames(nrDEG_nona_deg_sort)<-c("Metabolites","logFoldChange","AveExpr","t","pvalue","padj","B","VIP","Change")
write.table(nrDEG_nona_deg_sort,paste("/20TB/user13_projs/database/Metabolomics/MTBLS444/",Exper,"_VS_",Control,"/DEM_",Exper,"_VS_",Control,".csv",sep = ""),quote = F,row.names = F,sep = "\t")

rownames(nrDEG_nona_deg)<-nrDEG_nona_deg$Metabolites
#nrDEG_nona_deg$Metabolites<-NULL
nrDEG_nona_deg$KEGG<-count_all[rownames(nrDEG_nona_deg),"KEGG"]
nrDEG_nona_deg$Metabolites<-rownames(nrDEG_nona_deg)
nrDEG_nona_deg$FC<-2^nrDEG_nona_deg$logFC
nrDEG_nona_deg_up<-nrDEG_nona_deg[which(nrDEG_nona_deg$Change=="Up"),c("Metabolites","FC","KEGG")]
colnames(nrDEG_nona_deg_up)<-c("Metabolites","FoldChange","KEGG")
write.table(nrDEG_nona_deg_up,paste("/20TB/user13_projs/database/Metabolomics/MTBLS444/",Exper,"_VS_",Control,"/KEGG_input_up.xlsx",sep = ""),quote = F,row.names = F,sep = "\t")

nrDEG_nona_deg_down<-nrDEG_nona_deg[which(nrDEG_nona_deg$Change=="Down"),c("Metabolites","FC","KEGG")]
colnames(nrDEG_nona_deg_down)<-c("Metabolites","FoldChange","KEGG")
write.table(nrDEG_nona_deg_down,paste("/20TB/user13_projs/database/Metabolomics/MTBLS444/",Exper,"_VS_",Control,"/KEGG_input_down.xlsx",sep = ""),quote = F,row.names = F,sep = "\t")

#####volcano#####
data<-nrDEG_nona
up_label <- paste("Up (", sum(data$Change ==  "Up"), ")", sep = "")
down_label<- paste("Down (", sum(data$Change == "Down"), ")", sep = "")
NOT_label<-paste("Unchanged", sep = "")

top_20 <- bind_rows(  
  data %>% filter(Change == 'Up')  %>% 
    top_n(n=10,wt=logFC),
  data %>%filter(Change == 'Down')  %>% 
    top_n(n=-10,wt=logFC)
)
data$Metabolites <- as.character(data$Metabolites)
data$label <- ifelse(data$Metabolites %in% top_20[,1], data$Metabolites, "")
volcano_p<-ggplot(data = data, aes(x = logFC, y = -log10(P.Value), color = Change)) +
  geom_point(alpha=0.4, size=4)+
  geom_vline(xintercept=c(-0.25,0.25),lty="dashed",col="black",lwd=0.5)+geom_hline(yintercept = -log10(0.05),lty="dashed",col="black",lwd=0.5)+
  labs(x="logFC",y="-log10(p-value)")+theme_classic()+
  theme(panel.border = element_rect(colour = "black", fill=NA, size=0.5),
        axis.line =element_blank(),
        axis.text = element_text(size = 14), 
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 14), 
        legend.text = element_text(size = 14), 
        legend.position = c(0.15,0.9),
        legend.title = element_blank())+
  scale_x_continuous(limits = c(min(data$logFC), -(min(data$logFC))))+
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
png(paste("/20TB/user13_projs/database/Metabolomics/MTBLS444/",Exper,"_VS_",Control,"/staticimg/Volcano.png",sep = ""), width = 8, height =7.7, units = "in", res = 300) 
print(volcano_p)  
dev.off()

#######热图#######
data<-nrDEG_nona

Exper<-strsplit(group_str,"-")[[1]][1]
Control<-strsplit(group_str,"-")[[1]][2]
count_data<-cbind(count_all[,sample_group_list[[Control]]],count_all[,sample_group_list[[Exper]]])
up_meta<-data[data$Change=="Up",]
down_meta<-data[data$Change=="Down",]
up_max_row<-ifelse(nrow(up_meta)>10,10,nrow(up_meta))
down_max_row<-ifelse(nrow(down_meta)>10,10,nrow(down_meta))

up10<-up_meta[order(-up_meta$logFC),][1:up_max_row,]
down10<-down_meta[order(down_meta$logFC),][1:down_max_row,]
top20<-bind_rows(up10,down10)

choose_diff <- count_data[match(top20[,"Metabolites"], rownames(count_data)), ]
#choose_diff_df<-column_to_rownames(choose_diff,var = "metabolite_identification")
#choose_diff$database_identifier<-NULL
#choose_diff$metabolite_identification<-NULL
sort_merge_data<-as.matrix(choose_diff)
data <- sort_merge_data
exp <- apply(data, 1, scale)
rownames(exp) <- colnames(data)
exp <- t(exp)
groupcolor<-c("#4D93F7","#EEAD0E")
names(groupcolor) <- c("NormCorn","KeratCorn")
col_fun <- colorRamp2(c(-2, 0, 2), c("navy", "white", "firebrick2"))
Group = rep(c("NormCorn", "KeratCorn"), times = c(13,11))
lgd1 = HeatmapAnnotation(Group = factor(Group,levels = c("NormCorn","KeratCorn")),annotation_legend_param = list(Group = list(nrow = 1)), col = list(Group = groupcolor))
ht_list <- Heatmap(exp,
                   name = "Expression", 
                   border = "white",
                   col = col_fun,
                   rect_gp = gpar(col = "white", lwd = 1),
                   width = ncol(exp)*unit(10, "mm"), 
                   height = nrow(exp)*unit(5, "mm"),
                   column_order = colnames(exp),row_order = rownames(exp),
                   top_annotation = lgd1, heatmap_legend_param = list(direction = "horizontal"),column_names_rot = 45) 
heatmap_p<-draw(ht_list, merge_legend = TRUE, heatmap_legend_side = "top", annotation_legend_side = "top")
png(paste("/20TB/user13_projs/database/Metabolomics/MTBLS444/",Exper,"_VS_",Control,"/staticimg/Heatmap.png",sep = ""), width =15 , height = 4, units = "in", res = 300)  
print(heatmap_p) 
dev.off()

#######3.KeratCorn_VS_KeratAH
##limma analysis##
group_str<-"KeratCorn-KeratAH"
Exper<-strsplit(group_str,"-")[[1]][1]
Control<-strsplit(group_str,"-")[[1]][2]

expr_matrix<-count_all[,c("database_identifier","metabolite_identification",sample_group_list[[Exper]],sample_group_list[[Control]])]
rownames(expr_matrix)<-expr_matrix$metabolite_identification
dataMatrix<-expr_matrix[,c(3:ncol(expr_matrix))]
rownames(dataMatrix)<-rownames(expr_matrix)

###OPLS-DA/PLSDA VIP###
oplsda <- opls(t(dataMatrix), group_list[c(8:18,1:7)], predI = 1, orthoI = 0)
VIP <- oplsda@vipVn  


design <- model.matrix(~0 + factor(group_list[c(8:18,1:7)]))
colnames(design) = levels(factor(group_list[c(8:18,1:7)]))
rownames(design) = colnames(dataMatrix)
contrast.matrix <- makeContrasts(contrasts = group_str, levels = design)

fit <- lmFit(dataMatrix, design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

tempOutput = topTable(fit2, coef = 1, n = Inf)
nrDEG = na.omit(tempOutput)
nrDEG <- merge(nrDEG, VIP, by = "row.names", all = TRUE)
nrDEG_nona = na.omit(nrDEG)
colnames(nrDEG_nona)[1] = "Metabolites"
colnames(nrDEG_nona)[ncol(nrDEG_nona)] = 'VIP'
View(nrDEG_nona)
nrDEG_nona$Change<-"Normal"
loc_up <- Reduce(intersect, list(which(nrDEG_nona$logFC>0.25),
                                 which(nrDEG_nona$P.Value<0.05),which(nrDEG_nona$VIP>1)))
loc_down <- Reduce(intersect, list(which(nrDEG_nona$logFC< (-0.25)),
                                   which(nrDEG_nona$P.Value<0.05),which(nrDEG_nona$VIP>1)))

nrDEG_nona$Change[loc_up] <- "Up"
nrDEG_nona$Change[loc_down] <- "Down"
write.table(nrDEG_nona,paste("/20TB/user13_projs/database/Metabolomics/MTBLS444/",Exper,"_VS_",Control,"/DEM_",Exper,"_VS_",Control,"_all.xlsx",sep = ""),quote = F,row.names = F,sep = "\t")
nrDEG_nona_deg<-nrDEG_nona[nrDEG_nona$Change!="Normal",]
nrDEG_nona_deg_sort<-nrDEG_nona_deg %>% arrange(desc(nrDEG_nona_deg$logFC))
colnames(nrDEG_nona_deg_sort)<-c("Metabolites","logFoldChange","AveExpr","t","pvalue","padj","B","VIP","Change")
write.table(nrDEG_nona_deg_sort,paste("/20TB/user13_projs/database/Metabolomics/MTBLS444/",Exper,"_VS_",Control,"/DEM_",Exper,"_VS_",Control,".xlsx",sep = ""),quote = F,row.names = F,sep = "\t")

rownames(nrDEG_nona_deg)<-nrDEG_nona_deg$Metabolites
#nrDEG_nona_deg$Metabolites<-NULL
nrDEG_nona_deg$KEGG<-count_all[rownames(nrDEG_nona_deg),"KEGG"]
nrDEG_nona_deg$Metabolites<-rownames(nrDEG_nona_deg)
nrDEG_nona_deg$FC<-2^nrDEG_nona_deg$logFC
nrDEG_nona_deg_up<-nrDEG_nona_deg[which(nrDEG_nona_deg$Change=="Up"),c("Metabolites","FC","KEGG")]
colnames(nrDEG_nona_deg_up)<-c("Metabolites","FoldChange","KEGG")
write.table(nrDEG_nona_deg_up,paste("/20TB/user13_projs/database/Metabolomics/MTBLS444/",Exper,"_VS_",Control,"/KEGG_input_up.xlsx",sep = ""),quote = F,row.names = F,sep = "\t")

nrDEG_nona_deg_down<-nrDEG_nona_deg[which(nrDEG_nona_deg$Change=="Down"),c("Metabolites","FC","KEGG")]
colnames(nrDEG_nona_deg_down)<-c("Metabolites","FoldChange","KEGG")
write.table(nrDEG_nona_deg_down,paste("/20TB/user13_projs/database/Metabolomics/MTBLS444/",Exper,"_VS_",Control,"/KEGG_input_down.xlsx",sep = ""),quote = F,row.names = F,sep = "\t")

#####Volcano#####
data<-nrDEG_nona
up_label <- paste("Up (", sum(data$Change ==  "Up"), ")", sep = "")
down_label<- paste("Down (", sum(data$Change == "Down"), ")", sep = "")
NOT_label<-paste("Unchanged", sep = "")

top_20 <- bind_rows(  
  data %>% filter(Change == 'Up')  %>% 
    top_n(n=10,wt=logFC),
  data %>%filter(Change == 'Down')  %>% 
    top_n(n=-10,wt=logFC)
)
data$Metabolites <- as.character(data$Metabolites)
data$label <- ifelse(data$Metabolites %in% top_20[,1], data$Metabolites, "")
volcano_p<-ggplot(data = data, aes(x = logFC, y = -log10(P.Value), color = Change)) +
  geom_point(alpha=0.4, size=4)+
  geom_vline(xintercept=c(-0.25,0.25),lty="dashed",col="black",lwd=0.5)+geom_hline(yintercept = -log10(0.05),lty="dashed",col="black",lwd=0.5)+
  labs(x="logFC",y="-log10(p-value)")+theme_classic()+
  theme(panel.border = element_rect(colour = "black", fill=NA, size=0.5),
        axis.line =element_blank(),
        axis.text = element_text(size = 14), 
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 14), 
        legend.text = element_text(size = 14), 
        legend.position = c(0.8,0.9),
        legend.title = element_blank())+
  scale_x_continuous(limits = c(-(max(data$logFC)), max(data$logFC)))+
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
png(paste("/20TB/user13_projs/database/Metabolomics/MTBLS444/",Exper,"_VS_",Control,"/staticimg/Volcano.png",sep = ""), width = 8, height =7.7, units = "in", res = 300)  
print(volcano_p) 
dev.off()

#######heatmap#######
data<-nrDEG_nona
Exper<-strsplit(group_str,"-")[[1]][1]
Control<-strsplit(group_str,"-")[[1]][2]
count_data<-cbind(count_all[,sample_group_list[[Control]]],count_all[,sample_group_list[[Exper]]])
up_meta<-data[data$Change=="Up",]
down_meta<-data[data$Change=="Down",]
up_max_row<-ifelse(nrow(up_meta)>10,10,nrow(up_meta))
down_max_row<-ifelse(nrow(down_meta)>10,10,nrow(down_meta))

up10<-up_meta[order(-up_meta$logFC),][1:up_max_row,]
down10<-down_meta[order(down_meta$logFC),][1:down_max_row,]
top20<-bind_rows(up10,down10)

choose_diff <- count_data[match(top20[,"Metabolites"], rownames(count_data)), ]
#choose_diff_df<-column_to_rownames(choose_diff,var = "metabolite_identification")
#choose_diff$database_identifier<-NULL
#choose_diff$metabolite_identification<-NULL
sort_merge_data<-as.matrix(choose_diff)
data <- sort_merge_data
exp <- apply(data, 1, scale)
rownames(exp) <- colnames(data)
exp <- t(exp)
groupcolor<-c("#4D93F7","#EEAD0E")
names(groupcolor) <- c(Control,Exper)
col_fun <- colorRamp2(c(-2, 0, 2), c("navy", "white", "firebrick2"))
Group = rep(c(Control,Exper), times = c(7,11))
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
heatmap_p<-draw(ht_list, merge_legend = TRUE, heatmap_legend_side = "top", annotation_legend_side = "top")
png(paste("/20TB/user13_projs/database/Metabolomics/MTBLS444/",Exper,"_VS_",Control,"/staticimg/Heatmap.png",sep = ""), width =11 , height = 4, units = "in", res = 300)  
print(heatmap_p)  
dev.off()

#######4.NormAH_VS_NormCorn
##limma analysis##

group_str<-"NormCorn-NormAH"
Exper<-strsplit(group_str,"-")[[1]][1]
Control<-strsplit(group_str,"-")[[1]][2]

expr_matrix<-count_all[,c("database_identifier","metabolite_identification",sample_group_list[[Exper]],sample_group_list[[Control]])]
rownames(expr_matrix)<-expr_matrix$metabolite_identification
dataMatrix<-expr_matrix[,c(3:ncol(expr_matrix))]
rownames(dataMatrix)<-rownames(expr_matrix)

###OPLS-DA VIP###
oplsda <- opls(t(dataMatrix), group_list[c(32:44,19:31)], predI = 1, orthoI = NA)
VIP <- oplsda@vipVn  


design <- model.matrix(~0 + factor(group_list[c(32:44,19:31)]))
colnames(design) = levels(factor(group_list[c(32:44,19:31)]))
rownames(design) = colnames(dataMatrix)
contrast.matrix <- makeContrasts(contrasts = group_str, levels = design)

fit <- lmFit(dataMatrix, design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

tempOutput = topTable(fit2, coef = 1, n = Inf)
nrDEG = na.omit(tempOutput)
nrDEG <- merge(nrDEG, VIP, by = "row.names", all = TRUE)
nrDEG_nona = na.omit(nrDEG)
colnames(nrDEG_nona)[1] = "Metabolites"
colnames(nrDEG_nona)[ncol(nrDEG_nona)] = 'VIP'
View(nrDEG_nona)
nrDEG_nona$Change<-"Normal"
loc_up <- Reduce(intersect, list(which(nrDEG_nona$logFC>0.25),
                                 which(nrDEG_nona$P.Value<0.05),which(nrDEG_nona$VIP>1)))
loc_down <- Reduce(intersect, list(which(nrDEG_nona$logFC< (-0.25)),
                                   which(nrDEG_nona$P.Value<0.05),which(nrDEG_nona$VIP>1)))

nrDEG_nona$Change[loc_up] <- "Up"
nrDEG_nona$Change[loc_down] <- "Down"
write.table(nrDEG_nona,paste("/20TB/user13_projs/database/Metabolomics/MTBLS444/",Exper,"_VS_",Control,"/DEM_",Exper,"_VS_",Control,"_all.csv",sep = ""),quote = F,row.names = F,sep = "\t")
nrDEG_nona_deg<-nrDEG_nona[nrDEG_nona$Change!="Normal",]
nrDEG_nona_deg_sort<-nrDEG_nona_deg %>% arrange(desc(nrDEG_nona_deg$logFC))
colnames(nrDEG_nona_deg_sort)<-c("Metabolites","logFoldChange","AveExpr","t","pvalue","padj","B","VIP","Change")
write.table(nrDEG_nona_deg_sort,paste("/20TB/user13_projs/database/Metabolomics/MTBLS444/",Exper,"_VS_",Control,"/DEM_",Exper,"_VS_",Control,".csv",sep = ""),quote = F,row.names = F,sep = "\t")

rownames(nrDEG_nona_deg)<-nrDEG_nona_deg$Metabolites
#nrDEG_nona_deg$Metabolites<-NULL
nrDEG_nona_deg$KEGG<-count_all[rownames(nrDEG_nona_deg),"KEGG"]
nrDEG_nona_deg$Metabolites<-rownames(nrDEG_nona_deg)
nrDEG_nona_deg$FC<-2^nrDEG_nona_deg$logFC
nrDEG_nona_deg_up<-nrDEG_nona_deg[which(nrDEG_nona_deg$Change=="Up"),c("Metabolites","FC","KEGG")]
colnames(nrDEG_nona_deg_up)<-c("Metabolites","FoldChange","KEGG")
write.table(nrDEG_nona_deg_up,paste("/20TB/user13_projs/database/Metabolomics/MTBLS444/",Exper,"_VS_",Control,"/KEGG_input_up.xlsx",sep = ""),quote = F,row.names = F,sep = "\t")

nrDEG_nona_deg_down<-nrDEG_nona_deg[which(nrDEG_nona_deg$Change=="Down"),c("Metabolites","FC","KEGG")]
colnames(nrDEG_nona_deg_down)<-c("Metabolites","FoldChange","KEGG")
write.table(nrDEG_nona_deg_down,paste("/20TB/user13_projs/database/Metabolomics/MTBLS444/",Exper,"_VS_",Control,"/KEGG_input_down.xlsx",sep = ""),quote = F,row.names = F,sep = "\t")

#####Volcano#####
data<-nrDEG_nona

up_label <- paste("Up (", sum(data$Change ==  "Up"), ")", sep = "")
down_label<- paste("Down (", sum(data$Change == "Down"), ")", sep = "")
NOT_label<-paste("Unchanged", sep = "")

top_20 <- bind_rows(  
  data %>% filter(Change == 'Up')  %>% 
    top_n(n=10,wt=logFC),
  data %>%filter(Change == 'Down')  %>% 
    top_n(n=-10,wt=logFC)
)
data$Metabolites <- as.character(data$Metabolites)
data$label <- ifelse(data$Metabolites %in% top_20[,1], data$Metabolites, "")
volcano_p<-ggplot(data = data, aes(x = logFC, y = -log10(P.Value), color = Change)) +
  geom_point(alpha=0.4, size=4)+
  geom_vline(xintercept=c(-0.25,0.25),lty="dashed",col="black",lwd=0.5)+geom_hline(yintercept = -log10(0.05),lty="dashed",col="black",lwd=0.5)+
  labs(x="logFC",y="-log10(p-value)")+theme_classic()+
  theme(panel.border = element_rect(colour = "black", fill=NA, size=0.5),
        axis.line =element_blank(),
        axis.text = element_text(size = 14), 
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 14), 
        legend.text = element_text(size = 14), 
        legend.position = c(0.15,0.9),
        legend.title = element_blank())+
  scale_x_continuous(limits = c(min(data$logFC), -(min(data$logFC))))+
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
png(paste("/20TB/user13_projs/database/Metabolomics/MTBLS444/",Exper,"_VS_",Control,"/staticimg/Volcano.png",sep = ""), width = 8, height =7.7, units = "in", res = 300)  
print(volcano_p) 
dev.off()

#######heatmap#######
data<-nrDEG_nona

Exper<-strsplit(group_str,"-")[[1]][1]
Control<-strsplit(group_str,"-")[[1]][2]
count_data<-cbind(count_all[,sample_group_list[[Control]]],count_all[,sample_group_list[[Exper]]])
up_meta<-data[data$Change=="Up",]
down_meta<-data[data$Change=="Down",]
up_max_row<-ifelse(nrow(up_meta)>10,10,nrow(up_meta))
down_max_row<-ifelse(nrow(down_meta)>10,10,nrow(down_meta))

up10<-up_meta[order(-up_meta$logFC),][1:up_max_row,]
down10<-down_meta[order(down_meta$logFC),][1:down_max_row,]
top20<-bind_rows(up10,down10)

choose_diff <- count_data[match(top20[,"Metabolites"], rownames(count_data)), ]
choose_diff<-choose_diff[-1,]
#choose_diff_df<-column_to_rownames(choose_diff,var = "metabolite_identification")
#choose_diff$database_identifier<-NULL
#choose_diff$metabolite_identification<-NULL
sort_merge_data<-as.matrix(choose_diff)
data <- sort_merge_data
exp <- apply(data, 1, scale)
rownames(exp) <- colnames(data)
exp <- t(exp)
groupcolor<-c("#4D93F7","#EEAD0E")
names(groupcolor) <- c(Control,Exper)
col_fun <- colorRamp2(c(-2, 0, 2), c("navy", "white", "firebrick2"))
Group = rep(c(Control,Exper), times = c(length(sample_group_list[[Control]]),length(sample_group_list[[Exper]])))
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
heatmap_p<-draw(ht_list, merge_legend = TRUE, heatmap_legend_side = "top", annotation_legend_side = "top")
png(paste("/20TB/user13_projs/database/Metabolomics/MTBLS444/",Exper,"_VS_",Control,"/staticimg/Heatmap.png",sep = ""), width =15 , height = 4, units = "in", res = 300)  
print(heatmap_p)
dev.off()
