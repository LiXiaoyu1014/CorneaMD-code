library(tidyverse)
library(rtracklayer)
library(ChIPseeker)
#library(TxDb.Hsapiens.UCSC.hg38.knownGene)# 根据物种选择
library(TxDb.Hsapiens.UCSC.hg19.knownGene)
library()
library(org.Hs.eg.db)

####H3K4me1####
island <- read_tsv("/20TB/user13_projs/database/epigenomics/GSE43499_chipseq_4/GSM1064373_H3K4me1FDR.05.interval.txt",
                   col_names = c("chr","start","end",
                                 "chip","input","p","fold","fdr"),
                   comment = "#")

gr <- makeGRangesFromDataFrame(island, keep.extra.columns = TRUE)

# Filter（FDR<0.01 && legth>=200 bp）
gr.filt <- gr[gr$fdr < 0.01 & width(gr) >= 200]

##peaks annotation##
txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene
peakAnno <- annotatePeak(gr.filt, tssRegion = c(-3000, 3000),
                         TxDb = txdb, annoDb = "org.Hs.eg.db")

plotAnnoPie(peakAnno,border=NA)
ggsave(filename = "/20TB/user13_projs/database/epigenomics/GSE43499_chipseq_4/H3K4me1_peakanno_pie.png" ,dpi = 300,width = 6, height = 3.3) 

#plotDistToTSS(peakAnno)

# annotation table
peakanno_df<-as.data.frame(peakAnno)
peakanno_df_sub<-peakanno_df[,c("seqnames","start","end","SYMBOL","annotation","fold","p","fdr")]
colnames(peakanno_df_sub)<-c("Chromosome","Start","End","Gene","Annotation","Fold_enrichment","p-value","FDR")
peakanno_df_sub_sort<-peakanno_df_sub %>% arrange(desc(Fold_enrichment))
write_csv(peakanno_df_sub_sort,"/20TB/user13_projs/database/epigenomics/GSE43499_chipseq_4/H3K4me1_peak_annotation.csv")

#####GO/KEGG enrichment#####
library(clusterProfiler)

genes <- as.data.frame(peakAnno)$geneId %>% na.omit()
ego <- enrichGO(gene = genes,
                OrgDb = org.Hs.eg.db,
                keyType = "ENTREZID",
                ont = "ALL",
                pAdjustMethod = "BH",
                pvalueCutoff = 0.05)
ego.gene<-setReadable(ego, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
ego.result <- ego.gene@result 
ego.result.sort <- ego.result %>% arrange(pvalue)
write.csv(ego.result.sort,"/20TB/user13_projs/database/epigenomics/GSE43499_chipseq_4/H3K4me1_go.csv",quote = F,row.names = F)

ekegg <- enrichKEGG(gene = genes,
                   organism = 'hsa', 
                   pvalueCutoff = 0.05,
                   keyType = 'kegg')
kegg<-setReadable(ekegg, OrgDb ="org.Hs.eg.db", keyType="ENTREZID")
ekegg.result <- kegg@result 
ekegg.result.sort <- ekegg.result %>% arrange(pvalue)

write.csv(ekegg.result.sort[,-c(1,2)],"/20TB/user13_projs/database/epigenomics/GSE43499_chipseq_4/H3K4me1_kegg.csv",quote = F,row.names = F)


####H3K4me3####
island <- read_tsv("/20TB/user13_projs/database/epigenomics/GSE43499_chipseq_4/GSM1064374_H3K4me3FDR.05.interval.txt",
                   col_names = c("chr","start","end","chip","input","p","fold","fdr"),comment = "#")

gr <- makeGRangesFromDataFrame(island, keep.extra.columns = TRUE)
gr.filt <- gr[gr$fdr < 0.01 & width(gr) >= 200]
txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene
peakAnno <- annotatePeak(gr.filt, tssRegion = c(-3000, 3000),TxDb = txdb, annoDb = "org.Hs.eg.db")

plotAnnoPie(peakAnno,border=NA)
peakanno_df<-as.data.frame(peakAnno)
peakanno_df_sub<-peakanno_df[,c("seqnames","start","end","SYMBOL","annotation","fold","p","fdr")]
colnames(peakanno_df_sub)<-c("Chromosome","Start","End","Gene","Annotation","Fold_enrichment","p-value","FDR")
peakanno_df_sub_sort<-peakanno_df_sub %>% arrange(desc(Fold_enrichment))
write_csv(peakanno_df_sub_sort,"/20TB/user13_projs/database/epigenomics/GSE43499_chipseq_4/H3K4me3_peak_annotation.csv")

#####GO/KEGG enrichment#####
library(clusterProfiler)

genes <- as.data.frame(peakAnno)$geneId %>% na.omit()
ego <- enrichGO(gene = genes,
                OrgDb = org.Hs.eg.db,
                keyType = "ENTREZID",
                ont = "ALL",
                pAdjustMethod = "BH",
                pvalueCutoff = 0.05)
ego.gene<-setReadable(ego, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
ego.result <- ego.gene@result 
ego.result.sort <- ego.result %>% arrange(pvalue)
write.csv(ego.result.sort,"/20TB/user13_projs/database/epigenomics/GSE43499_chipseq_4/H3K4me3_go.csv",quote = F,row.names = F)

ekegg <- enrichKEGG(gene = genes,
                    organism = 'hsa', 
                    pvalueCutoff = 0.05,
                    keyType = 'kegg')
kegg<-setReadable(ekegg, OrgDb ="org.Hs.eg.db", keyType="ENTREZID")
ekegg.result <- kegg@result 
ekegg.result.sort <- ekegg.result %>% arrange(pvalue)
write.csv(ekegg.result.sort[,-c(1,2)],"/20TB/user13_projs/database/epigenomics/GSE43499_chipseq_4/H3K4me3_kegg.csv",quote = F,row.names = F)


#####H3K27Ac#####
island <- read_tsv("/20TB/user13_projs/database/epigenomics/GSE43499_chipseq_4/GSM1064375_H3K27AcFDR.05.interval.txt",
                   col_names = c("chr","start","end","chip","input","p","fold","fdr"),comment = "#")

gr <- makeGRangesFromDataFrame(island, keep.extra.columns = TRUE)
gr.filt <- gr[gr$fdr < 0.01 & width(gr) >= 200]
txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene
peakAnno <- annotatePeak(gr.filt, tssRegion = c(-3000, 3000),TxDb = txdb, annoDb = "org.Hs.eg.db")
plotAnnoPie(peakAnno,border=NA)

peakanno_df<-as.data.frame(peakAnno)
peakanno_df_sub<-peakanno_df[,c("seqnames","start","end","SYMBOL","annotation","fold","p","fdr")]
colnames(peakanno_df_sub)<-c("Chromosome","Start","End","Gene","Annotation","Fold_enrichment","p-value","FDR")
peakanno_df_sub_sort<-peakanno_df_sub %>% arrange(desc(Fold_enrichment))
write_csv(peakanno_df_sub_sort,"/20TB/user13_projs/database/epigenomics/GSE43499_chipseq_4/H3K27Ac/H3K27Ac_peak_annotation.csv")

#####GO/KEGG enrichment#####
library(clusterProfiler)
genes <- as.data.frame(peakAnno)$geneId %>% na.omit()
ego <- enrichGO(gene = genes,
                OrgDb = org.Hs.eg.db,
                keyType = "ENTREZID",
                ont = "ALL",
                pAdjustMethod = "BH",
                pvalueCutoff = 0.05)
ego.gene<-setReadable(ego, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
ego.result <- ego.gene@result 
ego.result.sort <- ego.result %>% arrange(pvalue)
write.csv(ego.result.sort,"/20TB/user13_projs/database/epigenomics/GSE43499_chipseq_4/H3K27Ac_go.csv",quote = F,row.names = F)

ekegg <- enrichKEGG(gene = genes,
                    organism = 'hsa', 
                    pvalueCutoff = 0.05,
                    keyType = 'kegg')
kegg<-setReadable(ekegg, OrgDb ="org.Hs.eg.db", keyType="ENTREZID")
ekegg.result <- kegg@result 
ekegg.result.sort <- ekegg.result %>% arrange(pvalue)
write.csv(ekegg.result.sort[,-c(1,2)],"/20TB/user13_projs/database/epigenomics/GSE43499_chipseq_4/H3K27Ac_kegg.csv",quote = F,row.names = F)


####super enhancer####
library(clusterProfiler)
se_gene<-read.table("/170T/datasharing/chipseq_data/GSE43499/new_analysis/ROSE_result/candidate_enhancers_forROSE_SuperStitched_GENE_TO_REGION.txt",header = 1)
se_gene_list<-se_gene$GENE_NAME
ego <- enrichGO(gene = se_gene_list,
                OrgDb = org.Hs.eg.db,
                keyType = "SYMBOL",
                ont = "ALL",
                pAdjustMethod = "BH",
                pvalueCutoff = 0.05)
ego.result <- ego@result
ego.result.sort <- ego.result %>% arrange(pvalue)
#write.csv(ego.result.sort,"/20TB/user13_projs/database/epigenomics/GSE43499_chipseq_4/SE_go.csv",quote = F,row.names = F)
ego.result.sort$Description<-sub("(.)", "\\U\\1",ego.result.sort$Description,perl=TRUE) 
write.table(ego.result.sort,"/20TB/user13_projs/database/epigenomics/GSE43499_chipseq_4/SE_go.xlsx",sep = "\t",row.names = F)

entrezIDs <- bitr(se_gene_list, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
ekegg <- enrichKEGG(gene = entrezIDs$ENTREZID,
                    organism = 'hsa', 
                    pvalueCutoff = 0.05,
                    keyType = 'kegg',)
kegg<-setReadable(ekegg, OrgDb ="org.Hs.eg.db", keyType="ENTREZID")
ekegg.result <- kegg@result
ekegg.result.sort <- ekegg.result %>% arrange(pvalue)
ekegg.result.sort$Description<-sub("(.)", "\\U\\1",ekegg.result.sort$Description,perl=TRUE) 
#write.csv(ekegg.result.sort[,-c(1,2)],"/20TB/user13_projs/database/epigenomics/GSE43499_chipseq_4/SE_kegg.csv",quote = F,row.names = F)
write.table(ekegg.result.sort[,-c(1,2)],"/20TB/user13_projs/database/epigenomics/GSE43499_chipseq_4/SE_kegg.xlsx",sep = "\t",row.names = F)

####Typical enhancer####
te_gene<-read.table("/170T/datasharing/chipseq_data/GSE43499/new_analysis/ROSE_result/candidate_enhancers_forROSE_TypicalStitched_GENE_TO_REGION.txt",header = 1)
te_gene_list<-te_gene$GENE_NAME
ego <- enrichGO(gene = te_gene_list,
                OrgDb = org.Hs.eg.db,
                keyType = "SYMBOL",
                ont = "ALL",
                pAdjustMethod = "BH",
                pvalueCutoff = 0.05)
ego.result <- ego.gene@result 
ego.result.sort <- ego.result %>% arrange(pvalue)
ego.result.sort$Description<-str_to_sentence(ego.result.sort$Description)
ego.result.sort$Description<-sub("(.)", "\\U\\1",ego.result.sort$Description,perl=TRUE) 
#write.csv(ego.result.sort,"/20TB/user13_projs/database/epigenomics/GSE43499_chipseq_4/TE_go.csv",quote = F,row.names = F)
write.table(ego.result.sort,"/20TB/user13_projs/database/epigenomics/GSE43499_chipseq_4/TE_go.xlsx",sep = "\t",row.names = F)

entrezIDs <- bitr(te_gene_list, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
ekegg <- enrichKEGG(gene = entrezIDs$ENTREZID,
                    organism = 'hsa',
                    pvalueCutoff = 0.05,
                    keyType = 'kegg',)
kegg<-setReadable(ekegg, OrgDb ="org.Hs.eg.db", keyType="ENTREZID")
ekegg.result <- kegg@result 
ekegg.result.sort <- ekegg.result %>% arrange(pvalue)
#write.csv(ekegg.result.sort[,-c(1,2)],"/20TB/user13_projs/database/epigenomics/GSE43499_chipseq_4/TE_kegg.csv",quote = F,row.names = F)
write.table(ekegg.result.sort[,-c(1,2)],"/20TB/user13_projs/database/epigenomics/GSE43499_chipseq_4/TE_kegg.xlsx",sep = "\t",row.names = F)


