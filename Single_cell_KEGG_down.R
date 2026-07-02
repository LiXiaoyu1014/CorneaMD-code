#KEGG down
# Import necessary libraries
library(ggplot2)
library(dplyr)


# Parse command line arguments
args <- commandArgs(trailingOnly = TRUE)

# Assign variables from command line arguments
go_path <- args[1]
gene_names_str  <- args[2]
savepath <- args[3]


# test
# go_path <- '/Users/jokertzw/code/cornea/cell_web/transcriptomics/static/datasets/GSE142538/mRNA/Pre_S_VS_Control/GO_down.csv'
# gene_names_str  <- "GO:0048511,GO:0007623"
# savepath <- '/Users/jokertzw/code/cornea/cell_web/transcriptomics/static/datasets/GSE142538/mRNA/Pre_S_VS_Control/GO_down.png'

gene_names <- unlist(strsplit(gene_names_str, ","))

data<-read.csv(go_path, check.names = FALSE)
data$Description<-sub("(.)", "\\U\\1",data$Description,perl=TRUE) 
# Filter the data to only include rows with the selected gene IDs
filtered_data <- data[data$ID %in% gene_names, ]

labels=filtered_data[order(filtered_data$Count),"Description"]
filtered_data$Description = factor(filtered_data$Description,levels=labels)

p<-ggplot(filtered_data,aes(parse_ratio(GeneRatio), Description)) + 
  geom_point(aes(size=Count,fill=-log10(pvalue)),shape=21)+
  scale_fill_gradient(low="#EFEFFF",high="#0000AA")+
  labs(
    color=expression(-log[10](P.value)),x="Gene ratio",
    size="Gene count")+scale_size_continuous(range = c(4,8))+
  theme_bw()+theme_classic()+
  theme(panel.grid=element_blank(),panel.background=element_rect(color="black", fill="transparent"),
        axis.text = element_text(size = rel(1.4),color = "black"),
        axis.title.x = element_text(size=rel(1.4),color = "black"),
        axis.title.y = element_blank(), 
        legend.text = element_text(size=12,color = "black"),
        title =element_text(size=12))+scale_y_discrete(labels = function(x){stringr::str_wrap(x,width = 42)})

ggsave(savepath,width =8.5,height = 5,p)