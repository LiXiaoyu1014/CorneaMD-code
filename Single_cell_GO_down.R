#GO down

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

p<- ggplot(filtered_data, mapping=aes(reorder(Description,-log10(pvalue)),-log10(pvalue)))+
  geom_bar(stat="identity",width=0.6,fill = alpha('#0000AA',0.9))+
  theme_classic()+labs(x="")+coord_flip()+labs(x="",y="-log10(P value)")+
  theme(axis.text.x = element_text(size=16,colour = "black"),
        axis.text.y = element_text(size=16,colour = "black"),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16),
  )+scale_x_discrete(labels = function(y){stringr::str_wrap(y,width = 50)})

ggsave(savepath,width = 8.5,height = 5, p)


