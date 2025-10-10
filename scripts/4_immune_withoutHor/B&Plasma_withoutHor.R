library(ggplot2)
library(tidyverse)
library(ggpubr)
library(cowplot)
library(ggbeeswarm)
library(ComplexHeatmap)
library(circlize)
library(ggsci)
library(RColorBrewer)
library(scales)

bmeta <- read.csv(gzfile('all_meta_20250519.csv.gz'),row.names = 1)
table(bmeta$level2_anno)
bmeta <- bmeta%>%filter(level2_anno%in%c('B','B_Plasma'))
table(bmeta$Hormonal_treatment)
bmeta_nohor <- bmeta%>%filter(Hormonal_treatment=='Not_applicable')

bmeta_nohor$Lesion_binary = ifelse(bmeta_nohor$Lesion_type_corrected%in%c('Bladder','Ovary','Peritoneum','Rectal_Serosa','Uterosacral ligament'),'No lesion locations',
                                 ifelse(bmeta_nohor$Lesion_type_corrected=='EcPA','EcE',
                                        ifelse(bmeta_nohor$Lesion_type_corrected=='cEuE','EuE',bmeta_nohor$Lesion_type_corrected)))
bmeta_nohor$Lesion_binary = factor(bmeta_nohor$Lesion_binary,levels = c('EuE','EcE','OE','No lesion locations'))

bmeta_nohor$level3_ordered = factor(bmeta_nohor$level3_ordered,levels = c('B_Naive','B_Memory','B_GC','B_Plasma'))
res.chisq <- chisq.test(table(bmeta_nohor$level3_ordered, bmeta_nohor$Lesion_binary))
res.chisq <- chisq.test(table(bmeta_nohor$level3_ordered, bmeta_nohor$Lesion_binary))
R.oe <- (res.chisq$observed) / (res.chisq$expected)

brewer.pal(9,'OrRd')
p1 <-pheatmap::pheatmap(R.oe,
                        cluster_rows = FALSE,
                        color  = c("#FEE8C8", "#FDBB84", "#FC8D59", "#EF6548"),
                        breaks = c(0, 1, 1.5, 2,2.5),
                        cluster_cols = FALSE,
                        angle_col = 90,
                        cellwidth = 20,cellheight = 20,
                        fontsize = 10, border_color = "white",
                        display_numbers = matrix(ifelse(R.oe > 2, "+++", ifelse(R.oe > 1.5, "++", ifelse(R.oe > 1, "+", "+/-"))), nrow(R.oe)),
                        #display_numbers = round(R.oe,2),
                        number_color = "black"
)
p1
pdf('B_lesion_props_Roe_nohor.pdf',width = 3.5,height = 4)
p1
dev.off()

