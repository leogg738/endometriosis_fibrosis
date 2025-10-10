library(ggplot2)
library(tidyverse)
library(ggpubr)
library(cowplot)
library(ggbeeswarm)
library(ComplexHeatmap)
library(RColorBrewer)
library(scales)
library(ggrepel)
library(ggrastr)
library(ggsci)


OE_EnS = read.csv('pseudoDEG/OEvsEuE_EnS_noHor_pseudoDEG.csv')
OE_EnS$FDR = p.adjust(OE_EnS$pvalue, method = "BH")


OE_EnS$highlight <- 'no'

gene_list <- c('STAR','C7','GATA6','C3','S100A10','KRT18','KLF2','FKBP5','NNMT','PROX1','RUNX1','CDKN1A',
               'OLFM1','MME')
for (nn in gene_list) {
  OE_EnS[which(OE_EnS$X == nn),'highlight'] <- 'yes'
}


p<- OE_EnS%>%ggplot(aes(log2FoldChange,-log10(FDR)))+
  ggrastr::geom_point_rast(aes(size=-log10(FDR),color=log2FoldChange))+
  geom_hline(yintercept = -log10(0.05),linetype='dashed')+
  geom_vline(xintercept = 1,linetype='dashed')+
  geom_vline(xintercept = -1,linetype='dashed')+
  scale_color_viridis_c(option = 'A')+
  theme_cowplot(font_size = 12)+
  geom_text_repel(data =  OE_EnS %>% filter(highlight == 'yes'),
                  aes(x = log2FoldChange, y = -log10(FDR), label = X),
                  box.padding = 0.5,
                  nudge_x = 0.5,
                  nudge_y = 0.2,
                  segment.curvature = -0.1,
                  segment.ncp = 3,
                  segment.angle = 10,
                  direction = "y", 
                  hjust = "left",
                  force = 10,
                  point.padding = 1
  )
ggsave('OEvsEuE_EnS_pseudoDEG_volcano.pdf',p,width = 7,height = 6)


EcE_EnS = read.csv('pseudoDEG/EcEvsEuE_EnS_noHor_pseudoDEG.csv')
EcE_EnS$FDR = p.adjust(EcE_EnS$pvalue, method = "BH")
EcE_EnS$highlight <- 'no'

gene_list <- c('SFRP2','CD9','C3','TAGLN','KLF2','IGF2BP2','KRT18','GATA6','KLF5','NNMT','PERP','PTGIS','DES','RSPO3','S100A10',
               'FOXL2')
for (nn in gene_list) {
  EcE_EnS[which(EcE_EnS$X == nn),'highlight'] <- 'yes'
}


p<- EcE_EnS%>%ggplot(aes(log2FoldChange,-log10(FDR)))+
  ggrastr::geom_point_rast(aes(size=-log10(FDR),color=log2FoldChange))+
  geom_hline(yintercept = -log10(0.05),linetype='dashed')+
  geom_vline(xintercept = 1,linetype='dashed')+
  geom_vline(xintercept = -1,linetype='dashed')+
  scale_color_viridis_c(option = 'A')+
  theme_cowplot(font_size = 12)+
  geom_text_repel(data =  EcE_EnS %>% filter(highlight == 'yes'),
                  aes(x = log2FoldChange, y = -log10(FDR), label = X),
                  box.padding = 0.5,
                  nudge_x = 0.5,
                  nudge_y = 0.2,
                  segment.curvature = -0.1,
                  segment.ncp = 3,
                  segment.angle = 10,
                  direction = "y", 
                  hjust = "left",
                  force = 10,
                  point.padding = 1
  )
p
ggsave('EcEvsEuE_EnS_pseudoDEG_volcano.pdf',p,width = 7,height = 6)


OE_Epi = read.csv('pseudoDEG/OEvsEuE_Epi_noHor_pseudoDEG.csv')
OE_Epi$FDR = p.adjust(OE_Epi$pvalue, method = "BH")
OE_Epi$highlight <- 'no'

gene_list <- c('CXCL6','CXCL5','MUC5AC','FN1','SAA1','KRT17','HLA-DPB1','IL1RN','HLA-DRB1','IL32','CD74','S100A4',
               'TRH','PGR')
for (nn in gene_list) {
  OE_Epi[which(OE_Epi$X == nn),'highlight'] <- 'yes'
}


p<- OE_Epi%>%ggplot(aes(log2FoldChange,-log10(FDR)))+
  ggrastr::geom_point_rast(aes(size=-log10(FDR),color=log2FoldChange))+
  geom_hline(yintercept = -log10(0.05),linetype='dashed')+
  geom_vline(xintercept = 1,linetype='dashed')+
  geom_vline(xintercept = -1,linetype='dashed')+
  scale_color_viridis_c(option = 'A')+
  theme_cowplot(font_size = 12)+
  geom_text_repel(data =  OE_Epi %>% filter(highlight == 'yes'),
                  aes(x = log2FoldChange, y = -log10(FDR), label = X),
                  box.padding = 0.5,
                  nudge_x = 0.5,
                  nudge_y = 0.2,
                  segment.curvature = -0.1,
                  segment.ncp = 3,
                  segment.angle = 10,
                  direction = "y", 
                  hjust = "left",
                  force = 10,
                  point.padding = 1
  )
p
ggsave('OEvsEuE_Epi_pseudoDEG_volcano.pdf',p,width = 7,height = 6)


EcE_Epi = read.csv('pseudoDEG/EcEvsEuE_Epi_noHor_pseudoDEG.csv')
EcE_Epi$FDR = p.adjust(EcE_Epi$pvalue, method = "BH")


######################################################
EnS_intersector <- intersect(EcE_EnS$X,OE_EnS$X)
EnS_intersector <- intersect(EcE_EnS[EcE_EnS$FDR<0.05,]$X,OE_EnS[OE_EnS$FDR<0.05,]$X)

EnS_merge = merge(EcE_EnS[EcE_EnS$X%in%EnS_intersector,],OE_EnS[OE_EnS$X%in%EnS_intersector,],by = 'X')
EnS_merge$point_color = 'ns'
EnS_merge$point_color[which((EnS_merge$FDR.x<0.05)&(abs(EnS_merge$log2FoldChange.x)>1))] = 'EcE_pos'
EnS_merge$point_color[which((EnS_merge$FDR.y<0.05)&(abs(EnS_merge$log2FoldChange.y)>1))] = 'OE_pos'
EnS_merge$point_color[which((EnS_merge$FDR.x<0.05)&(abs(EnS_merge$log2FoldChange.x)>1)&
                            (EnS_merge$FDR.y<0.05)&(abs(EnS_merge$log2FoldChange.y)>1))] = 'both_pos'

EnS_merge$highlight <- 'no'

gene_list <- c("C3","C7","DES","GATA6","S100A10","NNMT","KLF2","KLF5","KRT18",'PLOD2','ITGA11')
for (nn in gene_list) {
  EnS_merge[which(EnS_merge$X == nn),'highlight'] <- 'yes'
}

p<-EnS_merge%>%ggplot()+
  geom_point(EnS_merge%>%filter(point_color=='ns'),mapping=aes(log2FoldChange.x,log2FoldChange.y),color='grey',size=2)+
  geom_point(EnS_merge%>%filter(point_color!='ns'),mapping=aes(log2FoldChange.x,log2FoldChange.y,fill=point_color),shape=21,size=2)+
  geom_hline(yintercept = 0,linetype='dashed')+
  geom_vline(xintercept = 0,linetype='dashed')+
  scale_fill_manual(values = c("#009E73", '#EECC66','#6699CC'))+
  scale_x_continuous(breaks = seq(-3, 6, 1) ) +
  scale_y_continuous(breaks = seq(-3, 6, 1) ) +
  labs(x='EcE versus EuE\n Pseudobulk DEGs log2FoldChange',
       y='OE versus EuE\n Pseudobulk DEGs log2FoldChange',
       title = 'EnS')+
  geom_text_repel(data =  EnS_merge %>% filter(highlight == 'yes'),
                  aes(log2FoldChange.x,log2FoldChange.y, label = X),
                  color = "black",
                  max.overlaps = 15,
                  min.segment.length = unit(0, 'lines'),
                  box.padding = 0.5,
                  segment.curvature = 0.1,
                  segment.ncp = 3,
                  segment.angle = 20
  )+
  theme_cowplot(font_size = 12)
p <- ggrastr::rasterise(p,layers = 'Point',dpi = 300)
ggsave('EnS_pseudoDEG_volcano.pdf',p,width = 6,height = 5)

#######################################################
Epi_intersector <- intersect(EcE_Epi$X,OE_Epi$X)
Epi_intersector <- intersect(EcE_Epi[EcE_Epi$FDR<0.05,]$X,OE_Epi[OE_Epi$FDR<0.05,]$X)

Epi_merge = merge(EcE_Epi[EcE_Epi$X%in%Epi_intersector,],OE_Epi[OE_Epi$X%in%Epi_intersector,],by = 'X')
Epi_merge$point_color = 'ns'
Epi_merge$point_color[which((Epi_merge$FDR.x<0.05)&(abs(Epi_merge$log2FoldChange.x)>1))] = 'EcE_pos'
Epi_merge$point_color[which((Epi_merge$FDR.y<0.05)&(abs(Epi_merge$log2FoldChange.y)>1))] = 'OE_pos'
Epi_merge$point_color[which((Epi_merge$FDR.x<0.05)&(abs(Epi_merge$log2FoldChange.x)>1)&
                              (Epi_merge$FDR.y<0.05)&(abs(Epi_merge$log2FoldChange.y)>1))] = 'both_pos'

Epi_merge$highlight <- 'no'

gene_list <- c('CXCL6','CXCL5','MUC1','FN1','SAA1','KRT17','HLA-DPB1','IL1RN','HLA-DRB1','IL32','CD74','S100A4',
               'CCDC65','CCDC153','CCDC198','CCDC8','CCDC114','CCDC82','CCDC88C')
for (nn in gene_list) {
  Epi_merge[which(Epi_merge$X == nn),'highlight'] <- 'yes'
}

p<-Epi_merge%>%ggplot()+
  geom_point(Epi_merge%>%filter(point_color=='ns'),mapping=aes(log2FoldChange.x,log2FoldChange.y),color='grey',size=2)+
  geom_point(Epi_merge%>%filter(point_color!='ns'),mapping=aes(log2FoldChange.x,log2FoldChange.y,fill=point_color),shape=21,size=2)+
  geom_hline(yintercept = 0,linetype='dashed')+
  geom_vline(xintercept = 0,linetype='dashed')+
  scale_fill_manual(values = c("#009E73", '#EECC66','#6699CC'))+
  scale_x_continuous(breaks = seq(-7, 6, 1),limits = c(-4,6) ) +
  scale_y_continuous(breaks = seq(-7, 6, 1),limits = c(-4,6) ) +
  labs(x='EcE versus EuE\n Pseudobulk DEGs log2FoldChange',
       y='OE versus EuE\n Pseudobulk DEGs log2FoldChange',
       title = 'Epithelial')+
  geom_text_repel(data =  Epi_merge %>% filter(highlight == 'yes'),
                  aes(log2FoldChange.x,log2FoldChange.y, label = X),
                  color = "black",
                  max.overlaps = 15,
                  min.segment.length = unit(0, 'lines'),
                  box.padding = 0.5,
                  segment.curvature = 0.1,
                  segment.ncp = 3,
                  segment.angle = 20
  )+
  theme_cowplot(font_size = 12)
p <- ggrastr::rasterise(p,layers = 'Point',dpi = 300)
ggsave('Epi_pseudoDEG_volcano.pdf',p,width = 6,height = 5)


##########################################
library(tidyr)
progeny_OEvsEuE_EnS <- read.csv('pseudoDEG/OEvsEuE_EnS_noHor_pseudoDEG_progeny.csv',row.names = 1)
progeny_OEvsEuE_EnS <- as.data.frame(t(progeny_OEvsEuE_EnS))
colnames(progeny_OEvsEuE_EnS) <- 'OEvsEuE_EnS'

progeny_OEvsEuE_Epi <- read.csv('pseudoDEG/OEvsEuE_Epi_noHor_pseudoDEG_progeny.csv',row.names = 1)
progeny_OEvsEuE_Epi <- as.data.frame(t(progeny_OEvsEuE_Epi))
colnames(progeny_OEvsEuE_Epi) <- 'OEvsEuE_Epi'

progeny_EcEvsEuE_EnS <- read.csv('pseudoDEG/EcEvsEuE_EnS_noHor_pseudoDEG_progeny.csv',row.names = 1)
progeny_EcEvsEuE_EnS <- as.data.frame(t(progeny_EcEvsEuE_EnS))
colnames(progeny_EcEvsEuE_EnS) <- 'EcEvsEuE_EnS'

progeny_EcEvsEuE_Epi <- read.csv('pseudoDEG/EcEvsEuE_Epi_noHor_pseudoDEG_progeny.csv',row.names = 1)
progeny_EcEvsEuE_Epi <- as.data.frame(t(progeny_EcEvsEuE_Epi))
colnames(progeny_EcEvsEuE_Epi) <- 'EcEvsEuE_Epi'

all_progeny = cbind(progeny_OEvsEuE_EnS,progeny_OEvsEuE_Epi,progeny_EcEvsEuE_EnS,progeny_EcEvsEuE_Epi)
all_progeny$activity = rownames(all_progeny)
all_progeny <- pivot_longer(all_progeny,names_to = 'group',values_to = 'activity_score',cols = -c('activity'))

progeny_score <- all_progeny %>%
  group_by(activity) %>%  # 过滤 fibroblast 行
  summarise(
    total_activity = sum(activity_score),
    
  ) %>%
  arrange(desc(total_activity)) 

all_progeny$activity <- factor(all_progeny$activity,levels =progeny_score$activity)



p1<-all_progeny %>% ggplot(aes(activity_score,activity))+geom_col(aes(fill=activity_score))+
  facet_wrap(~group,ncol = 4,scales = 'free_x')+
  scale_fill_gradient2(low = 'blue',mid = 'white',high = 'red',midpoint = 0)+
  geom_vline(xintercept = 0,linetype='dashed')+
  theme(panel.grid = element_blank(),
        text = element_text(size = 12,colour = 'black'))+
  labs(x='Score',y='Pathway')
ggsave('EnS&Epi_pseudoDEG_progeny_barplot.pdf',p1,width = 300,height = 100,units = 'mm')
  
