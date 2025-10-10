library(ggplot2)
library(tidyverse)
library(ggpubr)
library(cowplot)
library(ggbeeswarm)
library(RColorBrewer)
library(scales)
library(patchwork)
library(data.table)
library(ggrepel)

gene_df = fread("cnmf/EM_cNMF_v3.gene_spectra_score.k_33.dt_0_3.txt",sep = '\t',header = T)
gene_df$V1 = paste0('cNMF_',gene_df$V1)
gene_df = column_to_rownames(gene_df,var = 'V1')

gene_df = t(gene_df)
#cnmf1
gene_df = gene_df%>%as.data.frame()
gene_df$name = rownames(gene_df)

#####cnmf1
gene_df <- gene_df %>%
  arrange(desc(cNMF_1)) %>%
  mutate(rank = row_number())

rownames(gene_df)[1:20]
label_gene = c("STAR","GAS5","FHL2","NPM1","PEG3","VIM","ST13","RBP1","TCEAL4")
gene_df$highlight = 'No'
gene_df$highlight[which(gene_df$name%in%label_gene)] = 'Yes'

p1<-gene_df%>%
  ggplot(aes(rank,cNMF_1,color=highlight))+
  ggrastr::geom_point_rast(size=2)+
  theme_bw()+
  scale_color_manual(values = c('#D3D3D3',"#0000CD"))+
  theme(panel.grid = element_blank())+
  labs(x='Ranked genes in factor')+
  guides(color='none')+
  geom_text_repel(
    data = gene_df%>%filter(name%in%label_gene),
    aes(x = rank, y = cNMF_1, label = name),
    size = 3,
    max.overlaps = Inf,
    color = "black",
    direction = "y",            # 仅在垂直方向调整位置
    nudge_x =10000,
    hjust = 0,# 初始向上偏移量（根据数据范围调整）
    xlim = c(NA, Inf),
  )

ggsave('cnmf_1_gene_contribut.pdf',p1,width = 90,height = 80,units = 'mm')

#####cnmf5
gene_df <- gene_df %>%
  arrange(desc(cNMF_5)) %>%
  mutate(rank = row_number())

rownames(gene_df)[1:20]
label_gene = c("DCN","SFRP2","IGFBP6","PDGFRL","SERPINF1","MGP","PI16","C1R","FBLN2",
               "MFAP5","ADH1B","PCOLCE2")
gene_df$highlight = 'No'
gene_df$highlight[which(gene_df$name%in%label_gene)] = 'Yes'

p2<-gene_df%>%
  ggplot(aes(rank,cNMF_5,color=highlight))+
  ggrastr::geom_point_rast(size=2)+
  theme_bw()+
  scale_color_manual(values = c('#D3D3D3',"#6B8D45"))+
  theme(panel.grid = element_blank())+
  labs(x='Ranked genes in factor')+
  guides(color='none')+
  geom_text_repel(
    data = gene_df%>%filter(name%in%label_gene),
    aes(x = rank, y = cNMF_5, label = name),
    size = 3,
    max.overlaps = Inf,
    color = "black",
    direction = "y",            # 仅在垂直方向调整位置
    nudge_x =10000,
    hjust = 0,# 初始向上偏移量（根据数据范围调整）
    xlim = c(NA, Inf),
  )
p2
ggsave('cnmf_5_gene_contribut.pdf',p1,width = 90,height = 80,units = 'mm')
#####cnmf6
gene_df <- gene_df %>%
  arrange(desc(cNMF_6)) %>%
  mutate(rank = row_number())

rownames(gene_df)[1:20]
label_gene = c( "SPARC","COL3A1","CRABP2","COL1A1","COL1A2","POSTN","COL5A1" ,"KDELR3","RCN3" ,"LOX","CERCAM","MXRA5","LGALS1"
                  ,"ADAM12","MMP23B")
gene_df$highlight = 'No'
gene_df$highlight[which(gene_df$name%in%label_gene)] = 'Yes'

p3<-gene_df%>%
  ggplot(aes(rank,cNMF_6,color=highlight))+
  ggrastr::geom_point_rast(size=2)+
  theme_bw()+
  scale_color_manual(values = c('#D3D3D3','#dfb3e4'))+
  theme(panel.grid = element_blank())+
  labs(x='Ranked genes in factor')+
  guides(color='none')+
  geom_text_repel(
    data = gene_df%>%filter(name%in%label_gene),
    aes(x = rank, y = cNMF_6, label = name),
    size = 3,
    max.overlaps = Inf,
    color = "black",
    direction = "y",            # 仅在垂直方向调整位置
    nudge_x =10000,
    hjust = 0,# 初始向上偏移量（根据数据范围调整）
    xlim = c(NA, Inf),
  )
p3
ggsave('cnmf_6_gene_contribut.pdf',p3,width = 90,height = 80,units = 'mm')
###cnmf7
gene_df <- gene_df %>%
  arrange(desc(cNMF_7)) %>%
  mutate(rank = row_number())

rownames(gene_df)[1:20]
label_gene = c( "RAMP1","RORB","MMP11","RBP1","MMP10","WNT2", "ALDH1A2","IGF2","TIMP3","MME")
gene_df$highlight = 'No'
gene_df$highlight[which(gene_df$name%in%label_gene)] = 'Yes'

p4<-gene_df%>%
  ggplot(aes(rank,cNMF_7,color=highlight))+
  ggrastr::geom_point_rast(size=2)+
  theme_bw()+
  scale_color_manual(values = c('#D3D3D3','#ef972b'))+
  theme(panel.grid = element_blank())+
  labs(x='Ranked genes in factor')+
  guides(color='none')+
  geom_text_repel(
    data = gene_df%>%filter(name%in%label_gene),
    aes(x = rank, y = cNMF_7, label = name),
    size = 3,
    max.overlaps = Inf,
    color = "black",
    direction = "y",            # 仅在垂直方向调整位置
    nudge_x =10000,
    hjust = 0,# 初始向上偏移量（根据数据范围调整）
    xlim = c(NA, Inf),
  )
p4
ggsave('cnmf_7_gene_contribut.pdf',p4,width = 90,height = 80,units = 'mm')
####cnmf9
gene_df <- gene_df %>%
  arrange(desc(cNMF_9)) %>%
  mutate(rank = row_number())

rownames(gene_df)[1:20]
label_gene = c(  "COL10A1", "FNDC1", "LAMP5","BGN", "CTHRC1","IGFBP2","HOPX","RARRES2",
                "SDC1","SFRP4", "FN1")
gene_df$highlight = 'No'
gene_df$highlight[which(gene_df$name%in%label_gene)] = 'Yes'

p5<-gene_df%>%
  ggplot(aes(rank,cNMF_9,color=highlight))+
  ggrastr::geom_point_rast(size=2)+
  theme_bw()+
  scale_color_manual(values = c('#D3D3D3','#629fbe'))+
  theme(panel.grid = element_blank())+
  labs(x='Ranked genes in factor')+
  guides(color='none')+
  geom_text_repel(
    data = gene_df%>%filter(name%in%label_gene),
    aes(x = rank, y = cNMF_9, label = name),
    size = 3,
    max.overlaps = Inf,
    color = "black",
    direction = "y",            # 仅在垂直方向调整位置
    nudge_x =10000,
    hjust = 0,# 初始向上偏移量（根据数据范围调整）
    xlim = c(NA, Inf),
  )
p5
ggsave('cnmf_9_gene_contribut.pdf',p5,width = 90,height = 80,units = 'mm')

#########cnmf15
gene_df <- gene_df %>%
  arrange(desc(cNMF_15)) %>%
  mutate(rank = row_number())

rownames(gene_df)[1:20]
label_gene = c("KRT19","PRG4","MSLN","SLPI","KLK11","ANXA3","UPK3B","CFB","KRT8","CLDN1","FBXO2")
gene_df$highlight = 'No'
gene_df$highlight[which(gene_df$name%in%label_gene)] = 'Yes'

p6<-gene_df%>%
  ggplot(aes(rank,cNMF_15,color=highlight))+
  ggrastr::geom_point_rast(size=2)+
  theme_bw()+
  scale_color_manual(values = c('#D3D3D3','#d45e80'))+
  theme(panel.grid = element_blank())+
  labs(x='Ranked genes in factor')+
  guides(color='none')+
  geom_text_repel(
    data = gene_df%>%filter(name%in%label_gene),
    aes(x = rank, y = cNMF_15, label = name),
    size = 3,
    max.overlaps = Inf,
    color = "black",
    direction = "y",            # 仅在垂直方向调整位置
    nudge_x =10000,
    hjust = 0,# 初始向上偏移量（根据数据范围调整）
    xlim = c(NA, Inf),
  )
p6
ggsave('cnmf_15_gene_contribut.pdf',p6,width = 90,height = 80,units = 'mm')
