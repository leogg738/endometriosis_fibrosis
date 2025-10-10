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
library(scales)
show_col(hue_pal()(100))

###############################################################################
oe_deg <- read.csv('pseudoDEG/Fib_enrichinOE_OEvsOvary_noHor_pseudoDEG.csv')
oe_deg$highlight <- 'no'
oe_deg_sig <- oe_deg%>%filter(padj<0.05)%>%filter(log2FoldChange>2)

gene_list <- c(
               'FAP','CD9',
                'AREG',
                'IL1R1','RUNX1',
               'CTHRC1','NFKBIA')
for (nn in gene_list) {
  oe_deg[which(oe_deg$X == nn),'highlight'] <- 'yes'
}



p<- oe_deg%>%ggplot(aes(log2FoldChange,-log10(padj)))+
  ggrastr::geom_point_rast(aes(size=-log10(padj),color=log2FoldChange))+
  geom_hline(yintercept = -log10(0.05),linetype='dashed')+
  geom_vline(xintercept = 1,linetype='dashed')+
  geom_vline(xintercept = -1,linetype='dashed')+
  #scale_color_viridis_c(option = 'A')+
  scale_color_gradient2(
    low = brewer.pal(n = 5, name = 'Blues')[4],
    mid = 'grey90',
    high = brewer.pal(n = 5, name = 'Reds')[4],midpoint = 0
  )+
  theme_cowplot(font_size = 12)+
  scale_y_continuous(limits = c(0,12))+
  geom_text_repel(data =  oe_deg %>% filter(highlight == 'yes'),
                  aes(x = log2FoldChange, y = -log10(padj), label = X),
                  box.padding = 0.5,
                  max.overlaps = 50,
                  nudge_x = 5,
                  nudge_y = 0.2,
                  segment.curvature = -0.1,
                  segment.ncp = 3,
                  segment.angle = 10,
                  direction = "y", 
                  hjust = "left",
                  force = 10,
                  point.padding = 1
  );p
ggsave('Fib_enrichinOE_OEvsOvary_pseudoDEG_vol.pdf',p,width = 120,height = 80,units = 'mm')

##########################################################
ece_fib_deg <- read.csv('pseudoDEG/Fib_enrichinEcE_EcEvsPeri_noHor_pseudoDEG.csv')
ece_fib_deg_sig <- ece_fib_deg%>%filter(pvalue<0.05)%>%filter(log2FoldChange>1)
ece_fib_deg$highlight <- 'no'
ece_fib_deg$padjust <-p.adjust(ece_fib_deg$pvalue,method = 'BH')

gene_list <- c(
  'HLA-DRB1','AREG','KRT17','CXCL10','IL11','CXCL6','HLA-DRA','TGFBI','OLFM2','KRT19',
  'AREG')
for (nn in gene_list) {
  ece_fib_deg[which(ece_fib_deg$X == nn),'highlight'] <- 'yes'
}



p<- ece_fib_deg%>%ggplot(aes(log2FoldChange,-log10(pvalue)))+
  ggrastr::geom_point_rast(aes(size=-log10(pvalue),color=log2FoldChange))+
  geom_hline(yintercept = -log10(0.05),linetype='dashed')+
  geom_vline(xintercept = 1,linetype='dashed')+
  geom_vline(xintercept = -1,linetype='dashed')+
  #scale_color_viridis_c(option = 'A')+
  scale_color_gradient2(
    low = brewer.pal(n = 5, name = 'Blues')[4],
    mid = 'grey90',
    high = brewer.pal(n = 5, name = 'Reds')[4],midpoint = 0
  )+
  theme_cowplot(font_size = 12)+
  scale_y_continuous(limits = c(0,5))+
  geom_text_repel(data =  ece_fib_deg %>% filter(highlight == 'yes'),
                  aes(x = log2FoldChange, y = -log10(pvalue), label = X),
                  box.padding = 0.5,
                  max.overlaps = 50,
                  nudge_x = 0.5,
                  nudge_y = 0.2,
                  segment.curvature = -0.1,
                  segment.ncp = 3,
                  segment.angle = 10,
                  direction = "y", 
                  hjust = "left",
                  force = 10,
                  point.padding = 1
  );p
ggsave('Fib_enrichinEcE_EcEvsperi_pseudoDEG_vol.pdf',p,width = 120,height = 80,units = 'mm')

meso_deg <- read.csv('pseudoDEG/Meso_enrichinEcE_EcEvsPeri_noHor_pseudoDEG.csv')
meso_deg_sig <- meso_deg%>%filter(padj<0.05)%>%filter(log2FoldChange>1)
meso_deg$highlight <- 'no'

gene_list <- c(
  'CXCL12','CXCL2','CXCL3','IL1R1','NFKB1','FAP','NNMT','DCN','FN1','MMP2')
for (nn in gene_list) {
  meso_deg[which(meso_deg$X == nn),'highlight'] <- 'yes'
}



p<- meso_deg%>%filter(-log10(padj)<10)%>%
  ggplot(aes(log2FoldChange,-log10(padj)))+
  ggrastr::geom_point_rast(aes(size=-log10(padj),color=log2FoldChange))+
  geom_hline(yintercept = -log10(0.05),linetype='dashed')+
  geom_vline(xintercept = 1,linetype='dashed')+
  geom_vline(xintercept = -1,linetype='dashed')+
  #scale_color_viridis_c(option = 'A')+
  scale_color_gradient2(
    low = brewer.pal(n = 5, name = 'Blues')[4],
    mid = 'grey90',
    high = brewer.pal(n = 5, name = 'Reds')[4],midpoint = 0
  )+
  theme_cowplot(font_size = 12)+
  scale_y_continuous(limits = c(0,10))+
  scale_x_continuous(limits = c(-5,5))+
  geom_text_repel(data =  meso_deg %>% filter(highlight == 'yes'),
                  aes(x = log2FoldChange, y = -log10(padj), label = X),
                  box.padding = 0.5,
                  max.overlaps = 50,
                  nudge_x = 0.5,
                  nudge_y = 0.2,
                  segment.curvature = -0.1,
                  segment.ncp = 3,
                  segment.angle = 10,
                  direction = "y", 
                  hjust = "left",
                  force = 10,
                  point.padding = 1
  );p
ggsave('Meso_enrichinEcE_EcEvsperi_pseudoDEG_vol.pdf',p,width = 120,height = 80,units = 'mm')



#########################################################
fib4_enrich_term <- c('PI3K-Akt signaling pathway','ECM-receptor interaction',
                      'extracellular matrix organization','epithelial cell differentiation',
                      'response to estradiol')

meso_enrich_term <- c('extracellular matrix organization','response to steroid hormone',
                      'Focal adhesion','PI3K-Akt signaling pathway',
                      'blood vessel morphogenesis')

meso_enrich <- read.csv('pseudoDEG/Meso_EcEvsexPeri_DEG_up_enrich.csv')
meso_enrich <- meso_enrich%>%filter(Description%in%meso_enrich_term)%>%
  distinct(Description, .keep_all = TRUE)%>%
  .[,c('Description','Log.q.value.')]

p1<-ggplot(meso_enrich, 
           aes(x = fct_reorder(Description, -Log.q.value.), 
               y = -Log.q.value.)) +
  geom_bar(stat = "identity", fill="#4b7bb2",
           aes(fill = Log.q.value.), 
           width = 0.7) +
  #scale_fill_gradient(low = "lightblue", high = "darkred", 
  #                   name = "-log10(q-value)") +
  labs(#title = "Enriched Pathways in EcE Fibroblast and mesothelial cell upregulated DEGs",
       x = "Pathway",
       y = "-log10(q-value)") +
  coord_flip() +  # 水平柱状图更易阅读
  theme_cowplot(font_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title = element_text(size = 12),
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 10),
    legend.position = "right",
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank()
  );p1

fib4_enrich <- read.csv('pseudoDEG/Fib_enrichinEcE_EcEvsPeri_DEG_up_enrich.csv')
fib4_enrich <- fib4_enrich%>%filter(Description%in%fib4_enrich_term)%>%
  distinct(Description, .keep_all = TRUE)%>%
  .[,c('Description','Log.q.value.')]

p2<-ggplot(fib4_enrich, 
           aes(x = fct_reorder(Description, -Log.q.value.), 
               y = -Log.q.value.)) +
  geom_bar(stat = "identity", fill="#81a3ca",
           aes(fill = Log.q.value.), 
           width = 0.7) +
  #scale_fill_gradient(low = "lightblue", high = "darkred", 
  #                   name = "-log10(q-value)") +
  labs(
       x = "Pathway",
       y = "-log10(q-value)") +
  coord_flip() +  # 水平柱状图更易阅读
  theme_cowplot(font_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title = element_text(size = 12),
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 10),
    legend.position = "right",
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank()
  );p2


plot_grid(p1,p2,ncol = 1)
ggsave('Fib_enrichinEcE_pseudoDEG_upenrich.pdf',plot_grid(p1,p2,ncol = 1),width = 120,height = 85,units = 'mm')

oe_rich_trem <- c('inflammatory response','NF-kappa B signaling pathway','TNF signaling pathway',
                  'positive regulation of cytokine production','blood vessel development')
oe_rich <-read.csv('pseudoDEG/Fib_enrichinOE_OEvsOvary_upDEG_enrichment.csv')
oe_rich <- oe_rich%>%filter(Description%in%oe_rich_trem)%>%
  distinct(Description, .keep_all = TRUE)%>%
  .[,c('Description','Log.q.value.')]

p3<-ggplot(oe_rich, 
           aes(x = fct_reorder(Description, -Log.q.value.), 
               y = -Log.q.value.)) +
  geom_bar(stat = "identity", fill="#FB6A4A",
           aes(fill = Log.q.value.), 
           width = 0.7) +
  #scale_fill_gradient(low = "lightblue", high = "darkred", 
  #                   name = "-log10(q-value)") +
  labs(title = "Enriched Pathways in EcE fibroblast upregulated",
       x = "Pathway",
       y = "-log10(q-value)") +
  coord_flip() +  # 水平柱状图更易阅读
  theme_cowplot(font_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title = element_text(size = 12),
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 10),
    legend.position = "right",
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank()
  );p3
ggsave('Fib_enrichinOE_OEvsOvary_pseudoDEG_upenrich.pdf',p3,width = 120,height = 80,units = 'mm')
