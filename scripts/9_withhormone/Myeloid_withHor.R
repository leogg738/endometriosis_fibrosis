library(ggplot2)
library(tidyverse)
library(ggpubr)
library(cowplot)
library(ggbeeswarm)
library(ComplexHeatmap)
library(RColorBrewer)
library(scales)
library(patchwork)

mye = read.csv('EM_all_metadata.csv/EM_all_Myeloid_meta.csv',row.names = 1)
table(mye$Lesion_type_corrected)
table(mye$level3_ordered)
table(mye$Hormonal_treatment)
mye$Hormonal_binary = ifelse(mye$Stage_ordered=='Hormones','Yes','No')
mye$level3_ordered = factor(mye$level3_ordered,levels = c('Monocyte','Macrophage_IL1B','Macrophage_ADM','Macrophage_CLEC5A',
                                                          'Macrophage_LYVE1','Macrophage_TREM2','Macrophage_MHCII',
                                                          'pDC','cDC1','cDC2','Mast','Myeloid_Cycling'))

mye_macro <-  mye%>%
  filter(level3_ordered%in%c('Monocyte','Macrophage_IL1B','Macrophage_LYVE1','Macrophage_ADM',
                             'Macrophage_CLEC5A','Macrophage_MHCII','Macrophage_TREM2'))

p1<-mye%>%filter(Lesion_type_corrected=='EcE')%>%
  count(level3_ordered,Hormonal_binary,sample,name = 'cell_count')%>%
  group_by(sample)%>%
  mutate(proportion = cell_count/sum(cell_count))%>%
  ungroup()%>%
  ggplot(aes(Hormonal_binary,proportion))+
  geom_boxplot(aes(color=Hormonal_binary))+
  geom_jitter((aes(color=Hormonal_binary)),width = 0.25)+
  facet_wrap(~level3_ordered,scales = 'free_y')+
  theme_cowplot(font_size = 12)+
  scale_y_continuous(expand = c(0,0.1))+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  guides(color='none')+
  labs(y='% among Myeloid',x='Hormonal treatment',title = 'EcE')
ggsave('EcE_mye_withorwithourhor_alltype_boxplot.pdf',p1,width = 180,height = 150,units = 'mm')


p2<-mye%>%filter(Lesion_type_corrected=='OE')%>%
  count(level3_ordered,Hormonal_binary,sample,name = 'cell_count')%>%
  group_by(sample)%>%
  mutate(proportion = cell_count/sum(cell_count))%>%
  ungroup()%>%
  ggplot(aes(Hormonal_binary,proportion))+
  geom_boxplot(aes(color=Hormonal_binary))+
  geom_jitter((aes(color=Hormonal_binary)),width = 0.25)+
  facet_wrap(~level3_ordered,scales = 'free_y')+
  theme_cowplot(font_size = 12)+
  scale_y_continuous(expand = c(0,0.1))+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  guides(color='none')+
  labs(y='% among Myeloid',x='Hormonal treatment',title = 'OE')
ggsave('OE_mye_withorwithourhor_alltype_boxplot.pdf',p2,width = 180,height = 150,units = 'mm')



p1<- mye%>%filter(Lesion_type_corrected=='EcE')%>%
  count(level3_ordered,Hormonal_binary,sample,name = 'cell_count')%>%
  group_by(sample)%>%
  mutate(proportion = cell_count/sum(cell_count))%>%
  ungroup()%>%
  filter(level3_ordered=='Macrophage_IL1B')%>%
  ggplot(aes(Hormonal_binary,proportion))+
  geom_boxplot(aes(color=Hormonal_binary))+
  geom_jitter((aes(color=Hormonal_binary)),width = 0.25)+
  #facet_wrap(~level3_ordered,scales = 'free_y')+
  theme_cowplot()+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  guides(color='none')+
  labs(x='Hormonal treatment',y='% among Myeloid',title = 'EcE')

p2<- mye%>%filter(Lesion_type_corrected=='OE')%>%
  count(level3_ordered,Hormonal_binary,sample,name = 'cell_count')%>%
  group_by(sample)%>%
  mutate(proportion = cell_count/sum(cell_count))%>%
  ungroup()%>%
  filter(level3_ordered=='Macrophage_IL1B')%>%
  ggplot(aes(Hormonal_binary,proportion))+
  geom_boxplot(aes(color=Hormonal_binary))+
  geom_jitter((aes(color=Hormonal_binary)),width = 0.25)+
  #facet_wrap(~level3_ordered,scales = 'free_y')+
  theme_cowplot()+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  guides(color='none')+
  labs(x='Hormonal treatment',y='% among Myeloid',title = 'OE')

ggsave("Macro_il1b_withorwithouthor_boxplot.pdf",p1+p2+plot_layout(ncol = 1),dpi = 300,width =50,height = 140,units = 'mm')
