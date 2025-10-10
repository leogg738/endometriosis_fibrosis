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

mye_macro$level3_ordered <- factor(mye_macro$level3_ordered,
                                   levels = rev(c('Monocyte','Macrophage_IL1B','Macrophage_ADM','Macrophage_CLEC5A',
                                                  'Macrophage_LYVE1','Macrophage_TREM2','Macrophage_MHCII')))

mye_col <- c('Monocyte'='#5cae07',
             'Macrophage_IL1B'='#476626',
             'Macrophage_CLEC5A'='#c9f8ce',
             'Macrophage_ADM'='#8ed8cf',
             'Macrophage_LYVE1'='#a3ef01',
             'Macrophage_TREM2'='#3fc5a9',
             'Macrophage_MHCII'='#294879')

p1 <- mye_macro%>%
  ggplot(aes(M1,level3_ordered))+
  #geom_violin(aes(fill=level3_ordered))+
  geom_boxplot(aes(fill=level3_ordered),width=0.5,outlier.shape = NA)+
  theme_cowplot(font_size = 12)+
  scale_fill_manual(values = mye_col)+
  geom_vline(xintercept = 0,linetype='dashed',color='red')+
  scale_x_continuous(limits = c(-0.2,1))+
  guides(fill='none')+
  labs(x='M1 Feature',y='')

p1


p2 <-mye_macro%>%
  ggplot(aes(M2,level3_ordered))+
  #geom_violin(aes(fill=level3_ordered))+
  geom_boxplot(aes(fill=level3_ordered),width=0.5,outlier.shape = NA)+
  theme_cowplot(font_size = 12)+
  scale_fill_manual(values = mye_col)+
  geom_vline(xintercept = 0.25,linetype='dashed',color='red')+
  #scale_x_continuous(limits = c(-0.2,1.25),position = 'top')+
  guides(fill='none')+
  labs(x='M2 Feature',y='')

p2
pdf('mye_m1m2_barplot.pdf',width = 7,height = 5)
p1|p2
dev.off()

progeny = read.csv(gzfile('EM_all_progeny_matrix.csv.gz'),row.names = 1)
progeny = progeny[rownames(mye),]

mye <- mye%>%cbind(progeny)

pathway_matrix = mye%>%
  group_by(level3_ordered)%>%
  summarise(across(62:75,mean,na.rm = T))%>%
  column_to_rownames('level3_ordered')%>%
  scale(center = T,scale = T)%>%
  as.data.frame()%>%
  rownames_to_column(var = 'level3_ordered')%>%
  pivot_longer(cols = -level3_ordered,names_to = 'func',values_to = 'scaled_value')%>%
  filter(level3_ordered%in%c('Monocyte','Macrophage_IL1B','Macrophage_LYVE1','Macrophage_ADM',
                             'Macrophage_CLEC5A','Macrophage_MHCII','Macrophage_TREM2'))

pathway_matrix$level3_ordered = factor(pathway_matrix$level3_ordered,
                                       levels = rev(c('Monocyte','Macrophage_IL1B','Macrophage_LYVE1','Macrophage_ADM',
                                                      'Macrophage_CLEC5A','Macrophage_MHCII','Macrophage_TREM2')))



p3<-pathway_matrix%>%
  ggplot(aes(func,level3_ordered))+
  geom_tile(aes(fill=scaled_value),size=1)+
  coord_equal() +
  scale_fill_gradientn(
    colours = rev(c("#67001F", "#B2182B", "#D6604D", "#F4A582", "#FDDBC7",
                    "#F7F7F7", "#D1E5F0", "#92C5DE", "#4393C3", "#2166AC", "#053061")),
    #breaks = value_range,  # 仅保留最小值和最大值断点
    #labels = c("min", "max"),  # 自定义标签
    #limits = value_range,  # 强制图例范围与实际数据一致
    guide = guide_colorbar(
      # title.position = "top",
      #barwidth = unit(3, "cm"),  # 图例条长度
      frame.colour = "black",ticks.colour = 'black'
    )
  )+
  theme_minimal(base_size = 12)+
  scale_x_discrete(position = "top")+
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 90,hjust = 0,vjust = -5,colour = 'black'),
        axis.text.y = element_text(colour = 'black'),
        legend.position = 'bottom')+
  labs(x='',y='')
ggsave('mye_progeny_heatmap.pdf',p3,width = 150,height = 90,units = 'mm')

##################################
mye_nohor <- mye%>%filter(Hormonal_binary=='No')
table(mye$Lesion_type_corrected)
mye_nohor$Lesion_binary = ifelse(mye_nohor$Lesion_type_corrected%in%c('Bladder','Ovary','Peritoneum','Rectal_Serosa','Uterosacral ligament'),'No lesion locations',
                                 ifelse(mye_nohor$Lesion_type_corrected=='EcPA','EcE',
                                        ifelse(mye_nohor$Lesion_type_corrected=='cEuE','EuE',mye_nohor$Lesion_type_corrected)))
mye_nohor$Lesion_binary = factor(mye_nohor$Lesion_binary,levels = c('EuE','EcE','OE','No lesion locations'))
res.chisq <- chisq.test(table(mye_nohor$level3_ordered, mye_nohor$Lesion_binary))
res.chisq <- chisq.test(table(mye_nohor$level3_ordered, mye_nohor$Lesion_binary))
R.oe <- (res.chisq$observed) / (res.chisq$expected)

brewer.pal(9,'OrRd')
p1 <-pheatmap::pheatmap(R.oe,
                        cluster_rows = FALSE,
                        color  = c("#FEE8C8", "#FDBB84", "#FC8D59"),
                        breaks = c(0, 1, 1.5, 2),
                        cluster_cols = FALSE,
                        angle_col = 90,
                        cellwidth = 20,cellheight = 20,
                        fontsize = 10, border_color = "white",
                        display_numbers = matrix(ifelse(R.oe > 2, "+++", ifelse(R.oe > 1.5, "++", ifelse(R.oe > 1, "+", "+/-"))), nrow(R.oe)),
                        #display_numbers = round(R.oe,2),
                        number_color = "black"
)
p1
pdf('mye_lesion_props_Roe_nohor.pdf',width = 3.5,height = 4)
p1
dev.off()

lesion_col = c('#c1eeaa','#feb6b7','#c288d5','#896274')


p1<-mye_nohor %>%filter(level2_anno%in%c('Monocyte','Macrophage'))%>%
  ggplot(aes(Lesion_binary,M1))+
  geom_violin(aes(fill=Lesion_binary))+
  geom_boxplot(width=0.1,outlier.shape = NA)+
  theme_cowplot(font_size = 12)+
  scale_fill_manual(values = lesion_col)+
  scale_y_continuous(limits = c(-0.2,1))+
  labs(x='',y='M1 Feature')+
  guides(fill='none')+
  stat_compare_means()+
  theme(axis.text.x = element_text(angle = 30,vjust = 1,hjust = 1))
p1
p2<-mye_nohor %>%filter(level2_anno%in%c('Monocyte','Macrophage'))%>%
  ggplot(aes(Lesion_binary,M2))+
  geom_violin(aes(fill=Lesion_binary))+
  geom_boxplot(width=0.1,outlier.shape = NA)+
  theme_cowplot(font_size = 12)+
  scale_fill_manual(values = lesion_col)+
  scale_y_continuous(limits = c(-0.1,0.75))+
  labs(x='',y='M2 Feature')+
  guides(fill='none')+
  stat_compare_means()+
  theme(axis.text.x = element_text(angle = 30,vjust = 1,hjust = 1))
p1/p2

ggsave('MNP_lesiontype_M1M2features_nohor_violon.pdf',p1/p2,width = 80,height = 120,units = 'mm')
