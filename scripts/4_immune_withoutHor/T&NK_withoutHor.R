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

tmeta = read.csv(gzfile('EM_all_metadata.csv/NKT_meta_withfunctscore.csv.gz'),row.names = 1)
progeny = read.csv(gzfile('EM_all_progeny_matrix.csv.gz'),row.names = 1)

progeny = progeny[rownames(tmeta),]

tmeta = cbind(tmeta,progeny)
rm(progeny)
gc()

tmeta$Lesion_binary = ifelse(tmeta$Lesion_type_corrected%in%c('Bladder','Ovary','Peritoneum','Rectal_Serosa','Uterosacral ligament'),'No lesion locations',
                             ifelse(tmeta$Lesion_type_corrected=='EcPA','EcE',
                                    ifelse(tmeta$Lesion_type_corrected=='cEuE','EuE',tmeta$Lesion_type_corrected)))

table(tmeta$Lesion_binary)
tmeta$Lesion_binary = factor(tmeta$Lesion_binary,levels = c('EuE','EcE','OE','No lesion locations'))
tmeta$level3_ordered = factor(tmeta$level3_ordered,levels = c('Tnaive/cm_CD4','Tem_CD4','Trm_CD4_Th17','Treg_CD4',
                                                              'Trm/em_CD8','Trm/em_CD8_GZMK','Trm_CD8_ITGAE','Temra_CD8_GNLY','Trm/em_CD8_MT','T_gdT','MAIT',
                                                              'NK_CD16','NK_CD56bright','ILC3','T/NK_Cycling'))
tmeta$Hormonal_binary = ifelse(tmeta$Hormonal_treatment=='Not_applicable','No','Yes')
colnames(tmeta) <- gsub("^CD8_|_score$",'',colnames(tmeta))

################################################
tmeta_nohor = tmeta%>%filter(Hormonal_treatment=='Not_applicable')

res.chisq <- chisq.test(table(tmeta$level3_ordered, tmeta$Lesion_binary))
res.chisq <- chisq.test(table(tmeta_nohor$level3_ordered, tmeta_nohor$Lesion_binary))
R.oe <- (res.chisq$observed) / (res.chisq$expected)

brewer.pal(9,'OrRd')
p1 <-pheatmap::pheatmap(R.oe,
                        cluster_rows = FALSE,
                        color  = c("#FEE8C8", "#FDBB84", "#FC8D59", "#EF6548"),
                        breaks = c(0, 1, 1.5, 3, max(R.oe)),
                        cluster_cols = FALSE,
                        angle_col = 90,
                        cellwidth = 20,cellheight = 20,
                        fontsize = 10, border_color = "white",
                        display_numbers = matrix(ifelse(R.oe > 3, "+++", ifelse(R.oe > 1.5, "++", ifelse(R.oe > 1, "+", "+/-"))), nrow(R.oe)),
                        #display_numbers = round(R.oe,2),
                        number_color = "black"
)
pdf('T_lesion_props_Roe_nohor.pdf',width = 3.5,height = 4)
p1
dev.off()


min_max_scale <- function(x) {
  (x - min(x)) / (max(x) - min(x))
}

pathway_matrix = tmeta%>%filter(Hormonal_treatment=='Not_applicable')%>%
  group_by(level3_ordered)%>%
  summarise(across(57:91,mean,na.rm = T))%>%
  column_to_rownames('level3_ordered')%>%
  scale(center = T,scale = T)%>%
  as.data.frame()%>%
  rownames_to_column(var = 'level3_ordered')%>%
  pivot_longer(cols = -level3_ordered,names_to = 'func',values_to = 'scaled_value')%>%
  filter(func%in%c("Naive","Cytotoxic","Predisfunc.","Dysfunc.","IFN.response","JAK.STAT","TGFb","TNFa"))

pathway_matrix$level3_ordered <- factor(pathway_matrix$level3_ordered,
                                        levels = rev(c('Tnaive/cm_CD4','Tem_CD4','Trm_CD4_Th17','Treg_CD4',
                                                       'Trm/em_CD8','Trm/em_CD8_GZMK','Trm_CD8_ITGAE','Temra_CD8_GNLY','Trm/em_CD8_MT','T_gdT','MAIT',
                                                       'NK_CD16','NK_CD56bright','ILC3','T/NK_Cycling')))
pathway_matrix$func <- factor(pathway_matrix$func,levels = c("Naive","Cytotoxic","Predisfunc.","Dysfunc.",
                                                             "IFN.response","JAK.STAT","TGFb","TNFa"))



value_range <- range(pathway_matrix$scaled_value, na.rm = TRUE)
p2<-pathway_matrix%>%ggplot(aes(func,level3_ordered))+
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
pdf('T_func_nohor.pdf',width = 4,height = 6)
p2
dev.off()

lesion_col = c('#c1eeaa','#feb6b7','#c288d5','#896274')

p1<-tmeta_nohor %>%
  ggplot(aes(Lesion_binary,Cytotoxic))+
  geom_violin(aes(fill=Lesion_binary))+
  geom_boxplot(width=0.1,outlier.shape = NA)+
  theme_cowplot(font_size = 12)+
  scale_fill_manual(values = lesion_col)+
  # scale_y_continuous(limits = c(-0.2,1))+
  labs(x='',y='Cytotoxic Feature')+
  guides(fill='none')+
  stat_compare_means()+
  theme(axis.text.x = element_text(angle = 30,vjust = 1,hjust = 1))
p1
p2<-tmeta_nohor %>%
  ggplot(aes(Lesion_binary,Dysfunc.))+
  geom_violin(aes(fill=Lesion_binary))+
  geom_boxplot(width=0.1,outlier.shape = NA)+
  theme_cowplot(font_size = 12)+
  scale_fill_manual(values = lesion_col)+
  scale_y_continuous(limits = c(-0.1,0.3))+
  labs(x='',y='Dysfunc Feature')+
  guides(fill='none')+
  stat_compare_means()+
  theme(axis.text.x = element_text(angle = 30,vjust = 1,hjust = 1))
p1/p2
ggsave('NKT_lesiontype_cytoex_nohor_violon.pdf',p1/p2,width = 80,height = 120,units = 'mm')