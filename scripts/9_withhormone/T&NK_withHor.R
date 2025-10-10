library(ggplot2)
library(tidyverse)
library(ggpubr)
library(cowplot)
library(ggbeeswarm)
library(ComplexHeatmap)
library(circlize)
library(ggsci)
library(RColorBrewer)
library(scales)################withHor##################
##all
p1<-tmeta%>%
  count(level2_anno,Hormonal_binary,sample,name = 'cell_count')%>%
  group_by(sample)%>%
  mutate(proportion = cell_count/sum(cell_count))%>%
  ungroup()%>%
  ggplot(aes(Hormonal_binary,proportion))+
  geom_boxplot(aes(color=Hormonal_binary))+
  geom_jitter((aes(color=Hormonal_binary)),width = 0.25)+
  facet_wrap(~level2_anno,scales = 'free_y')+
  theme_cowplot(font_size = 12)+
  scale_y_continuous(expand = c(0,0.1))+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  guides(color='none')+
  labs(y='% among NK/T',x='Hormonal treatment',title = 'All');p1

p1<-tmeta%>%
  count(level3_ordered,Hormonal_binary,sample,name = 'cell_count')%>%
  group_by(sample)%>%
  mutate(proportion = cell_count/sum(cell_count))%>%
  ungroup()%>%
  ggplot(aes(Hormonal_binary,proportion))+
  geom_boxplot(aes(color=Hormonal_binary))+
  geom_jitter((aes(color=Hormonal_binary)),width = 0.25)+
  facet_wrap(~level3_ordered,scales = 'free_y',ncol = 5)+
  theme_cowplot(font_size = 12)+
  scale_y_continuous(expand = c(0,0.1))+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  guides(color='none')+
  labs(y='% among NK/T',x='Hormonal treatment',title = 'ALL');p1

tmeta%>%
  group_by(level3_ordered)%>%
  summarise(across(58:92,mean,na.rm = T))%>%
  column_to_rownames('Hormonal_binary')%>%
  scale(center = T,scale = T)%>%
  as.data.frame()%>%
  rownames_to_column(var = 'Hormonal_binary')%>%
  pivot_longer(cols = -Hormonal_binary,names_to = 'func',values_to = 'scaled_value')%>%
  ggplot(aes(func,Hormonal_binary))+
  geom_tile(aes(fill=scaled_value),size=1)+
  coord_equal() +
  scale_fill_gradientn(
    colours = rev(c("#67001F", "#B2182B", "#D6604D", "#F4A582", "#FDDBC7",
                    "#F7F7F7", "#D1E5F0", "#92C5DE", "#4393C3", "#2166AC", "#053061")),
    guide = guide_colorbar(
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

tmeta%>%ggplot(aes(Hormonal_binary,Dysfunc.))+
  geom_violin()+
  geom_boxplot()+
  scale_y_continuous(limits = c(-0.1,0.1))
tmeta%>%ggplot(aes(Hormonal_binary,))+
  geom_violin()+
  geom_boxplot()+
  scale_y_continuous(limits = c(-0.1,0.1))

###EcE####
tmeta_ece = tmeta%>%filter(Lesion_binary=='EcE')
sample_count<- tmeta_ece%>%
  count(sample,name = 'cell_count')%>%
  filter(cell_count>100)%>%
  pull(sample)

tmeta_ece = tmeta_ece%>%filter(sample%in%sample_count)


p1<-tmeta_ece%>%
  count(level2_anno,Hormonal_binary,sample,name = 'cell_count')%>%
  group_by(sample)%>%
  mutate(proportion = cell_count/sum(cell_count))%>%
  ungroup()%>%
  ggplot(aes(Hormonal_binary,proportion))+
  geom_boxplot(aes(color=Hormonal_binary))+
  geom_jitter((aes(color=Hormonal_binary)),width = 0.25)+
  facet_wrap(~level2_anno,scales = 'free_y')+
  theme_cowplot(font_size = 12)+
  scale_y_continuous(expand = c(0,0.1))+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  guides(color='none')+
  labs(y='% among NK/T',x='Hormonal treatment',title = 'EcE');p1


p1<-tmeta_ece%>%
  count(level3_ordered,Hormonal_binary,sample,name = 'cell_count')%>%
  group_by(sample)%>%
  mutate(proportion = cell_count/sum(cell_count))%>%
  ungroup()%>%
  ggplot(aes(Hormonal_binary,proportion))+
  geom_boxplot(aes(color=Hormonal_binary))+
  geom_jitter((aes(color=Hormonal_binary)),width = 0.25)+
  facet_wrap(~level3_ordered,scales = 'free_y',ncol = 5)+
  theme_cowplot(font_size = 12)+
  scale_y_continuous(expand = c(0,0.1))+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  guides(color='none')+
  labs(y='% among NK/T',x='Hormonal treatment',title = 'EcE');p1
p1
ggsave('EcE_nkt_withorwithourhor_alltype_boxplot.pdf',p1,width = 210,height = 150,units = 'mm')

res.chisq <- chisq.test(table(tmeta_ece$level3_ordered, tmeta_ece$Hormonal_binary))

R.oe <- (res.chisq$observed) / (res.chisq$expected)
max(R.oe)
brewer.pal(9,'OrRd')
p2 <-pheatmap::pheatmap(R.oe,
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
);p2
pdf('nkt_EcE_hormones_props_Roe_nohor.pdf',width = 3.5,height = 4)
p2
dev.off()


tmeta_ece%>%ggplot(aes(Hormonal_binary,Exhaustion))+
  geom_violin()+
  geom_boxplot()+
  scale_y_continuous(limits = c(-0.2,0.25))


p1<- tmeta_ece%>%filter(sample%in%sample_count)%>%
  count(level3_ordered,Hormonal_binary,sample,name = 'cell_count')%>%
  group_by(sample)%>%
  mutate(proportion = cell_count/sum(cell_count))%>%
  ungroup()%>%
  filter(level3_ordered=='Temra_CD8_GNLY')%>%
  ggplot(aes(Hormonal_binary,proportion))+
  geom_boxplot(aes(color=Hormonal_binary))+
  geom_jitter((aes(color=Hormonal_binary)),width = 0.25)+
  #facet_wrap(~level3_ordered,scales = 'free_y')+
  theme_cowplot()+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  guides(color='none')+
  labs(x='Hormonal treatment',y='% among NKT',title = 'EcE');p1


###OE
tmeta_OE = tmeta%>%filter(Lesion_binary=='OE')

p2<-tmeta_OE%>%
  count(level2_anno,Hormonal_binary,sample,name = 'cell_count')%>%
  group_by(sample)%>%
  mutate(proportion = cell_count/sum(cell_count))%>%
  ungroup()%>%
  ggplot(aes(Hormonal_binary,proportion))+
  geom_boxplot(aes(color=Hormonal_binary))+
  geom_jitter((aes(color=Hormonal_binary)),width = 0.25)+
  facet_wrap(~level2_anno,scales = 'free_y')+
  theme_cowplot(font_size = 12)+
  scale_y_continuous(expand = c(0,0.1))+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  guides(color='none')+
  labs(y='% among NK/T',x='Hormonal treatment',title = 'OE');p2

p2<-tmeta_OE%>%
  count(level3_ordered,Hormonal_binary,sample,name = 'cell_count')%>%
  group_by(sample)%>%
  mutate(proportion = cell_count/sum(cell_count))%>%
  ungroup()%>%
  ggplot(aes(Hormonal_binary,proportion))+
  geom_boxplot(aes(color=Hormonal_binary))+
  geom_jitter((aes(color=Hormonal_binary)),width = 0.25)+
  facet_wrap(~level3_ordered,scales = 'free_y',ncol = 5)+
  theme_cowplot(font_size = 12)+
  scale_y_continuous(expand = c(0,0.1))+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  guides(color='none')+
  labs(y='% among NK/T',x='Hormonal treatment',title = 'OE');p2
ggsave('OE_nkt_withorwithourhor_alltype_boxplot.pdf',p2,width = 210,height = 150,units = 'mm')


res.chisq <- chisq.test(table(tmeta_OE$level3_ordered, tmeta_OE$Hormonal_binary))

R.oe <- (res.chisq$observed) / (res.chisq$expected)
max(R.oe)
brewer.pal(9,'OrRd')
p2 <-pheatmap::pheatmap(R.oe,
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
);p2
pdf('nkt_OE_hormones_props_Roe_nohor.pdf',width = 3.5,height = 4)
p2
dev.off()
################
p1<- tmeta_ece%>%filter(sample%in%sample_count)%>%
  count(level3_ordered,Hormonal_binary,sample,name = 'cell_count')%>%
  group_by(sample)%>%
  mutate(proportion = cell_count/sum(cell_count))%>%
  ungroup()%>%
  filter(level3_ordered=='Temra_CD8_GNLY')%>%
  ggplot(aes(Hormonal_binary,proportion))+
  geom_boxplot(aes(color=Hormonal_binary))+
  geom_jitter((aes(color=Hormonal_binary)),width = 0.25)+
  #facet_wrap(~level3_ordered,scales = 'free_y')+
  theme_cowplot()+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  guides(color='none')+
  labs(x='Hormonal treatment',y='% among NKT',title = 'EcE');p1
p2<- tmeta_OE%>%
  count(level3_ordered,Hormonal_binary,sample,name = 'cell_count')%>%
  group_by(sample)%>%
  mutate(proportion = cell_count/sum(cell_count))%>%
  ungroup()%>%
  filter(level3_ordered=='Temra_CD8_GNLY')%>%
  ggplot(aes(Hormonal_binary,proportion))+
  geom_boxplot(aes(color=Hormonal_binary))+
  geom_jitter((aes(color=Hormonal_binary)),width = 0.25)+
  #facet_wrap(~level3_ordered,scales = 'free_y',ncol = 5)+
  theme_cowplot(font_size = 12)+
  scale_y_continuous(expand = c(0,0.1))+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  guides(color='none')+
  labs(y='% among NK/T',x='Hormonal treatment',title = 'OE');p2
library(patchwork)
ggsave("nkt_gnly_withorwithouthor_boxplot.pdf",p1+p2+plot_layout(ncol = 1),dpi = 300,width =50,height = 140,units = 'mm')



p1<- tmeta_ece%>%filter(sample%in%sample_count)%>%
  count(level3_ordered,Hormonal_binary,sample,name = 'cell_count')%>%
  group_by(sample)%>%
  mutate(proportion = cell_count/sum(cell_count))%>%
  ungroup()%>%
  filter(level3_ordered=='NK_CD56bright')%>%
  ggplot(aes(Hormonal_binary,proportion))+
  geom_boxplot(aes(color=Hormonal_binary))+
  geom_jitter((aes(color=Hormonal_binary)),width = 0.25)+
  #facet_wrap(~level3_ordered,scales = 'free_y')+
  theme_cowplot()+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  guides(color='none')+
  labs(x='Hormonal treatment',y='% among NKT',title = 'EcE');p1
p2<- tmeta_OE%>%
  count(level3_ordered,Hormonal_binary,sample,name = 'cell_count')%>%
  group_by(sample)%>%
  mutate(proportion = cell_count/sum(cell_count))%>%
  ungroup()%>%
  filter(level3_ordered=='NK_CD56bright')%>%
  ggplot(aes(Hormonal_binary,proportion))+
  geom_boxplot(aes(color=Hormonal_binary))+
  geom_jitter((aes(color=Hormonal_binary)),width = 0.25)+
  #facet_wrap(~level3_ordered,scales = 'free_y',ncol = 5)+
  theme_cowplot(font_size = 12)+
  scale_y_continuous(expand = c(0,0.1))+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  guides(color='none')+
  labs(y='% among NK/T',x='Hormonal treatment',title = 'OE');p2
library(patchwork)
ggsave("nkt_cd56_withorwithouthor_boxplot.pdf",p1+p2+plot_layout(ncol = 1),dpi = 300,width =50,height = 140,units = 'mm')
###DEG####
deg = read.csv('EM_all_metadata.csv/nkt_sig_markers.csv',row.names = 1)

deg = deg%>%filter(group%in%c('Temra_CD8_GNLY'))%>%
  mutate(
    group_jitter = as.numeric(factor(group)) + runif(n(), -0.3, 0.3)
  )

genes = c('GNLY','GZMB','GZMH','FCGR3A','CX3CR1','NKG7','KIF19','TGFBR3','ZEB2','CCL4','CCL5','KLF2')
library(ggrepel)

# 基础散点图
p <- ggplot() +
  # 灰色点（非显著或低 fold change）
  geom_point(
    data = deg %>% filter (logfoldchanges < 0.25),
    aes(x = group_jitter, y = logfoldchanges, size = pct_nz_group),
    color = "#D7D7D7",
    alpha = 0.6
  ) +
  # 高亮点（显著且高 fold change）
  geom_point(
    data = deg %>% filter(pvals_adj <= 0.05 & logfoldchanges >= 0.25),
    aes(x = group_jitter, y = logfoldchanges, size = pct_nz_group, color = group),
    alpha = 0.8
  ) +
  geom_point(
    data = deg %>% filter(names%in%genes),
    aes(x = group_jitter, y = logfoldchanges, size = pct_nz_group, fill= group),
    color='black',
    shape=21,
    alpha = 0.8
  )+
  # 自定义颜色
  scale_color_manual(values = '#5e0930') +
  scale_fill_manual(values = '#5e0930')+
  # 调整点的大小范围
  scale_size_continuous(range = c(0.1, 1)) +
  # 主题设置
  theme_cowplot(font_size = 12) +
  scale_y_continuous(limits = c(-5,10))+
  labs(x = "", y = "Log2(fold changes)",size = 'Expressed (%)')+
  theme(legend.position = "bottom")+
  guides(fill='none',color='none')+
  geom_text_repel(  # 使用 geom_text_repel 替代 geom_label_repel（无背景框）
    data = deg %>% filter(names %in% genes),
    aes(x = group_jitter, y = logfoldchanges, label = names),
    size = 3,
    # 文字与点之间的最小距离
    direction = "x",            # 仅在垂直方向调整位置
    nudge_y = 5,              # 初始向上偏移量（根据数据范围调整）
    ylim = c(NA, Inf),         # 强制标签显示在 y ≥ 1.5 的上方区域
    max.overlaps = Inf,
    force = 0.5,                # 调整标签之间的排斥力
    #hjust = 0,                  # 文字水平左对齐
    color = "black"             # 文字颜色
  ) 
p

p <- ggrastr::rasterize(p, layers = "Point", dpi = 600)
ggsave('NKT_GNLY_updeg.pdf',p,height = 80,width = 80,units = 'mm',dpi = 600)
########
deg = read.csv('EM_all_metadata.csv/nkt_sig_markers.csv',row.names = 1)

deg = deg%>%filter(group%in%c('NK_CD56bright'))%>%
  mutate(
    group_jitter = as.numeric(factor(group)) + runif(n(), -0.3, 0.3)
  )

genes = c('CD7','CD63','IL2RB','XCL2','GZMA','CCL3','XCL1','TYROBP','FCER1G','KLRC1')
library(ggrepel)

# 基础散点图
p <- ggplot() +
  # 灰色点（非显著或低 fold change）
  geom_point(
    data = deg %>% filter (logfoldchanges < 0.25),
    aes(x = group_jitter, y = logfoldchanges, size = pct_nz_group),
    color = "#D7D7D7",
    alpha = 0.6
  ) +
  # 高亮点（显著且高 fold change）
  geom_point(
    data = deg %>% filter(pvals_adj <= 0.05 & logfoldchanges >= 0.25),
    aes(x = group_jitter, y = logfoldchanges, size = pct_nz_group, color = group),
    alpha = 0.8
  ) +
  geom_point(
    data = deg %>% filter(names%in%genes),
    aes(x = group_jitter, y = logfoldchanges, size = pct_nz_group, fill= group),
    color='black',
    shape=21,
    alpha = 0.8
  )+
  # 自定义颜色
  scale_color_manual(values = '#3e8b08') +
  scale_fill_manual(values = '#3e8b08')+
  # 调整点的大小范围
  scale_size_continuous(range = c(0.1, 1)) +
  # 主题设置
  theme_cowplot(font_size = 12) +
  scale_y_continuous(limits = c(-5,10))+
  labs(x = "", y = "Log2(fold changes)",size = 'Expressed (%)')+
  theme(legend.position = "bottom")+
  guides(fill='none',color='none')+
  geom_text_repel(  # 使用 geom_text_repel 替代 geom_label_repel（无背景框）
    data = deg %>% filter(names %in% genes),
    aes(x = group_jitter, y = logfoldchanges, label = names),
    size = 3,
    # 文字与点之间的最小距离
    direction = "x",            # 仅在垂直方向调整位置
    nudge_y = 5,              # 初始向上偏移量（根据数据范围调整）
    ylim = c(NA, Inf),         # 强制标签显示在 y ≥ 1.5 的上方区域
    max.overlaps = Inf,
    force = 0.5,                # 调整标签之间的排斥力
    #hjust = 0,                  # 文字水平左对齐
    color = "black"             # 文字颜色
  ) 
p

p <- ggrastr::rasterize(p, layers = "Point", dpi = 600)
ggsave('NKT_56bright_updeg.pdf',p,height = 80,width = 80,units = 'mm',dpi = 600)
###########################################
numeric_cols <- tmeta %>% 
  select(57:91) %>% 
  select(where(is.numeric)) %>% 
  names()

sample_sscore <- tmeta %>%
  filter(sample %in% sample_count) %>%
  group_by(sample, level2_anno) %>%
  summarise(
    across(all_of(numeric_cols), ~ mean(., na.rm = TRUE)),
    .groups = 'drop'
  ) %>%
  left_join(
    # 3. 确保sample键值唯一性
    tmeta %>%
      distinct(sample, Hormonal_binary, Lesion_binary) %>%
      group_by(sample) %>%
      filter(row_number() == 1) %>% # 处理可能的重复样本
      ungroup(),
    by = 'sample'
  )
sample_sscore <-pivot_longer(sample_sscore,cols = colnames(sample_sscore)[3:36],names_to = 'func',values_to = 'score' )



sample_sscore%>%
  filter(level2_anno=='T_CD8')%>%
  filter(Lesion_binary=='EcE')%>%
  ggplot(aes(Hormonal_binary,score))+
  #geom_violin()+
  geom_boxplot()+
  facet_wrap(~func,scales = 'free_y')+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  scale_y_continuous(expand = c(0,0.5))


p1<-sample_sscore%>%
  filter(level2_anno=='T_CD8')%>%
  #filter(Lesion_binary=='EcE')%>%
  filter(func=='Cytotoxic')%>%
  ggplot(aes(Hormonal_binary,score,color=Hormonal_binary))+
  geom_boxplot()+
  geom_jitter((aes(color=Hormonal_binary)),width = 0.25)+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  theme_cowplot(font_size = 12)+
  labs(y='Cytototic score per sample',
       x='Hormonal treatment',
       title = 'T_CD8')+
  guides(color='none');p1

p2<-sample_sscore%>%
  filter(level2_anno=='NK')%>%
  #filter(Lesion_binary=='OE')%>%
  filter(func=='Cytotoxic')%>%
  ggplot(aes(Hormonal_binary,score,color=Hormonal_binary))+
  geom_boxplot()+
  geom_jitter((aes(color=Hormonal_binary)),width = 0.25)+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  theme_cowplot(font_size = 12)+
  labs(y='Cytototic score per sample',
       x='Hormonal treatment',
       title = 'NK')+
  guides(color='none');p2

p3<-sample_sscore%>%
  filter(level2_anno=='T_CD8')%>%
  #filter(Lesion_binary=='EcE')%>%
  filter(func=='Dysfunc.')%>%
  ggplot(aes(Hormonal_binary,score,color=Hormonal_binary))+
  geom_boxplot()+
  geom_jitter((aes(color=Hormonal_binary)),width = 0.25)+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  theme_cowplot(font_size = 12)+
  labs(y='Dysfunc. score per sample',
       x='Hormonal treatment',
       title = 'T_CD8')+
  guides(color='none');p3

p4<-sample_sscore%>%
  filter(level2_anno=='NK')%>%
  #filter(Lesion_binary=='EcE')%>%
  filter(func=='Dysfunc.')%>%
  ggplot(aes(Hormonal_binary,score,color=Hormonal_binary))+
  geom_boxplot()+
  geom_jitter((aes(color=Hormonal_binary)),width = 0.25)+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  theme_cowplot(font_size = 12)+
  labs(y='Dysfunc. score per sample',
       x='Hormonal treatment',
       title = 'NK')+
  guides(color='none');p4

ggsave('NK_ex&cyto_score_persample_Hor.pdf',p2+p4+plot_layout(ncol = 1),dpi = 300,width =50,height = 140,units = 'mm')
ggsave('CD8T_ex&cyto_score_persample_Hor.pdf',p1+p3+plot_layout(ncol = 1),dpi = 300,width =50,height = 140,units = 'mm')

p1+p3+p2+p4+plot_layout(ncol = 2)


p1<-sample_sscore%>%
  filter(level2_anno=='T_CD8')%>%
  #filter(Lesion_binary=='EcE')%>%
  filter(func=='Cytotoxic')%>%
  ggplot(aes(Hormonal_binary,score,color=Hormonal_binary))+
  geom_boxplot()+
  geom_jitter((aes(color=Hormonal_binary)),width = 0.25)+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  theme_cowplot(font_size = 12)+
  labs(y='Cytototic score per sample',
       x='Hormonal treatment',
       title = 'T_CD8')+
  guides(color='none');p1

#####
sample_sscore%>%
  filter(level2_anno=='T_CD8')%>%
  #filter(Lesion_binary=='EcE')%>%
  #filter(func=='Cytotoxic')%>%
  ggplot(aes(Hormonal_binary,score,color=Hormonal_binary))+
  geom_boxplot()+
  geom_jitter((aes(color=Hormonal_binary)),width = 0.25)+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_compare_means(comparisons = list(c('Yes','No')))+
  theme_cowplot(font_size = 12)+
  facet_wrap(~func,scales = 'free_y')+
  labs(y='Cytototic score per sample',
       x='Hormonal treatment',
       title = 'T_CD8')+
  guides(color='none')+
  scale_y_continuous(expand = c(0,0.5))

sample_sscore <- tmeta %>%
  filter(sample %in% sample_count) %>%
  group_by(sample, level2_anno) %>%
  summarise(
    across(all_of(numeric_cols), ~ mean(., na.rm = TRUE)),
    .groups = 'drop'
  ) %>%
  left_join(
    # 3. 确保sample键值唯一性
    tmeta %>%
      distinct(sample, Hormonal_binary, Lesion_binary) %>%
      group_by(sample) %>%
      filter(row_number() == 1) %>% # 处理可能的重复样本
      ungroup(),
    by = 'sample'
  )
library(ggpubr)
p5<-sample_sscore %>%filter(level2_anno=='NK')%>%
  ggplot(aes(Estrogen,Cytotoxic))+geom_point(aes(color=Hormonal_binary),shape=21)+geom_smooth(method = 'lm',color='#914f84')+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_cor()+
  theme_cowplot()
p6<-sample_sscore %>%filter(level2_anno=='NK')%>%
  ggplot(aes(Estrogen,Dysfunc.))+geom_point(aes(color=Hormonal_binary),shape=21)+geom_smooth(method = 'lm',color='#914f84')+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_cor()+
  theme_cowplot()

ggsave('NK_ex&cyto_est_cor_score_persample_Hor.pdf',p5/p6,dpi = 300,width =120,height = 140,units = 'mm')

p5<-sample_sscore %>%filter(level2_anno=='T_CD8')%>%
  ggplot(aes(Estrogen,Cytotoxic))+geom_point(aes(color=Hormonal_binary),shape=21)+geom_smooth(method = 'lm',color='#914f84')+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_cor()+
  theme_cowplot()
p6<-sample_sscore %>%filter(level2_anno=='T_CD8')%>%
  ggplot(aes(Estrogen,Dysfunc.))+geom_point(aes(color=Hormonal_binary),shape=21)+geom_smooth(method = 'lm',color='#914f84')+
  scale_color_manual(values = c('#B2182B','#2166AC'))+
  stat_cor()+
  theme_cowplot()
p5/p6
ggsave('CD8T_ex&cyto_est_cor_score_persample_Hor.pdf',p5/p6,dpi = 300,width =120,height = 140,units = 'mm')
