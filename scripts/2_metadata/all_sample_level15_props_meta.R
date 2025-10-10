library(ggplot2)
library(tidyverse)
library(ggpubr)
library(cowplot)
library(ggbeeswarm)
library(ComplexHeatmap)


all_meta  =read.csv('EM_all_metadata.csv/EM_all_metadata.csv',row.names = 1)
all_meta$Lesion_type_corrected = ifelse(all_meta$Lesion_type_corrected=='EcPA','EcE',all_meta$Lesion_type_corrected)
table(all_meta$level15_anno)
all_meta$Lesion_type_corrected = factor(all_meta$Lesion_type_corrected,
                                        levels = c('cEuE','EuE','EcE','OE',
                                                   'Bladder','Peritoneum','Rectal_Serosa','Uterosacral ligament','Ovary'))
Location = data.frame(Lesion_type_corrected=c('cEuE','EuE','EcE','OE',
                                              'Bladder','Peritoneum','Rectal_Serosa','Uterosacral ligament','Ovary'),
                      Location = c(rep('Eutopic',2),rep('Ectopic',2),rep('Other Location',5)))


cell_pro = all_meta%>%filter(level15_anno!='Neural')%>%
  count(sample,level15_anno,name = 'cell_count')%>%
  group_by(sample)%>%
  mutate(proportion = cell_count/sum(cell_count))%>%
  ungroup()%>%
  left_join(
    all_meta %>%distinct(sample, Lesion_type_corrected,Hormonal_treatment,Stage,Dataset),
    by = "sample"
  )%>%
  left_join(
    Location,by = 'Lesion_type_corrected'
  )

total_proportion <- cell_pro %>%
  group_by(level15_anno) %>%
  summarise(
    total_cell_count = sum(cell_count),  # 汇总所有样本的细胞数量
    total_proportion = total_cell_count / sum(cell_pro$cell_count)  # 全局比例
  ) %>%
  arrange(desc(total_proportion)) 

fibro_prop <- cell_pro %>%
  filter(level15_anno == "Fibroblast") %>%  # 过滤 fibroblast 行
  right_join(distinct(cell_pro, sample), by = "sample") %>%  # 确保所有样本存在
  mutate(proportion = ifelse(is.na(proportion), 0, proportion)) %>%  # 缺失值填充0
  arrange(desc(proportion))  # 按比例降序排列

sample_order <- rev(fibro_prop$sample)
cell_pro <- cell_pro %>%
  mutate(
    sample = factor(sample, levels = sample_order),
    level15_anno = factor(level15_anno,levels = total_proportion$level15_anno)
  )

nature_colors <- c(
  "#4E79A7",  # 沉稳蓝 (主色)
  "#A0CBE8",  # 浅蓝 (辅助色)
  "#F28E2B",  # 暖橙
  "#FFBE7D",  # 浅橙
  "#59A14F",  # 自然绿
  "#8CD17D",  # 浅绿
  "#B6992D",  # 橄榄黄
  "#E15759",  # 暗红
  "#D37295"  # 紫粉
  )

library(ggplot2)
library(patchwork)

# 生成第一个图：堆叠柱状图（细胞比例）
p1 <- cell_pro %>%
  ggplot(aes(sample, proportion, fill = level15_anno)) +
  geom_col(position = "stack") +
  scale_fill_manual(values = nature_colors) +
  scale_y_continuous(expand = c(0, 0)) +
  scale_x_discrete(position = "bottom") +
  labs(y='Proportion')+
  theme_bw(base_size = 14) +
  theme(
    axis.text.x = element_blank(),          # 隐藏x轴标签
    axis.title.x = element_blank(),         # 隐藏x轴标题
    legend.position = "right"               # 调整图例位置
  )

# 生成第二个图：反转柱状图（细胞数量）
p2 <- cell_pro %>%
  ggplot(aes(sample, cell_count)) +
  geom_col() +
  scale_y_reverse(expand = c(0, 0)) +      # 反转y轴并移除空白
  labs(y='Cell count')+
  theme_bw(base_size = 14) +
  theme(
    axis.text.x = element_blank(),         # 隐藏x轴标签
    axis.title.x = element_blank(),        # 隐藏x轴标题
    panel.grid = element_blank(),          # 移除网格线
    axis.ticks.x = element_blank()         # 移除x轴刻度线
  )

# 上下拼接图形（p1在上，p2在下）
combined_plot <- p1 / p2 + 
  plot_layout(nrow = 2, heights = c(3, 2))  # 调整两图高度比例
pdf('all_sample_level15_props.pdf',width = 12,height = 4)
combined_plot
dev.off()

sample_anno = cell_pro%>%
  distinct(sample,Lesion_type_corrected,Hormonal_treatment,Stage,Dataset)

sample_anno = column_to_rownames(sample_anno,'sample')
sample_anno = sample_anno[sample_order,]
sample_anno$Stage = ifelse(sample_anno$Stage=='','Menopause',sample_anno$Stage)
sample_anno$Lesion_type_corrected = factor(sample_anno$Lesion_type_corrected,
                                           levels = c('cEuE','EuE','EcE','OE',
                                                      'Peritoneum','Uterosacral ligament',
                                                      'Rectal_Serosa','Bladder','Ovary'))
sample_anno$Hormonal_treatment = factor(sample_anno$Hormonal_treatment,
                                        levels = c('Not_applicable',
                                                   'Estradiol','Ethinylestradiol',
                                                   'Norethindrone','Norethindrone_acetate',
                                                   'Estradiol&Progesterone','Estradiol&Progesterone&Testosterone'))
sample_anno$Stage = factor(sample_anno$Stage,levels = c('Proliferative','Secretory','Menstrual',
                                                        'Menopause','Hormones','Unknown'))

anno_heatmap = HeatmapAnnotation(
  #Location=sample_anno$Location,
  Lesion_type = sample_anno$Lesion_type_corrected,
  Hormonal_treatment = sample_anno$Hormonal_treatment,
  Stage = sample_anno$Stage,
  Dataset = sample_anno$Dataset,
  show_annotation_name = T,show_legend = T,
  col = list(Hormonal_treatment = c('Not_applicable'='#d7d8da',
                             'Estradiol'='#632c6f',
                             'Estradiol&Progesterone'='#207bb5',
                             'Ethinylestradiol'='#00b5ae',
                             'Norethindrone_acetate'='#da3134',
                             'Estradiol&Progesterone&Testosterone'='#f0b38f',
                             'Norethindrone'='#e77936'),
             Lesion_type = c('EcE'='#feb6b7',
                             'OE'='#c288d5',
                             'EcPA'='#815689',
                             'EuE'='#c1eeaa',
                             'cEuE'='#acd2dc',
                             'Ovary'='#896274',
                             'Bladder'='#0f2fbe',
                             'Peritoneum'='#a089a7',
                             'Rectal_Serosa'='#888aa8',
                             'Uterosacral ligament'='#363739'),
             Dataset = c('Fonseca'='#f8f96d',
                         'Sarsenova'='#fe7e69',
                         'Shin'='#c24b81',
                         'Tan'='#08053b'),
             
             Stage = c('Hormones'= "#8874A3", 
                        'Menopause'="#B89C6F",  
                        'Menstrual'="#5C9B9E",  
                        'Proliferative'="#FF9E4A",  
                        'Unknown'="#A8A8A8", 
                        'Secretory'="#9B6B7F"  )
             )
)


draw(anno_heatmap)

cell_pro_wide <- cell_pro %>%
  pivot_wider(
    id_cols = sample,  # 保留样本和注释列
    names_from = level15_anno,         # 将细胞类型作为列名
    values_from = proportion,          # 填充比例值
    values_fill = 0                    # 缺失值填充为0
  )
cell_pro_wide = column_to_rownames(cell_pro_wide,'sample')
cell_pro_wide = cell_pro_wide[sample_order,]
cell_pro_wide = t(cell_pro_wide)
Heatmap(cell_pro_wide,cluster_columns = F,show_column_names = F,
        top_annotation = anno_heatmap,
        heatmap_legend_param = list(
          labels_gp = gpar(fontsize = 12),
          title_gp = gpar(fontsize = 14)))
pdf('ggplotbar.pdf',width = 15,height = 10)
dev.off()


all_meta  =read.csv('EM_all_metadata.csv/EM_all_metadata.csv',row.names = 1)
all_meta$Stage = ifelse(all_meta$Stage=='','Menopausal',all_meta$Stage)
all_meta$Lesion_type_corrected = ifelse(all_meta$Lesion_type_corrected=='EcPA','EcE',all_meta$Lesion_type_corrected)
table(all_meta$level15_anno)
all_meta$Lesion_type_corrected = factor(all_meta$Lesion_type_corrected,
                                        levels = c('cEuE','EuE','EcE','OE',
                                                   'Bladder','Peritoneum','Rectal_Serosa','Uterosacral ligament','Ovary'))

all_meta$Hormonal_binary = ifelse(all_meta$Hormonal_treatment=='Not_applicable','Without hormones','With hormones')
Location = data.frame(Lesion_type_corrected=c('cEuE','EuE','EcE','OE',
                                              'Bladder','Peritoneum','Rectal_Serosa','Uterosacral ligament','Ovary'),
                      Location = c(rep('Eutopic',2),rep('Ectopic',2),rep('Other locations',5)))


cell_pro = all_meta%>%filter(level15_anno!='Neural')%>%
  left_join(
    Location,by = 'Lesion_type_corrected'
  )%>%
  count(Location,Hormonal_binary,level15_anno,name = 'cell_count')%>%
  group_by(Location,Hormonal_binary)%>%
  mutate(proportion = cell_count/sum(cell_count))%>%
  ungroup()
  

total_proportion <- cell_pro %>%
  group_by(level15_anno) %>%
  summarise(
    total_cell_count = sum(cell_count),  # 汇总所有样本的细胞数量
    total_proportion = total_cell_count / sum(cell_pro$cell_count)  # 全局比例
  ) %>%
  arrange(desc(total_proportion)) 

cell_pro <- cell_pro %>%
  mutate(
    Location = factor(Location,levels = c('Eutopic','Ectopic','Other locations')),
    level15_anno = factor(level15_anno,levels = total_proportion$level15_anno)
  )
pdf('level15_props_withorwithout_hor.pdf',width = 6,height = 4)
cell_pro %>%
  ggplot(aes(Location, proportion, fill = level15_anno)) +
  geom_col(position = "stack") +
  scale_fill_manual(values = nature_colors) +
  scale_y_continuous(expand = c(0, 0)) +
  scale_x_discrete(position = "bottom") +
  labs(y='Proportion')+
  theme_bw(base_size = 14) +
  facet_wrap(~Hormonal_binary)+
  theme(
    axis.text.x = element_text(colour = 'black',angle = 45,hjust = 1,vjust = 1),          # 隐藏x轴标签
    axis.title.x = element_blank(),         # 隐藏x轴标题
    legend.position = "right"               # 调整图例位置
  )
dev.off()


##########
library(ggplot2)
library(data.table)
library(viridis)
library(dplyr)
library(RColorBrewer)
library(scales)

#library(egg)
library(grid)


all_meta  =read.csv(gzfile('all_meta_20250519.csv.gz'),row.names = 1)
table(all_meta$Lesion_type_corrected)
all_meta$Lesion_binary = ifelse(all_meta$Lesion_type_corrected%in%c('Bladder','Ovary','Peritoneum','Rectal_Serosa','Uterosacral ligament'),'No lesion locations',
                             ifelse(all_meta$Lesion_type_corrected=='EcPA','EcE',
                                    ifelse(all_meta$Lesion_type_corrected=='cEuE','EuE',all_meta$Lesion_type_corrected)))
all_meta$index <- rownames(all_meta)
colnames(all_meta)
select_columns <- c('index','sample',"Lesion_binary", "Lesion_type_corrected", "Dataset", "Donor", "Stage_ordered")
meta_sub = all_meta[,select_columns]

d_cell_counts = aggregate(index~., data=meta_sub, FUN=length)
setnames(d_cell_counts, "index", "n_cells")

d_condition = aggregate(n_cells ~ Lesion_binary + Dataset, data=d_cell_counts, FUN=sum)
d_donor_counts = aggregate(sample ~ Lesion_binary + Dataset, data=d_cell_counts, FUN=length)

select_columns <- c('sample',"Lesion_binary", "Lesion_type_corrected", "Dataset", "Donor", "Stage_ordered")
meta_sub = all_meta[,select_columns]
d_donor_hor_counts = aggregate(sample~., data=meta_sub, FUN=length)
table(d_donor_hor_counts$Stage_ordered)

setnames(d_donor_counts, "sample", "n_sample")

# Collect cell and donor counts per organ x study x disease
d_condition = merge(d_donor_counts, d_condition)
head(d_condition)

Lesion_order = rev(c('cEuE','EuE','EcE','EcPA','OE',"Ovary","Bladder","Peritoneum","Rectal_Serosa","Uterosacral ligament"))
organ_colors = c('cEuE'='#c1eeaa',
                 'EuE'='#c1eeaa',
                 'EcE'='#feb6b7',
                 'EcPA'='#feb6b7',
                 'OE'='#c288d5',
                 "Ovary"='#896274',
                 "Bladder"='#896274',
                 "Peritoneum"='#896274',
                 "Rectal_Serosa"='#896274',
                 "Uterosacral ligament"='#896274')

Lesion_order = rev(c('EuE','EcE','OE',"No lesion locations"))
organ_colors = c(
                 'EuE'='#c1eeaa',
                 'EcE'='#feb6b7',
                 
                 'OE'='#c288d5',
                 "No lesion locations"='#896274'
                 )
organ_order = rev(c('EuE','EcE','OE',"No lesion locations"))
d_condition$Lesion_binary = factor(d_condition$Lesion_binary,levels = Lesion_order)

g = ggplot(d_condition, aes(x=Dataset, y=Lesion_binary, size=n_sample, fill=n_cells)) +
  
  # Points
  geom_point(pch=21) +
  
  # Scales
  #scale_color_gradientn(colors=turbo(20)) +
  scale_fill_gradientn(colors=rev(magma(20))) +
  scale_size_area(max_size=8, breaks=c(1, 5, 10, 15, 20)) +
  
  # Style
  coord_cartesian(clip="off") +  # allow plotting outside bounding box, preventing clipping
  theme_minimal(base_size = 12) +
  theme(
    # Vertical x labels
    axis.text.x = element_text(angle=90, vjust=0.5, hjust=1),
    
    # Horizontal labels
    axis.text.y = element_text(
      #color=organ_colors
    ),
    
    # Vertical facets labels
    strip.text.x = element_text(angle=90, hjust=0),
    
    # Grid style
    panel.grid.major = element_line(
      color="grey90",
      linewidth=0.2
    ),
    #         panel.grid.major.x = element_line(
    #             color=alpha("grey80", 0.5),
    #         ),
    #         panel.grid.major.y = element_line(
    #             color=alpha(organ_colors, 0.5),
    #         ),
    panel.grid.minor = element_blank()  # no minor grid
)
g
ggsave('dataset_Lesion_dotplot.pdf',g,width = 120,height = 80,units = 'mm')
