library(ggplot2)
library(tidyverse)
library(ggpubr)
library(cowplot)
library(ggbeeswarm)
library(ComplexHeatmap)
library(RColorBrewer)
library(scales)


all_meta  =read.csv(gzfile('all_meta_20250519.csv.gz'),row.names = 1)
all_meta  =all_meta%>%distinct(sample,.keep_all = T)
write.csv(all_meta,'sample_metadata_fromscobj.csv')




table(all_meta$level15_anno)
Fib_meta = all_meta%>%
  filter(level2_anno%in%c('Fib_OE',"Fib_EcE",'Mesothelial'))%>%
  filter(Lesion_type_corrected%in%c('EcE','OE'))
fib_colors = c('EnS_eS'='#efc034',
'EnS_dS'='#ef972b',
'Fib1_PI16'='#bd7879',
'Fib2'='#f6b27b',
'Fib3_CXCL14'='#d8b649',
'Fib4_KRT8'='#dfb3e4',
'Fib5_PEG3'='#cbae90',
'Fib6_Myo-like'='#d54481',
'Fib7_CDKN1A'='#daf5db',
'Fib8'='#7291ad',
'Fib9_HOPX'='#629fbe',
'Mesothelial'='#d45e80')

pdf('Fib_OE&EcE_props_bar.pdf',width = 6,height = 1)
Fib_meta%>%
  count(Lesion_type_corrected,level3_reordered,name = 'cell_count')%>%
  group_by(Lesion_type_corrected)%>%
  mutate(proportion = cell_count/sum(cell_count))%>%
  ungroup()%>%
  ggplot(aes(Lesion_type_corrected, proportion, fill = level3_reordered)) +
  geom_col(position = "stack") +
  scale_fill_manual(values = fib_colors) +
  scale_y_continuous(expand = c(0, 0)) +
  scale_x_discrete(expand = c(0,0))+
  #scale_x_discrete(position = "bottom") +
  labs(y='Proportion')+
  theme_bw(base_size = 14) +
  #facet_wrap(~Hormonal_binary)+
  theme(
    axis.text.x = element_text(colour = 'black',angle = 0,),         
    axis.title.x = element_blank(),        
    legend.position = "right"              
  )+coord_flip()
dev.off()
################
Fib_meta = all_meta%>%
  filter(level2_anno%in%c('Fib_OE',"Fib_EcE",'Mesothelial'))
table(Fib_meta$Lesion_type_corrected)

Fib_meta$Lesion_type_binary = Fib_meta$Lesion_type_corrected
Fib_meta$Lesion_type_binary = ifelse(Fib_meta$Lesion_type_binary%in%c('Bladder','Peritoneum','Rectal_Serosa','Uterosacral ligament'),'Intraperitoneal locations',
                                     ifelse(Fib_meta$Lesion_type_binary=='cEuE','EuE',
                                            ifelse(Fib_meta$Lesion_type_binary=='EcPA','EcE',Fib_meta$Lesion_type_binary)))
Fib_meta$Lesion_type_binary = factor(Fib_meta$Lesion_type_binary,levels = rev(c('EuE','EcE','Intraperitoneal locations','OE','Ovary')))

Fib_meta%>%
  count(Lesion_type_binary,level3_reordered,name = 'cell_count')%>%
  group_by(Lesion_type_binary)%>%
  mutate(proportion = cell_count/sum(cell_count))%>%
  ungroup()%>%
  ggplot(aes(Lesion_type_binary,proportion, fill = level3_reordered)) +
  geom_col(position = "stack") +
  scale_fill_manual(values = fib_colors) +
  scale_y_continuous(expand = c(0, 0)) +
  scale_x_discrete(expand = c(0,0))+
  #scale_x_discrete(position = "bottom") +
  labs(y='Proportion')+
  theme_bw(base_size = 14) +
  #facet_wrap(~Hormonal_binary)+
  theme(
    axis.text.y = element_text(colour = 'black',angle = 0,),        
    axis.title.y = element_blank(),         
    legend.position = "right"              
  )+coord_flip()
pdf('Fib_lesion_props_bar.pdf',width = 9,height = 2.5)
dev.off()

Fib_meta$Lesion_type_binary = factor(Fib_meta$Lesion_type_binary,levels = c('EuE','EcE','Intraperitoneal locations','OE','Ovary'))
res.chisq <- chisq.test(table(Fib_meta$level3_reordered, Fib_meta$Lesion_type_binary))
R.oe <- (res.chisq$observed) / (res.chisq$expected)
#R.oe <- R.oe[,c(1:4)]
p1 <-pheatmap::pheatmap(R.oe,
                        cluster_rows = FALSE,
                        color = c("#FEE8C8", "#FDBB84", "#FC8D59", "#EF6548"),
                        breaks = c(0, 1, 1.5, 3, max(R.oe)),
                        cluster_cols = FALSE,
                        angle_col = 45,
                        fontsize = 10, border_color = "white",
                        display_numbers = matrix(ifelse(R.oe > 3, "+++", ifelse(R.oe > 1.5, "++", ifelse(R.oe > 1, "+", "+/-"))), nrow(R.oe)),
                        number_color = "black"
)
pdf('Fib_lesion_props_Roe.pdf',width = 3.5,height = 4)
p1
dev.off()


Fib_inter = read.csv(gzfile('EM_all_metadata.csv/Fib_interOvary&Peri_meta.csv.gz'),row.names = 1)
table(Fib_inter$Lesion_type_corrected)
Fib_inter$Lesion_type_corrected = ifelse(Fib_inter$Lesion_type_corrected=='',
                                         Fib_inter$Lesion_type,Fib_inter$Lesion_type_corrected)
table(Fib_inter$Dataset)
Fib_inter$Lesion_type_corrected = ifelse(Fib_inter$Dataset=='Wu_ovary','Ovary_Wu',Fib_inter$Lesion_type_corrected)
table(Fib_inter$Lesion_type_corrected)

Fib_OE = Fib_inter%>%filter(Lesion_type_corrected%in%c('OE','Ovary','Ovary_Wu'))
table(Fib_OE$Fib_cl)

# 定义聚类到细胞类型的映射列表
cluster_celltype <- list(
  Mesothelial = c('Mesothelial'),
  Fib1_PI16 = c('Fib1_PI16'),
  Fib2 = c('Fib2','Ovarian stromal_13'),
  Fib3_CXCL14 = c('Fib3_CXCL14'),
  Fib4_KRT8 = c('Fib4_KRT8'),
  Fib5_PEG3 = c('Fib5_PEG3',paste0("Ovarian stromal_",c(0,2,3,6,10))),
  `Fib6_Myo-like` = c('Fib6_Myo-like',paste0('Ovarian stromal_',8:9)),
  Fib7_CDKN1A = c('Fib7_CDKN1A',paste0('Ovarian stromal_',c(1,4,5,7,11,12))),
  Fib8 = c('Fib8'),
  Fib9_HOPX = c('Fib9_HOPX')
)

# 将列表转换为长格式数据框（tidy data）
mapping_df <- stack(cluster_celltype) %>%
  set_names(c("Fib_cl", "new_anno"))

# 映射到 ad 对象的 obs 列（假设 ad 是 Seurat/SingleCellExperiment 对象）
Fib_OE$new_anno <- mapping_df$new_anno[match(Fib_OE$Fib_cl, mapping_df$Fib_cl)]

# 验证映射结果
table(Fib_OE$new_anno, useNA = "ifany")  # 检查是否有未匹配的 NA

Fib_OE%>%count(new_anno,Lesion_type_corrected,name = 'cell_count')%>%
  group_by(Lesion_type_corrected)%>%
  mutate(proportion = cell_count/sum(cell_count))%>%
  ungroup()%>%
  ggplot(aes(Lesion_type_corrected, proportion, fill = new_anno)) +
  geom_col(position = "stack") +
  scale_fill_manual(values = fib_colors) +
  scale_y_continuous(expand = c(0, 0)) +
  scale_x_discrete(expand = c(0,0))+
  #scale_x_discrete(position = "bottom") +
  labs(y='Proportion')+
  theme_bw(base_size = 14) +
  theme(axis.text.x = element_text(angle = 30,hjust = 1,vjust = 1))+
  #facet_wrap(~Hormonal_binary)+
  theme(
    axis.text.x = element_text(colour = 'black',angle = 30,hjust = 1,vjust = 1),     
    axis.title.x = element_blank(),         
    legend.position = "right"             
  )+
  guides(fill='none')
pdf('Fib_OE&Ovary_wu_prop_bar.pdf',width = 1.5,height = 3)
dev.off()


############################
deg = read.csv('EM_all_metadata.csv/fib_sig_markers.csv',row.names = 1)

deg = deg%>%filter(group%in%c('Fib4_KRT8','Fib9_HOPX'))%>%
  mutate(
    group_jitter = as.numeric(factor(group)) + runif(n(), -0.3, 0.3)
  )

highlight_genes <- list(
  c('KRT8','KRT18','KRT19','CRABP2','BGN','COL5A2','NNMT','FAP','POSTN','CXCL8'),
  c('COL10A1','HOPX','SDC1','SFRP4','RUNX2','FNDC1','IGFBP2')
)
fib4_genes = c('KRT8','KRT18','EGFL6','CRABP2','BGN','COL5A2','NNMT','FAP','POSTN','CXCL8')
library(ggrepel)
fib4 = deg %>% filter(group=='Fib4_KRT8')

p <- ggplot() +
 
  geom_point(
    data = fib4 %>% filter(pvals_adj > 0.05 | logfoldchanges < 0.25),
    aes(x = group_jitter, y = logfoldchanges, size = pct_nz_group),
    color = "#D7D7D7",
    alpha = 0.6
  ) +
  
  geom_point(
    data = fib4 %>% filter(pvals_adj <= 0.05 & logfoldchanges >= 0.25),
    aes(x = group_jitter, y = logfoldchanges, size = pct_nz_group, color = group),
    alpha = 0.8
  ) +
  geom_point(
    data = fib4 %>% filter(names%in%fib4_genes),
    aes(x = group_jitter, y = logfoldchanges, size = pct_nz_group, fill= group),
    color='black',
    shape=21,
    alpha = 0.8
  )+
 
  scale_color_manual(values = '#dfb3e4') +
  scale_fill_manual(values = '#dfb3e4')+
 
  scale_size_continuous(range = c(0.1, 1)) +
 
  theme_cowplot(font_size = 12) +
  scale_y_continuous(limits = c(-3,8))+
  labs(x = "", y = "Log2(fold changes)",size = 'Expressed (%)')+
  theme(legend.position = "bottom")+
  guides(fill='none',color='none')+
  geom_text_repel(  
    data = fib4 %>% filter(names %in% fib4_genes),
    aes(x = group_jitter, y = logfoldchanges, label = names),
    size = 4,
    box.padding = 0.5,          
    direction = "y",          
    nudge_y = 1.5,             
    ylim = c(1.5, Inf),       
    segment.size = 0.3,        
    segment.alpha = 0.6,     
    max.overlaps = Inf,
    force = 0.5,              
    hjust = 0,                 
    color = "black"            
  ) 
p
p <- ggrastr::rasterize(p, layers = "Point", dpi = 600)
# 保存图形
ggsave("fib4_deg_volc.pdf", p, width = 3, height = 3, dpi = 600)


##
fib9_genes = c('COL10A1','HOPX','SDC1','SFRP4','RUNX2','FNDC1','IGFBP2','IGFBP3')
fib9 = deg %>% filter(group=='Fib9_HOPX')

p <- ggplot() +
 
  geom_point(
    data = fib9 %>% filter(pvals_adj > 0.05 | logfoldchanges < 0.25),
    aes(x = group_jitter, y = logfoldchanges, size = pct_nz_group),
    color = "#D7D7D7",
    alpha = 0.6
  ) +
 
  geom_point(
    data = fib9 %>% filter(pvals_adj <= 0.05 & logfoldchanges >= 0.25),
    aes(x = group_jitter, y = logfoldchanges, size = pct_nz_group, color = group),
    alpha = 0.8
  ) +
  geom_point(
    data = fib9 %>% filter(names%in%fib9_genes),
    aes(x = group_jitter, y = logfoldchanges, size = pct_nz_group, fill= group),
    color='black',
    shape=21,
    alpha = 0.8
  )+
 
  scale_color_manual(values = '#629fbe') +
  scale_fill_manual(values = '#629fbe')+
 
  scale_size_continuous(range = c(0.1, 1)) +

  theme_cowplot(font_size = 12) +
  scale_y_continuous(limits = c(-3,8))+
  labs(x = "", y = "Log2(fold changes)",size = 'Expressed (%)')+
  theme(legend.position = "bottom")+
  guides(fill='none',color='none')+
  geom_text_repel(  
    data = fib9 %>% filter(names %in% fib9_genes),
    aes(x = group_jitter, y = logfoldchanges, label = names),
    size = 4,
    box.padding = 1,         
    direction = "y",          
    nudge_y = 1.5,             
    ylim = c(1.5, Inf),         
    segment.size = 0.3,        
    segment.alpha = 0.6,       
    max.overlaps = Inf,
    force = 0.5,                
    hjust = 0,                 
    color = "black"            
  ) 
ggsave("fib9_deg_volc.pdf", p, width = 3, height = 3, dpi = 600)


fib4_go = read.csv('EM_all_metadata.csv/Fib4_marker_GOBP_enrich.csv',row.names = 1)
fib4_go$Term =  str_split_fixed(
  fib4_go$Term, 
  pattern = fixed(" (GO"),  
  n = 2                     
)[, 1]
fib4_go <- fib4_go %>%
  separate(
    col = Overlap,
    into = c("numerator", "denominator"),
    sep = "/",
    convert = TRUE 
  ) %>%
  mutate(
    Overlap_ratio = numerator / denominator,
    .keep = "unused"  
  )

fib4_go %>% .[c('0','10','13','21','32'),]%>%
  mutate(
    Term = factor(Term, levels = Term[order(Combined.Score)])
  )%>%
  ggplot(aes(Combined.Score,Term))+
  geom_point(aes(fill=-log10(Adjusted.P.value),size=Overlap_ratio),
             shape=21,color='black')+
  #scale_size_continuous(range = c(2, 4)) +
  theme_cowplot(font_size = 12)+
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_line(color = 'grey',linewidth = 0.5),
        axis.text = element_text(colour = 'black'))+
  scale_fill_gradient2(low = 'white',mid = "#F1B6DA" ,high = '#dfb3e4',midpoint =10 )
pdf('fib4_go_enrich.pdf',width = 7,height =2.5)
dev.off()

fib9_go = read.csv('EM_all_metadata.csv/Fib9_marker_GOBP_enrich.csv',row.names = 1)
fib9_go$Term =  str_split_fixed(
  fib9_go$Term, 
  pattern = fixed(" (GO"), 
  n = 2                    
)[, 1]
fib9_go <- fib9_go %>%
  separate(
    col = Overlap,
    into = c("numerator", "denominator"),
    sep = "/",
    convert = TRUE 
  ) %>%
  mutate(
    Overlap_ratio = numerator / denominator,
    .keep = "unused" 
  )

fib9_go %>% .[c('0','7','11','23','60'),]%>%
  mutate(
    Term = factor(Term, levels = Term[order(Combined.Score)])
  )%>%
  ggplot(aes(Combined.Score,Term))+
  geom_point(aes(fill=-log10(Adjusted.P.value),size=Overlap_ratio),
             shape=21,color='black')+
  #scale_size_continuous(range = c(2, 4)) +
  theme_cowplot(font_size = 12)+
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_line(color = 'grey',linewidth = 0.5),
        axis.text = element_text(colour = 'black'))+
  scale_fill_gradient2(low = 'white',mid = "#6699cc" ,high ='#629fbe',midpoint =5 )
pdf('fib9_go_enrich.pdf',width = 6,height =2.5)
dev.off()
