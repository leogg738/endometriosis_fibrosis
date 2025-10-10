library(tidyverse)
library(Seurat)
library(patchwork)

sce = schard::h5ad2seurat('HD/monocle3/EM_MNP_scANVI.h5ad')

pstime = read.csv('HD/monocle3/MNP_v8c2_cellrank_pseudotime&latenttime.csv',row.names = 1)
gene_pstime = read.csv('HD/monocle3/MNP_IL1B_driver_genes.csv')

sce = sce[,rownames(pstime)]

sce <- AddMetaData(sce,pstime)

DimPlot(sce,reduction = 'Xumap_',group.by = 'level3_ordered')|FeaturePlot(sce,features = colnames(pstime),reduction = 'Xumap_')

subsce <- sce%>%subset(level3_ordered%in%c('Monocyte','Macrophage_CLEC5A','Macrophage_IL1B'))
subsce <- NormalizeData(subsce)

color_scheme <- c('IL1B'='#850000',
                  'EREG'='#ED1C24',
                  'NFKB1'='#EA906C',
                  'IL1A'='#cbae90',
                  'CCR2'='#0000CD',
                  'VEGFA'='#78CFFF',
                  'TGFBI'='#0A9B75',
                  'HIF1A' = '#9370DB',
                  'CCL2' = '#20B2AA')  
                  


# 优化版本（更高效的内存使用）
expr_mat <- subsce@meta.data %>%
  # 添加细胞ID列用于连接
  tibble::rownames_to_column("cell_id") %>%
  
  # 获取表达矩阵（细胞×基因）
  left_join(
    subsce@assays$RNA@data[names(color_scheme), ] %>%
      as.matrix() %>%
      t() %>%
      as.data.frame() %>%
      tibble::rownames_to_column("cell_id"),
    by = "cell_id"
  ) %>%
  
  # 计算分箱伪时间
  mutate(
    pseudotime_binned = ntile(latent_time, n = round(max(latent_time)/0.1)),
    pseudotime_binned_mean = (pseudotime_binned - 1)*0.1 + 0.05
  ) %>%
  
  # 转换为长格式
  pivot_longer(
    cols = all_of(names(color_scheme)),
    names_to = "gene_name",
    values_to = "expr"
  ) %>%
  
  # 移除临时ID列
  select(-cell_id)
cell_type_order = expr_mat %>%
  rstatix::freq_table(pseudotime_binned_mean, level3_ordered) %>%
  dplyr::group_by(level3_ordered) %>%
  dplyr::filter(max(n) == n) %>%
  dplyr::arrange(pseudotime_binned_mean) %>%
  dplyr::pull(level3_ordered) %>%
  unique()

p <- expr_mat %>%
  dplyr::left_join(color_scheme %>% 
                     enframe(name = 'gene_name', value = "gene_color") %>%
                     dplyr::mutate(gene_color = factor(gene_color, levels = unname(color_scheme))),
                   by = 'gene_name') %>% 
  ggplot(aes(x = latent_time, y = expr, color = gene_color, fill = gene_color)) +
  #geom_point(alpha = 0.5) +
  geom_smooth(method = "gam", formula = y ~ splines::ns(x, df=10)) +
  scale_x_continuous(expand = expansion(0,0)) +
  scale_y_continuous( n.breaks = 5) +
  scale_color_manual(values = unname(color_scheme), labels = names(color_scheme)) +
  scale_fill_manual(values = unname(color_scheme), labels = names(color_scheme)) +
  labs(x = "Pseudotime", y = "Log-norm epxression", color = "Gene name", fill = "Gene name") +
  #facet_wrap(~ facet_nr, ncol = 1, scales = "free_y") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank(), strip.text = element_blank(),
        axis.ticks.x = element_blank(),
        panel.border = element_rect(fill = NA, color = "black", linewidth = 0.25)) +
  # Violin plot showing distribution of cell types along pseudotime
  expr_mat %>%
  dplyr::mutate(level_3_annot = factor(level3_ordered, levels = cell_type_order)) %>%
  ggplot(aes(x = latent_time, y = level_3_annot)) +
  geom_violin(fill = "grey50") +
  scale_x_continuous(expand = expansion(0,0)) +
  #scale_y_discrete(labels = function(x) prettify_labels(x, 20)) +
  labs(x = "Pseudotime", y = "Cell type") +
  theme_classic(base_size = 12) +
  theme(axis.text.x.bottom = element_text(angle = 0, hjust = 0.5),
        panel.border = element_rect(fill = NA, color = "black", linewidth = 0.25)) +
  plot_layout(ncol = 1, heights = c(3,1));p

ggsave('HD/monocle3/monotoil1b_markeralongPesudo.pdf', 
       p,
       height = 70, width = 125, units = "mm", dpi = 300)


library(Seurat)
library(ComplexHeatmap)
library(circlize)
library(dplyr)
library(ggplot2)
library(RColorBrewer)
library(AnnoProbe)
library(viridis)
library(cowplot)
library(ggrepel)

gene_pstime <- gene_pstime%>%filter(Macrophage_IL1B_4_qval<0.05)

ids=annoGene(gene_pstime$X,'SYMBOL','human')
protein_gene = ids[ids$biotypes=='protein_coding',]$SYMBOL
gene_pstime <- gene_pstime %>%
  filter(
    X %in% protein_gene,
    !str_detect(X, "RPL|RPS")
  )

expr_mat<- expr_extract(subsce,gene_pstime$X[1:1000],sort_by = 'latent_time')
col_fun_heatmap <- colorRamp2(
  breaks = c(-4, 0, 4),  # 数值范围
  colors = c("#0571b0", "#f7f7f7", "#ca0020")  # coolwarm的HEX值
)

col_fun_viridis <- colorRamp2(c(0,0.5,1), viridis(3, option = "plasma"))
anno_df <- subsce@meta.data[colnames(expr_mat),c('latent_time','level3_ordered')]
ha = HeatmapAnnotation(df = anno_df,
                       col = list(latent_time = col_fun_viridis,
                                  level3_ordered = c('Monocyte'='#5cae07',
                                                     'Macrophage_IL1B'='#476626',
                                                     'Macrophage_CLEC5A'='#c9f8ce'
                                  )
                       )
)
genes_label = c('S100A9','S100A8','LYZ',"VCAN","FCGR3A","CLEC10A","TUBB",'CCL2','CCR2',
                "CSF2RA",'NFKB1','CCL20','VEGFA','EREG','IL1A','AREG','HIF1A','CCRL2','IL1R1','IL6','TGFBI','TNF','IL4R','SPP1','FN1')
positions <- as.numeric(na.omit(match(genes_label,rownames(expr_mat))))
row = rowAnnotation(genes = anno_mark(at = positions, 
                                      labels = genes_label))

p1<- Heatmap(expr_mat,use_raster=T,
             cluster_rows = F,cluster_columns = F,show_row_names = F,show_column_names = F,
             top_annotation = ha,right_annotation = row,
             col = col_fun_heatmap,
)



pdf('HD/monocle3/MNP_mono_to_il1b_genetra_heatmap.pdf')
p1
dev.off()
