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

sce = schard::h5ad2seurat("HD/Fib_onlyinOE_OEenriched_noHor.h5ad")
cdstohopx = read.csv('HD/monocle3/Fib_monocletoHopx_cellnames.csv',row.names = 1)
sce = sce[,rownames(cdstohopx)]
sce = sce%>%NormalizeData()
sce = AddMetaData(sce,cdstohopx)

tra_deg = read.csv('HD/monocle3/Fib_monocletoHopx_degsAlongTrajectory.csv',row.names = 1)
ids=annoGene(tra_deg$gene_name,'SYMBOL','human')
protein_gene = ids[ids$biotypes=='protein_coding',]$SYMBOL
tra_deg <- tra_deg %>%
  filter(
    gene_short_name %in% protein_gene,
    !str_detect(gene_short_name, "RPL|RPS")
  )
  


expr_extract <- function(
    seurat_obj,
    features,
    sort_by = "pseudotime",
    assay = "RNA",
    slot = "data",
    n_convolve = 30,
    standard_scale = "row",
    sort = TRUE
) {
  
  # 提取表达矩阵和元数据（保留行列名）
  expr_mat <- GetAssayData(seurat_obj, assay = assay, slot = slot)[features, , drop = FALSE]
  cell_names <- colnames(expr_mat)  # 原始细胞名
  gene_names <- rownames(expr_mat)  # 原始基因名
  metadata <- seurat_obj@meta.data
  
  # 按伪时间排序
  if (sort_by %in% colnames(metadata)) {
    cell_order <- order(metadata[[sort_by]])
    expr_mat <- expr_mat[, cell_order, drop = FALSE]
    cell_names <- cell_names[cell_order]  # 同步更新排序后的细胞名
  } else {
    stop(paste("Column", sort_by, "not found in metadata"))
  }
  
  # 数据平滑（移动平均）
  if (!is.null(n_convolve)) {
    # 计算有效索引（所有基因共享相同的有效位置）
    first_gene <- stats::filter(expr_mat[1, ], rep(1/n_convolve, n_convolve), sides = 2)
    valid_indices <- which(!is.na(first_gene))
    
    # 对每个基因应用平滑并截取有效区间
    smoothed <- apply(expr_mat, 1, function(gene_expr) {
      filtered <- stats::filter(gene_expr, rep(1/n_convolve, n_convolve), sides = 2)
      as.numeric(filtered[valid_indices])  # 统一截取有效部分
    })
    
    # 更新细胞名（根据有效索引）
    cell_names <- cell_names[valid_indices]
    
    # 重建矩阵并恢复名称
    expr_mat <- t(smoothed)
    colnames(expr_mat) <- cell_names
    rownames(expr_mat) <- gene_names
  }
  
  # 标准化处理（保持名称）
  if (standard_scale == "row") {
    expr_mat <- t(scale(t(expr_mat)))
    rownames(expr_mat) <- gene_names
    colnames(expr_mat) <- cell_names
  } else if (standard_scale == "col") {
    expr_mat <- scale(expr_mat)
    rownames(expr_mat) <- gene_names
    colnames(expr_mat) <- cell_names
  }
  
  # 按最大表达排序基因（保持名称）
  if (sort) {
    max_idx <- apply(expr_mat, 1, which.max)
    gene_order <- order(max_idx)
    expr_mat <- expr_mat[gene_order, , drop = FALSE]
    rownames(expr_mat) <- gene_names[gene_order]  # 更新排序后的基因名
  }
  
  return(expr_mat)
}

expr_mat<- expr_extract(sce,tra_deg$gene_short_name[1:1000],sort_by = 'pseudotime')
col_fun_heatmap <- colorRamp2(
  breaks = c(-4, 0, 4),  # 数值范围
  colors = c("#0571b0", "#f7f7f7", "#ca0020")  # coolwarm的HEX值
)

col_fun_viridis <- colorRamp2(c(0, 11, 22), viridis(3, option = "plasma"))
anno_df <- sce@meta.data[colnames(expr_mat),c('pseudotime','level3_ordered')]
ha = HeatmapAnnotation(df = anno_df,
                       col = list(pseudotime = col_fun_viridis,
                                  level3_ordered = c('Fib5_PEG3'='#cbae90',
                                                     'Fib8'='#7291ad',
                                                     'Fib9_HOPX'='#629fbe')
                       )
)
genes_label = c('TCF21','PEG3','GSTA1','ARX','ALDH1A1','LHX9',
  'CTHRC1','COL10A1','HOPX','COL1A2','COL1A1',
  'SFRP4','FAP','FN1','SFRP2','CXCL2','RUNX1',
  'RUNX2','NNMT','SOD2','C7','NFKBIA','CTNNB1',
  'C3','IL1R1','CXCL8','CXCL3')
positions <- as.numeric(na.omit(match(genes_label,rownames(expr_mat))))
row = rowAnnotation(genes = anno_mark(at = positions, 
                                   labels = genes_label))

p1<- Heatmap(expr_mat,use_raster=T,
        cluster_rows = F,cluster_columns = F,show_row_names = F,show_column_names = F,
        top_annotation = ha,right_annotation = row,
        col = col_fun_heatmap,
        )
pdf('HD/monocle3/heatmap.pdf')
p1
dev.off()
####################################################################

tfs = read.csv('HD/monocle3/Fib_OE_tfs_activities_alongtra.csv',row.names = 1)

tfs_up <- tfs %>%
  filter(sign == 1, padj < 0.01) %>%    # 筛选 sign=1 且 padj<0.01 的行
  arrange(desc(corr)) %>%              # 按 corr 列降序排序（从大到小）
  mutate(rank = row_number())
tfs_down <- tfs %>%
  filter(sign == -1, padj < 0.01) %>%    # 筛选 sign=1 且 padj<0.01 的行
  arrange(desc(-corr)) %>%              # 按 corr 列降序排序（从大到小）
  mutate(rank = row_number())


library(ggplot2)
library(ggrepel)  # 确保已安装 ggrepel 包
library(cowplot)

p2<-ggplot() +
  # 绘制所有蓝色点
  geom_point(
    data = tfs_up%>%filter(rank%in%c(21:477)),
    aes(x = rank, y = corr),
    size = 1,
    color = "blue"
  ) +
  # 高亮特定红色点
  geom_point(
    data = tfs_up %>% filter(rank%in%c(1:20)),
    aes(x = rank, y = corr),
    color = "red",size=1
  ) +
  # 添加文本标签（使用 ggrepel 防重叠）
  geom_text_repel(
    data = tfs_up %>% filter(name %in% c('RUNX2','SMAD4','SMAD3','EGR1','STAT6','SMAD1','STAT3')),
    aes(x = rank, y = corr, label = name),
    size = 3,
    max.overlaps = Inf,
    color = "black",
    direction = "y",            # 仅在垂直方向调整位置
    nudge_x =350,
    hjust = 0,# 初始向上偏移量（根据数据范围调整）
    xlim = c(NA, Inf),
  ) +
  labs(y='Correlation with pseudotime',
       x='Rank')+
  theme_cowplot(font_size = 12)
ggsave('HD/monocle3/tfs_up_alongwithTra.pdf', p2,
       height = 60, width = 60, units = "mm", dpi = 300)

p3<-ggplot() +
  # 绘制所有蓝色点
  geom_point(
    data = tfs_down%>%filter(rank%in%c(21:195)),
    aes(x = rank, y = corr),
    size = 1,
    color = "blue"
  ) +
  # 高亮特定红色点
  geom_point(
    data = tfs_down %>% filter(rank%in%c(1:20)),
    aes(x = rank, y = corr),
    color = "red",size=1
  ) +
  # 添加文本标签（使用 ggrepel 防重叠）
  geom_text_repel(
    data = tfs_down %>% filter(name %in% c('ZEB1','SMAD7','KLF17','ZBTB18','ZNF382','HIF3A')),
    aes(x = rank, y = corr, label = name),
    size = 3,
    max.overlaps = Inf,
    color = "black",
    direction = "y",            # 仅在垂直方向调整位置
    nudge_x =150,
    hjust = 0,# 初始向上偏移量（根据数据范围调整）
    xlim = c(NA, Inf),
  ) +
  labs(y='Correlation with pseudotime',
       x='Rank')+
  theme_cowplot(font_size = 12)
p3/p2
ggsave('HD/monocle3/tfs_alongwithTra.pdf', p2/p3,
       height = 120, width = 75, units = "mm", dpi = 300)


###################################
library(nichenetr)
weighted_networks <- readRDS('../Nichenet/weighted_networks_nsga2r_final.rds')
ligand_tf_matrix <- readRDS("../Nichenet/ligand_tf_matrix_nsga2r_final.rds")

lr_network <- readRDS("../Nichenet/lr_network_human_21122021.rds")
sig_network <- readRDS("../Nichenet/signaling_network_human_21122021.rds")
gr_network <- readRDS("../Nichenet/gr_network_human_21122021.rds")

ligands_oi <- "TGFB1" # this can be a list of multiple ligands if required
targets_oi <- c("RUNX2",'SMAD2','SMAD3')

active_signaling_network <- get_ligand_signaling_path(ligands_all = ligands_oi,
                                                      targets_all = targets_oi,
                                                      weighted_networks = weighted_networks,
                                                      ligand_tf_matrix = ligand_tf_matrix,
                                                      top_n_regulators = 4,
                                                      minmax_scaling = TRUE) 


graph_min_max <- diagrammer_format_signaling_graph(signaling_graph_list = active_signaling_network,
                                                   ligands_all = ligands_oi, targets_all = targets_oi,
                                                   sig_color = "indianred", gr_color = "steelblue")

# To render the graph in RStudio Viewer, uncomment following line of code
# DiagrammeR::render_graph(graph_min_max, layout = "tree")

# To export/draw the svg, you need to install DiagrammeRsvg
graph_svg <- DiagrammeRsvg::export_svg(DiagrammeR::render_graph(graph_min_max, layout = "tree", output = "graph"))
cowplot::ggdraw() + cowplot::draw_image(charToRaw(graph_svg))
pdf('HD/monocle3/gene_regulatory.pdf')
dev.off()

data_source_network <- infer_supporting_datasources(signaling_graph_list = active_signaling_network,
                                                    lr_network = lr_network, sig_network = sig_network, gr_network = gr_network)
head(data_source_network) 