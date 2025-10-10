library(tidyverse)
library(monocle3)
library(SingleCellExperiment)
library(Seurat)
library(patchwork)
library(AnnoProbe)


extract_closest_nodes <- function(cds = NULL,
                                  col_cell_type = 'level_3_annot',
                                  cell_type_oi = NULL,
                                  min_n_cells = NULL) {
  # Extract minimum-spanning tree
  mst <- principal_graph(cds)$UMAP
  
  # Find all the cells that are close to the starting point
  cell_ids <- colnames(cds)[cds[[col_cell_type]] ==  cell_type_oi] # Starting node
  closest_vertex <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
  closest_vertex <- closest_vertex[cell_ids, ]
  
  # Extract one or multiple nodes (with min cells)
  if (!is.null(min_n_cells)) {
    closest_vertex <- closest_vertex %>%
      tibble::enframe(name = "barcode", value = "vertex_id") %>%
      rstatix::freq_table(vertex_id) %>%
      dplyr::filter(n >= min_n_cells) %>%
      dplyr::pull(vertex_id)
  } else {
    closest_vertex <- as.numeric(names(which.max(table(closest_vertex))))
  }
  nodes <- igraph::V(mst)$name[closest_vertex]
  
  return(nodes)
}

extract_cell_trajectory <- function(cds = NULL,
                                    root_node = NULL,
                                    end_nodes = NULL) {
  
  dp_mst <- principal_graph(cds)[["UMAP"]]
  path.nodes <- NULL
  for (end in end_nodes){
    path <- igraph::shortest_paths(
      dp_mst, from <- root_node, to = end, mode = "all",
      algorithm = "unweighted")
    nodes <- path$vpath[[1]]
    path.nodes <- c(path.nodes, nodes)
  }
  path.nodes <- unique(path.nodes)
  
  closest_vertex <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  cells.branch <- closest_vertex[closest_vertex %in% path.nodes,]
  cds.branch <- cds[,rownames(cds@colData) %in% names(cells.branch)]
  
  return(cds.branch)
}


sce <- schard::h5ad2seurat('HD/Fib_onlyinEcE_EcEenriched_noHor.h5ad')
colnames(sce@meta.data)
table(sce@meta.data$level3_ordered)


DimPlot(sce,group.by = 'level3_ordered',reduction = 'Xumap_')

sce <- NormalizeData(sce)

gene_annotation <-data.frame(row.names = rownames(sce),
                             gene_short_name = rownames(sce))

cds <- new_cell_data_set(as(as.matrix(sce@assays$RNA@counts),'sparseMatrix'),
                         cell_metadata = sce@meta.data,
                         gene_metadata = gene_annotation)
reducedDim(cds,'UMAP') <- FetchData(sce,vars = c('Xumap_1','Xumap_2'))
reducedDim(cds,'PCA') <- FetchData(sce,vars = paste0('XscANVI_',1:20))

plot_cells(cds, color_cells_by = "level3_ordered", alpha = 0.5)

assay(cds, "lognorm") <- sce@assays$RNA@data

cds <- cluster_cells(cds, cluster_method = "louvain", k = 15)

plot_cells(cds, color_cells_by = "cluster", show_trajectory_graph = F)

cds_clusterComp <- colData(cds) %>%
  data.frame() %>%
  tibble::add_column(cluster_id = unname(cds@clusters$UMAP$clusters)) %>%
  rstatix::freq_table(cluster_id, level3_ordered)

cds <- learn_graph(cds,learn_graph_control = list(nn.cores = 7, nn.k = 15))

plot_cells(cds, 
           color_cells_by = 'level3_ordered',
           label_groups_by_cluster=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE,
           cell_size=0.5,group_label_size=4)

cds <- order_cells(cds)

p2<-plot_cells(cds,
               color_cells_by = "pseudotime",
               trajectory_graph_color = 'grey80',
               label_cell_groups=F, 
               label_leaves=F,
               label_branch_points=FALSE, 
               label_roots = F,
               graph_label_size=1.5, 
               cell_size = 0.7);p2

pd <- pseudotime(cds, reduction_method = 'UMAP')
pd <- as.data.frame(pd)
cds_metadata <- colData(cds) %>%
  data.frame() %>%
  tibble::add_column(cluster_id = unname(cds@clusters$UMAP$clusters))

cds_metadata$pseudotime <- pd$pd
mean_pd <- cds_metadata%>%group_by(cluster_id)%>%summarise(mean_pd = mean(pseudotime,na.rm=T))

saveRDS(cds,'HD/monocle3/Fib_onlyinEcE_enrichEcE_noHor_monocle.rds')

####Fib1 to Fib4###########
cds <- readRDS('HD/monocle3/Fib_onlyinEcE_enrichEcE_noHor_monocle.rds')
cds <- order_cells(cds)
branch_end_nodes = extract_closest_nodes(cds,col_cell_type = 'level3_ordered',cell_type_oi = 'Fib4_KRT8', min_n_cells = 10)
branch_root_nodes = extract_closest_nodes(cds, col_cell_type = 'level3_ordered',cell_type_oi = 'Fib1_PI16')
branch_cds <- extract_cell_trajectory(cds,
                                      root_node = branch_end_nodes,
                                      end_nodes = branch_root_nodes)
n_cells_pseudotime <- branch_cds %>% colData() %>% data.frame() %>% rstatix::freq_table(level3_ordered)
branch_cds <- branch_cds[, which(branch_cds@colData$level3_ordered %in% n_cells_pseudotime$level3_ordered[n_cells_pseudotime$prop >= 2])]
plot_cells(branch_cds,
               color_cells_by = "pseudotime",
               trajectory_graph_color = 'grey80',
               label_cell_groups=F, 
               label_leaves=F,
               label_branch_points=FALSE, 
               label_roots = F,
               graph_label_size=1.5, 
               cell_size = 0.7)

expr_mat <- colData(branch_cds) %>%
  data.frame() %>%
  tibble::add_column(pseudotime = pseudotime(branch_cds))
write.csv(expr_mat,'HD/monocle3/Fib_pi16tokrt8_monocle3_pseudotime.csv')


branch_cds.degs <- graph_test(branch_cds, neighbor_graph="principal_graph", cores=12)
branch_cds.degs<-branch_cds.degs %>%
  dplyr::filter(!is.na(p_value)) %>%
  dplyr::arrange(desc(morans_I)) %>%
  tibble::rownames_to_column(var = 'gene_name')
ids=annoGene(branch_cds.degs$gene_name,'SYMBOL','human')
protein_gene = ids[ids$biotypes=='protein_coding',]$SYMBOL
branch_cds.degs <- branch_cds.degs %>%
  filter(
    gene_short_name %in% protein_gene,
    !str_detect(gene_short_name, "RPL|RPS")
  )
velo_deg = read.csv('HD/Fib_EcE_pi16tofib4_df.csv',row.names = 1)

sce = sce[,colnames(branch_cds)]

sce = sce%>%NormalizeData()
branch_cds_cellnames <- colData(branch_cds)%>%data.frame()%>%
  tibble::add_column(pseudotime = pseudotime(branch_cds)) 

sce = AddMetaData(sce,branch_cds_cellnames)




expr_mat<- expr_extract(sce,branch_cds.degs$gene_short_name[1:1000],sort_by = 'pseudotime')
col_fun_heatmap <- colorRamp2(
  breaks = c(-4, 0, 4),  # 数值范围
  colors = c("#0571b0", "#f7f7f7", "#ca0020")  # coolwarm的HEX值
)
min(sce@meta.data$pseudotime)
col_fun_viridis <- colorRamp2(c(0, 11, 22), viridis(3, option = "plasma"))
anno_df <- sce@meta.data[colnames(expr_mat),c('pseudotime','level3_ordered')]
ha = HeatmapAnnotation(df = anno_df,
                       col = list(pseudotime = col_fun_viridis,
                                  level3_ordered = c('Fib1_PI16'='#bd7879',
                                                     'Fib2'='#f6b27b',
                                                     'Fib4_KRT8'='#dfb3e4'
                                  )
                       )
)
genes_label = c("CFD","PI16","SFRP2","CD34","IGFBP5","APOE","TIMP3","ACKR3","MGP","MFAP5","KRT8",
                'CXCL3','NFKBIA','IL1R1','SOD2','CXCL2','CDKN1A','NFKBIZ','ICAM1','TWIST1','RUNX2',
                'WNT4','KRT10','CXCL8','TGFB1','FN1','FAP','RUNX1',"GATA6","CDKN1C")
positions <- as.numeric(na.omit(match(genes_label,rownames(expr_mat))))
row = rowAnnotation(genes = anno_mark(at = positions, 
                                      labels = genes_label))

p1<- Heatmap(expr_mat,use_raster=T,
             cluster_rows = F,cluster_columns = F,show_row_names = F,show_column_names = F,
             top_annotation = ha,right_annotation = row,
             col = col_fun_heatmap,
)



pdf('HD/monocle3/EcE_Fib1_to_Fib4_heatmap.pdf')
p1
dev.off()

color_scheme = c('FAP'='#850000',
                 'TGFB1'='#ED1C24',
                 'IL1R1'='#EA906C',
                 'PI16'='#0000CD',
                 'APOE'='#78CFFF',
                 'SFRP2'='#0A9B75',
                 'KRT8'='#6CC4BC',
                 'CXCL8'='#0381F4',
                 'RUNX2'='#B07AA1',
                 'FN1'='#FF9DA7'
                 )

expr_mat <- colData(branch_cds) %>%
  data.frame() %>%
  tibble::add_column(pseudotime = pseudotime(branch_cds)) %>%
  dplyr::bind_cols(assay(branch_cds[names(color_scheme),], "lognorm") %>% t() %>% as.matrix() %>% as.data.frame()) %>%
  dplyr::mutate(pseudotime_binned = dplyr::ntile(pseudotime, n = round(max(pseudotime(branch_cds)))/0.1),
                pseudotime_binned_mean = (pseudotime_binned-1)*0.1+0.05) %>%
  tidyr::pivot_longer(names(color_scheme), names_to = "gene_name", values_to = "expr") 

# Extract order of cells in trajectory
cell_type_order = expr_mat %>%
  rstatix::freq_table(pseudotime_binned_mean, level3_ordered) %>%
  dplyr::group_by(level3_ordered) %>%
  dplyr::filter(max(n) == n) %>%
  dplyr::arrange(pseudotime_binned_mean) %>%
  dplyr::pull(level3_ordered) %>%
  unique()

p1<-expr_mat %>%
  dplyr::left_join(color_scheme %>% 
                     enframe(name = 'gene_name', value = "gene_color") %>%
                     dplyr::mutate(gene_color = factor(gene_color, levels = unname(color_scheme))),
                   by = 'gene_name') %>% 
  # Facet by max
  dplyr::group_by(gene_name) %>%
  dplyr::mutate(facet_nr = ifelse(max(expr) > 4, "first", "second")) %>%
  ggplot(aes(x = pseudotime_binned_mean, y = expr, color = gene_color, fill = gene_color)) +
  #geom_point(alpha = 0.5) +
  geom_smooth(method = "gam", formula = y ~ splines::ns(x, df=10)) +
  scale_x_continuous(expand = expansion(0,0)) +
  scale_y_continuous( n.breaks = 5) +
  scale_color_manual(values = unname(color_scheme), labels = names(color_scheme)) +
  scale_fill_manual(values = unname(color_scheme), labels = names(color_scheme)) +
  labs(x = "Pseudotime", y = "Log-norm epxression", color = "Gene name", fill = "Gene name") +
  facet_wrap(~ facet_nr, ncol = 1, scales = "free_y") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank(), strip.text = element_blank(),
        axis.ticks.x = element_blank(),
        panel.border = element_rect(fill = NA, color = "black", linewidth = 0.25))  +
  # Violin plot showing distribution of cell types along pseudotime
  expr_mat %>%
  dplyr::mutate(level_3_annot = factor(level3_ordered, levels = cell_type_order)) %>%
  ggplot(aes(x = pseudotime_binned_mean, y = level_3_annot)) +
  geom_violin(fill = "grey50") +
  scale_x_continuous(expand = expansion(0,0)) +
  #scale_y_discrete(labels = function(x) prettify_labels(x, 20)) +
  labs(x = "Pseudotime", y = "Cell type") +
  theme_classic(base_size = 12) +
  theme(axis.text.x.bottom = element_text(angle = 0, hjust = 0.5),
        panel.border = element_rect(fill = NA, color = "black", linewidth = 0.25)) +
  plot_layout(ncol = 1, heights = c(3,1))
ggsave('HD/monocle3/Fib1toFib4_markeralongPesudo.pdf', 
       p1,
       height = 100, width = 125, units = "mm", dpi = 300)

p2<-acts_pt%>%#filter(source%in%c('TGFb','p53','Hypoxia','VEGF'))%>%
  ggplot(aes(pseudotime,score))+geom_smooth(color='#dfaa69')+
  theme_cowplot()+
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())+
  facet_wrap(~source,scales = 'free')+
  labs(x='Pseudotime',y='');p2
ggsave('HD/figures/EcE_fib1tofib4_allprogeny_pseudotime.pdf',p2,width = 200,height = 200,units = 'mm')

p<-sce@meta.data%>%ggplot(aes(pseudotime,Fibroblast.activation.score1))+
  geom_smooth(color='#914f84')+theme_cowplot(font_size = 12)+
  labs(x='Pseudotime',y='Fibroblast activation');p

ggsave('HD/figures/EcE_fib1tofib4_Fibroblast activation_pseudotime.pdf',p,width = 80,height = 75,units = 'mm')

iron = readxl::read_excel('geneset/Supplementary table 4-20.xlsx',sheet = 3,skip = 1)
sce = AddModuleScore(sce,features = list(iron$`Iron accumulation`),name = 'iron')
p<-sce@meta.data%>%ggplot(aes(pseudotime,iron1))+
  geom_smooth(color='#914f84')+theme_cowplot(font_size = 12)+
  labs(x='Pseudotime',y='Fibroblast activation');p

#######
tfs = read.csv('HD/monocle3/Fib_EcE_pi16tokrt8_tfs_activities_alongtra.csv',row.names = 1)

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
    data = tfs_up%>%filter(rank%in%c(21:369)),
    aes(x = rank, y = corr),
    size = 1,
    color = "blue"
  ) +
  # 高亮特定红色点
  geom_point(
    data = tfs_up %>% filter(rank%in%c(1:30)),
    aes(x = rank, y = corr),
    color = "red",size=1
  ) +
  # 添加文本标签（使用 ggrepel 防重叠）
  geom_text_repel(
    data = tfs_up %>% filter(name %in% c('SMAD4','STAT6','TCF7L2','FOXD1','FOXC2','ZIC2')),
    aes(x = rank, y = corr, label = name),
    size = 3,
    max.overlaps = Inf,
    color = "black",
    direction = "y",            # 仅在垂直方向调整位置
    nudge_x =200,
    hjust = 0,# 初始向上偏移量（根据数据范围调整）
    xlim = c(NA, Inf),
  ) +
  labs(y='Correlation with pseudotime',
       x='Rank')+
  theme_cowplot(font_size = 12);p2
ggsave('HD/monocle3/tfs_up_alongwithTra.pdf', p2,
       height = 60, width = 60, units = "mm", dpi = 300)

p3<-ggplot() +
  # 绘制所有蓝色点
  geom_point(
    data = tfs_down%>%filter(rank%in%c(21:271)),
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
    data = tfs_down %>% filter(name %in% c('SMAD7',"STAT4","MYBL2","PAX6","HOXD13")),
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
  theme_cowplot(font_size = 12);p3
p2/p3
ggsave('HD/monocle3/EcE_pi16tokrt8_tfs_alongwithTra.pdf', p2/p3,
       height = 120, width = 75, units = "mm", dpi = 300)




#######Meso to Fib4############
branch_end_nodes = extract_closest_nodes(cds, cell_type_oi = 'Fib4_KRT8', min_n_cells = 10)
branch_root_nodes = extract_closest_nodes(cds, cell_type_oi = 'Mesothelial')
branch_cds <- extract_cell_trajectory(cds,
                                      root_node = branch_end_nodes,
                                      end_nodes = branch_root_nodes)

n_cells_pseudotime <- branch_cds %>% colData() %>% data.frame() %>% rstatix::freq_table(level3_ordered)
plot_cells(branch_cds,
           color_cells_by = "pseudotime",
           trajectory_graph_color = 'grey80',
           label_cell_groups=F, 
           label_leaves=F,
           label_branch_points=FALSE, 
           label_roots = F,
           graph_label_size=1.5, 
           cell_size = 0.7)
branch_cds@int_colData@listData$reducedDims@listData[["UMAP"]] <- as.matrix(branch_cds@int_colData@listData$reducedDims@listData[["UMAP"]])
branch_cds.degs <- graph_test(branch_cds, neighbor_graph="principal_graph", cores=8)

branch_cds.degs<-branch_cds.degs %>%
  dplyr::filter(!is.na(p_value)) %>%
  dplyr::arrange(desc(morans_I)) %>%
  tibble::rownames_to_column(var = 'gene_name')
write.csv(branch_cds.degs,'HD/monocle3/EcE_Fib_MesotoFib4_alongtra_DEGs.csv')

branch_cds_cellnames <- colData(branch_cds)%>%data.frame()%>%
  tibble::add_column(pseudotime = pseudotime(branch_cds)) 

write.csv(branch_cds_cellnames,'HD/monocle3/Fib_EcE_mesotoFib4_branch_metadata.csv')
sce = sce[,rownames(branch_cds_cellnames)]
sce = subset(sce,level3_ordered%in%c('Fib4_KRT8','Mesothelial'))

branch_cds <- branch_cds[,colnames(sce)]

color_scheme = c('FAP'='#850000',
                 'POSTN'='#ED1C24',
                 'DCN'='#EA906C',
                 'KRT8'='#0000CD',
                 'KRT7'='#78CFFF',
                 'KRT19'='#0A9B75',
                 #'KLF5'='#6CC4BC',
                 'UPK3B'='#6CC4BC',
                 'MSLN'='#0381F4')

expr_mat <- colData(branch_cds) %>%
  data.frame() %>%
  tibble::add_column(pseudotime = pseudotime(branch_cds)) %>%
  dplyr::bind_cols(assay(branch_cds[names(color_scheme),], "lognorm") %>% t() %>% as.matrix() %>% as.data.frame()) %>%
  dplyr::mutate(pseudotime_binned = dplyr::ntile(pseudotime, n = round(max(pseudotime(branch_cds)))/0.1),
                pseudotime_binned_mean = (pseudotime_binned-1)*0.1+0.05) %>%
  tidyr::pivot_longer(names(color_scheme), names_to = "gene_name", values_to = "expr") 


# Extract order of cells in trajectory
cell_type_order = expr_mat %>%
  rstatix::freq_table(pseudotime_binned_mean, level3_ordered) %>%
  dplyr::group_by(level3_ordered) %>%
  dplyr::filter(max(n) == n) %>%
  dplyr::arrange(pseudotime_binned_mean) %>%
  dplyr::pull(level3_ordered) %>%
  unique()

p1<-expr_mat %>%
  dplyr::left_join(color_scheme %>% 
                     enframe(name = 'gene_name', value = "gene_color") %>%
                     dplyr::mutate(gene_color = factor(gene_color, levels = unname(color_scheme))),
                   by = 'gene_name') %>% 
  # Facet by max
  dplyr::group_by(gene_name) %>%
  dplyr::mutate(facet_nr = ifelse(max(expr) > 5, "first", "second")) %>%
  ggplot(aes(x = pseudotime_binned_mean, y = expr, color = gene_color, fill = gene_color)) +
  #geom_point(alpha = 0.5) +
  geom_smooth(method = "gam", formula = y ~ splines::ns(x, df=10)) +
  scale_x_continuous(expand = expansion(0,0)) +
  scale_y_continuous( n.breaks = 5) +
  scale_color_manual(values = unname(color_scheme), labels = names(color_scheme)) +
  scale_fill_manual(values = unname(color_scheme), labels = names(color_scheme)) +
  labs(x = "Pseudotime", y = "Log-norm epxression", color = "Gene name", fill = "Gene name") +
  facet_wrap(~ facet_nr, ncol = 1, scales = "free_y") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank(), strip.text = element_blank(),
        axis.ticks.x = element_blank(),
        panel.border = element_rect(fill = NA, color = "black", linewidth = 0.25))  +
  # Violin plot showing distribution of cell types along pseudotime
  expr_mat %>%
  dplyr::mutate(level3_ordered = factor(level3_ordered, levels = cell_type_order)) %>%
  ggplot(aes(x = pseudotime_binned_mean, y = level3_ordered)) +
  geom_violin(fill = "grey50") +
  scale_x_continuous(expand = expansion(0,0)) +
  #scale_y_discrete(labels = function(x) prettify_labels(x, 20)) +
  labs(x = "Pseudotime", y = "Cell type") +
  theme_classic(base_size = 12) +
  theme(axis.text.x.bottom = element_text(angle = 0, hjust = 0.5),
        panel.border = element_rect(fill = NA, color = "black", linewidth = 0.25)) +
  plot_layout(ncol = 1, heights = c(3,1))

ggsave('HD/monocle3/MesotoFib4_markeralongPesudo.pdf', 
       p1,
       height = 100, width = 125, units = "mm", dpi = 300)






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



sce = sce[,rownames(branch_cds_cellnames)]
sce = subset(sce,level3_ordered%in%c('Fib4_KRT8','Mesothelial'))
sce = sce%>%NormalizeData()
sce = AddMetaData(sce,branch_cds_cellnames)


ids=annoGene(branch_cds.degs$gene_name,'SYMBOL','human')
protein_gene = ids[ids$biotypes=='protein_coding',]$SYMBOL
branch_cds.degs <- branch_cds.degs %>%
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

expr_mat<- expr_extract(sce,branch_cds.degs$gene_short_name[1:1000],sort_by = 'pseudotime')
col_fun_heatmap <- colorRamp2(
  breaks = c(-4, 0, 4),  # 数值范围
  colors = c("#0571b0", "#f7f7f7", "#ca0020")  # coolwarm的HEX值
)

col_fun_viridis <- colorRamp2(c(2, 13, 24), viridis(3, option = "plasma"))
anno_df <- sce@meta.data[colnames(expr_mat),c('pseudotime','level3_ordered')]
ha = HeatmapAnnotation(df = anno_df,
                       col = list(pseudotime = col_fun_viridis,
                                  level3_ordered = c('Mesothelial'='#d45e80',
                                                     'Fib4_KRT8'='#dfb3e4'
                                                     )
                       )
)
genes_label = c('COL3A1','COL14A1','ANXA3','MSLN','KRT19','COL1A1',
                'KLK11','KRT7','UPK3B','DCN','PAX8','CD9',
                'PLA2G2A','FAP','CD74','APOE','COL5A1','KRT8',
                'MMP2','WNT2B','POSTN','MME','IL18','IFITM1',
                'C7','FN1','CXCL6','CXCL1','TNFRSF11B','PAEP','SOX9')
positions <- as.numeric(na.omit(match(genes_label,rownames(expr_mat))))
row = rowAnnotation(genes = anno_mark(at = positions, 
                                      labels = genes_label))

p1<- Heatmap(expr_mat,use_raster=T,
             cluster_rows = F,cluster_columns = F,show_row_names = F,show_column_names = F,
             top_annotation = ha,right_annotation = row,
             col = col_fun_heatmap,
)



pdf('HD/monocle3/EcE_meso_to_Fib4_heatmap.pdf')
p1
dev.off()


###############################################
tfs = read.csv('HD/monocle3/Fib_EcE_tfs_activities_alongtra.csv',row.names = 1)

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
    data = tfs_up %>% filter(name %in% c('SMAD3','STAT6','SNAI2','SP7','HES1')),
    aes(x = rank, y = corr, label = name),
    size = 3,
    max.overlaps = Inf,
    color = "black",
    direction = "y",            # 仅在垂直方向调整位置
    nudge_x =200,
    hjust = 0,# 初始向上偏移量（根据数据范围调整）
    xlim = c(NA, Inf),
  ) +
  labs(y='Correlation with pseudotime',
       x='Rank')+
  theme_cowplot(font_size = 12);p2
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
    data = tfs_down %>% filter(name %in% c('SMAD7','CREB3','ZEB1','PPARG','KLF3')),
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
  theme_cowplot(font_size = 12);p3
p2/p3
ggsave('HD/monocle3/EcE_mesotokrt8_tfs_alongwithTra.pdf', p2/p3,
       height = 120, width = 75, units = "mm", dpi = 300)
########################################################################
sce <- schard::h5ad2seurat('HD/Fib_onlyinEcE_EcEenriched_noHor.h5ad')

tra <- read.csv('HD/monocle3/Fib_EcE_mesotoFib4_branch_metadata.csv',row.names = 1)

sce <- sce[,rownames(tra)]
sce <- sce %>%NormalizeData()

sce <- AddMetaData(sce,tra)


gene_list = c("BGN", "CALU", "COL4A1", "COL4A2", "COL5A2", "FBXO32", "FN1", "RAB31", "SERPINH1", "SPARC",
              "TPM4", "ANTXR1", "BMP1", "COL18A1", "COL1A1", "COL3A1", "COL5A1", "COL6A1", "COL6A3", "CTSB",
              "GAPDH", "ISG15", "KDELR2", "MYH9", "NREP", "P4HB", "PDLIM7", "PPIB", "PRSS23", "RCN3",
              "SPON2", "THY1", "TIMP1", "ACTB", "ACTN1", "AEBP1", "C4orf48", "CALR", "CERCAM", "CFL1",
              "COL12A1", "COL1A2", "COL6A2", "FKBP10", "HLA-A", "HLA-B", "HLA-C", "IFI6", "IFITM3", "IGFBP4",
              "IL32", "ITGB5", "MIF", "MMP14", "OSTC", "PCOLCE", "PDGFRB", "PKM", "PLXDC1", "PXDN",
              "S100A11", "SULF1", "TGFBI", "THBS2", "TMSB10", "UACA")
sce <- AddModuleScore(sce,features = list(gene_list),name = 'Fibroblast activation score')

gene_list = c(
  "CXCL6", "CSF3", "CXCL8", "CD82", "ATP2A2", "ADM", "PVR", "ICAM1", "BEST1", "RGS1",
  "NAMPT", "PDE4B", "BDKRB1", "TIMP1", "PTGIR", "IL4R", "RIPK2", "SPHK1", "RHOG", "PLAUR",
  "OSMR", "F3", "EREG", "MMP14", "SELENOS", "IL1B", "IRF7", "LCP2", "ITGA5", "RAF1",
  "CHST2", "PTGER2", "HIF1A", "HRH1", "CCL7", "PDPN", "LDLR", "CD55", "ABCA1", "GCH1",
  "TNFSF15", "CCL20", "SLC31A1", "PCDH7", "ADRM1", "NMI", "INHBA", "ATP2B1", "DCBLD2",
  "BST2", "NFKBIA", "CXCL10", "PTPRE", "IL6", "KLF6", "IL7R")
sce <- AddModuleScore(sce,features = list(gene_list),name = 'Inflammatory response score')

p<-sce@meta.data%>%ggplot(aes(pseudotime,Fibroblast.activation.score1))+
  geom_smooth(color='#914f84')+theme_cowplot(font_size = 12)+
  labs(x='Pseudotime',y='Fibroblast activation');p

net <- decoupleR::get_progeny(organism = 'human', top = 500)
net


acts <- decoupleR::run_mlm(mat = as.matrix(sce@assays$RNA@data), 
                           net = net, 
                           .source = 'source', 
                           .target = 'target',
                           .mor = 'weight', 
                           minsize = 5)
pt <- sce@meta.data[,c("pseudotime","leiden_R")]
pt$barcodes = rownames(pt)

colnames(acts)[3] <- 'barcodes'
acts_pt <- merge(acts,pt,by='barcodes')

library(msigdbr)
library(ggpubr)

m_df = msigdbr(species = "Homo sapiens",category = 'H')
table(m_df$gs_name)
gly_gene <- m_df%>%filter(gs_name=='HALLMARK_GLYCOLYSIS')%>%pull(human_gene_symbol)
emt_geme <- m_df%>%filter(gs_name=='HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION')%>%pull(human_gene_symbol)
sce <- AddModuleScore(sce,features = list(gly_gene),name = 'hallmark glycolysis score')
sce <- AddModuleScore(sce,features = list(emt_geme),name = 'hallmark emt score')

p4<-sce@meta.data%>%ggplot(aes(pseudotime,hallmark.glycolysis.score1))+
  geom_smooth(color='#914f84')+theme_cowplot(font_size = 12)+
  labs(x='Pseudotime',y='Glycolysis')
p5<-sce@meta.data%>%ggplot(aes(pseudotime,hallmark.emt.score1))+
  geom_smooth(color='#914f84')+theme_cowplot(font_size = 12)+
  labs(x='Pseudotime',y='EMT')
p4|p5
ggsave('HD/figures/EcE_EMT_Gly_pseudotime.pdf',p4|p5,width = 120,height = 60,units = 'mm')

p<-sce@meta.data%>%ggplot(aes(hallmark.glycolysis.score1,hallmark.emt.score1))+
  geom_smooth(color='#d6502b')+theme_cowplot(font_size = 12)+
  labs(x='Glycolysis',y='EMT')+
  stat_cor()
ggsave('HD/figures/EcE_EMT_Gly_cor_pseudotime.pdf',p,width = 80,height = 75,units = 'mm')


VlnPlot(sce,features = c('HK1','HK2','PFKM','PFKP','PFKFB3','PKM'),group.by = 'level3_ordered',stack = T)

p2<-acts_pt%>%#filter(source%in%c('TGFb','WNT','Estrogen','VEGF'))%>%
  ggplot(aes(pseudotime,score))+geom_smooth(color='#dfaa69')+
  theme_cowplot()+
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())+
  facet_wrap(~source,scales = 'free')+
  labs(x='Pseudotime',y='');p2
ggsave('HD/figures/EcE_all_progeny_pseudotime.pdf',p2,width = 200,height = 200,units = 'mm')

cds <- readRDS('HD/monocle3/Fib_onlyinEcE_enrichEcE_noHor_monocle.rds')
p3<- plot_cells(cds,
           color_cells_by = "pseudotime",
           trajectory_graph_color = 'grey80',
           label_cell_groups=F, 
           label_leaves=F,
           label_branch_points=FALSE, 
           label_roots = F,
           graph_label_size=1.5, 
           cell_size = 0.7)
p3 <- ggrastr::rasterise(p3,layer='Point',dpi=300)
ggsave('HD/monocle3/EcE_monocle_traUmap.pdf',p3,width = 120,height = 90,units = 'mm')
