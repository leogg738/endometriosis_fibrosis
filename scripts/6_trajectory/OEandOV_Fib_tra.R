library(tidyverse)
library(monocle3)
library(SingleCellExperiment)
library(Seurat)
library(patchwork)

sce <- schard::h5ad2seurat('HD/EM_fib&Meso_withHor.h5ad')
colnames(sce@meta.data)
table(sce@meta.data$level3_ordered)

sce <- sce%>%
  subset(level3_ordered%in%c('Fib5_PEG3','Fib6_Myo-like','Fib7_CDKN1A','Fib8','Fib9_HOPX'))%>%
  subset(Lesion_type_corrected=='OE')%>%
  subset(Hormonal_treatment=='Not_applicable')

sce <- NormalizeData(sce)
sce <- AddModuleScore(sce,features = list('ARX','GATA4','LHX9'),name = 'start_score')
VlnPlot(sce,features = 'start_score1',group.by = 'level3_ordered')

sce <-FindNeighbors(sce,reduction = 'Xscvi_',dims = 1:20)
sce <-RunUMAP(sce,min.dist = 0.4,dims = 1:20,reduction = 'Xscvi_')

DimPlot(sce,group.by = 'level3_ordered',reduction = 'umap')
FeaturePlot(sce,features = 'start_score1',reduction = 'umap')|FeaturePlot(sce,features = 'CDKN1A',reduction = 'umap')
#DimPlot(sce,group.by = 'level3_reanno')

#sce_SCE <- as.SingleCellExperiment(sce)
#构建cds对象
#expr <- as(as.matrix(sce@assays$RNA@counts),'sparseMatrix')
gene_annotation <-data.frame(row.names = rownames(sce),
                             gene_short_name = rownames(sce))

cds <- new_cell_data_set(as(as.matrix(sce@assays$RNA@counts),'sparseMatrix'),
                         cell_metadata = sce@meta.data,
                         gene_metadata = gene_annotation)

# Add precomputed UMAP (from scANVI manifold) as reducedDim to skip pre-processing

reducedDim(cds,'UMAP') <- FetchData(sce,vars = c('UMAP_1','UMAP_2'))
reducedDim(cds,'PCA') <- FetchData(sce,vars = c('Xscvi_1','Xscvi_2'))

plot_cells(cds, color_cells_by = "level3_ordered", alpha = 0.5)

#counts(cds) <- counts(sce_SCE) %>% `colnames<-`(colnames(sce_SCE))
assay(cds, "lognorm") <- sce@assays$RNA@data



cds <- cluster_cells(cds, cluster_method = "louvain", k = 15)

plot_cells(cds, color_cells_by = "cluster", show_trajectory_graph = F)

cds_clusterComp <- colData(cds) %>%
  data.frame() %>%
  tibble::add_column(cluster_id = unname(cds@clusters$UMAP$clusters)) %>%
  rstatix::freq_table(cluster_id, level3_ordered)


cds <- learn_graph(cds,learn_graph_control = list(nn.cores = 7, nn.k = 15))

#cds_1 <- cds

#cds_default <- cds

cds = cds_default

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
           cell_size = 0.7)
p2

pd <- pseudotime(cds, reduction_method = 'UMAP')
pd <- as.data.frame(pd)
write.csv(pd,'HD/Fib_OEenriched_nohor_monocle3_pd.csv')
saveRDS(cds,'HD/monocle3/Fib_onlyinOE_enrichOE_noHor_monocle.rds')



cds_metadata <- colData(cds) %>%
  data.frame() %>%
  tibble::add_column(cluster_id = unname(cds@clusters$UMAP$clusters))

cds_metadata$pseudotime <- pd$pd

mean_pd <- cds_metadata%>%group_by(cluster_id)%>%summarise(mean_pd = mean(pseudotime,na.rm=T))

# Extract trajectory
#branch_end_nodes = extract_closest_nodes(cds, level3_ordered = 'Fib9_HOPX', min_n_cells = 10)
#branch_root_nodes = extract_closest_nodes(cds, level3_ordered = 'Fib5_PEG3')
#branch_cds <- extract_cell_trajectory(cds,
#                                      root_node = branch_end_nodes,
#                                      end_nodes = branch_root_nodes)

#################################################
cds_to_hopx <- choose_graph_segments(cds)

n_cells_pseudotime <- cds_to_hopx %>% colData() %>% data.frame() %>% 
  rstatix::freq_table(level3_ordered)
cds_to_hopx <- cds_to_hopx[, which(cds_to_hopx$level3_ordered %in% 
                                   n_cells_pseudotime$level3_ordered[n_cells_pseudotime$prop >= 10])]

subcds = cds[,colnames(cds_to_hopx)]


color_scheme = c('FAP'='#850000',
                 'RUNX2'='#ED1C24',
                 'HOPX'='#EA906C',
                 'COL10A1'='#cbae90',
                 'ARX'='#0000CD',
                 'GATA4'='#78CFFF',
                 'LHX9'='#0A9B75'
                 #'KLF5'='#6CC4BC'
                 #
                 )
color_scheme = c('MYH11'='#850000',
                 'ACTG2'='#ED1C24',
                 'HOPX'='#EA906C',
                 'COL10A1'='#cbae90',
                 'ARX'='#0000CD',
                 'GATA4'='#78CFFF',
                 'LHX9'='#0A9B75'
                 #'KLF5'='#6CC4BC'
                 #
)

color_scheme1 = c('FAP'='#850000',
                 'RUNX2'='#ED1C24',
                 'HOPX'='#EA906C',
                 'COL10A1'='#cbae90')
color_scheme2 = c('ARX'='#0000CD',
                 'GATA4'='#78CFFF',
                 'LHX9'='#0A9B75')


expr_mat <- colData(subcds) %>%
  data.frame() %>%
  tibble::add_column(pseudotime = pseudotime(subcds)) %>%
  dplyr::bind_cols(assay(subcds[names(color_scheme),], "lognorm") %>% t() %>% as.matrix() %>% as.data.frame()) %>%
  dplyr::mutate(pseudotime_binned = dplyr::ntile(pseudotime, n = round(max(pseudotime(subcds)))/0.1),
                pseudotime_binned_mean = (pseudotime_binned-1)*0.1+0.05) %>%
  tidyr::pivot_longer(names(color_scheme), names_to = "gene_name", values_to = "expr") 

expr_mat1 <- colData(subcds) %>%
  data.frame() %>%
  tibble::add_column(pseudotime = pseudotime(subcds)) %>%
  dplyr::bind_cols(assay(subcds[names(color_scheme1),], "lognorm") %>% t() %>% as.matrix() %>% as.data.frame()) %>%
  dplyr::mutate(pseudotime_binned = dplyr::ntile(pseudotime, n = round(max(pseudotime(subcds)))/0.1),
                pseudotime_binned_mean = (pseudotime_binned-1)*0.1+0.05) %>%
  tidyr::pivot_longer(names(color_scheme1), names_to = "gene_name", values_to = "expr") 

expr_mat2 <- colData(subcds) %>%
  data.frame() %>%
  tibble::add_column(pseudotime = pseudotime(subcds)) %>%
  dplyr::bind_cols(assay(subcds[names(color_scheme2),], "lognorm") %>% t() %>% as.matrix() %>% as.data.frame()) %>%
  dplyr::mutate(pseudotime_binned = dplyr::ntile(pseudotime, n = round(max(pseudotime(subcds)))/0.1),
                pseudotime_binned_mean = (pseudotime_binned-1)*0.1+0.05) %>%
  tidyr::pivot_longer(names(color_scheme2), names_to = "gene_name", values_to = "expr") 


expr_mat %>%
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
        panel.border = element_rect(fill = NA, color = "black", linewidth = 0.25))



# Extract order of cells in trajectory
cell_type_order = expr_mat %>%
  rstatix::freq_table(pseudotime_binned_mean, level3_ordered) %>%
  dplyr::group_by(level3_ordered) %>%
  dplyr::filter(max(n) == n) %>%
  dplyr::arrange(pseudotime_binned_mean) %>%
  dplyr::pull(level3_ordered) %>%
  unique()

expr_mat %>%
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
        panel.border = element_rect(fill = NA, color = "black", linewidth = 0.25)) +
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

p1<-expr_mat1 %>%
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
  scale_color_manual(values = unname(color_scheme1), labels = names(color_scheme1)) +
  scale_fill_manual(values = unname(color_scheme1), labels = names(color_scheme1)) +
  labs(x = "Pseudotime", y = "Log-norm epxression", color = "Gene name", fill = "Gene name") +
  facet_wrap(~ facet_nr, ncol = 1, scales = "free_y") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank(), strip.text = element_blank(),
        axis.ticks.x = element_blank(),
        panel.border = element_rect(fill = NA, color = "black", linewidth = 0.25)) +
  expr_mat2 %>%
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
  scale_color_manual(values = unname(color_scheme2), labels = names(color_scheme2)) +
  scale_fill_manual(values = unname(color_scheme2), labels = names(color_scheme2)) +
  labs(x = "Pseudotime", y = "Log-norm epxression", color = "Gene name", fill = "Gene name") +
  facet_wrap(~ facet_nr, ncol = 1, scales = "free_y") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank(), strip.text = element_blank(),
        axis.ticks.x = element_blank(),
        panel.border = element_rect(fill = NA, color = "black", linewidth = 0.25)) +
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
  plot_layout(ncol = 1, heights = c(2,2,1))
ggsave('HD/monocle3/peg3toHopx_markeralongPesudo.pdf', 
       p1,
       height = 100, width = 125, units = "mm", dpi = 300)

# Determine genes which are differentially expressed along the trahjectory
reducedDim(cds_to_hopx,'UMAP') <- FetchData(sce[,colnames(cds_to_hopx)],vars = c('UMAP_1','UMAP_2'))
reducedDim(cds_to_hopx,'PCA') <- FetchData(sce[,colnames(cds_to_hopx)],vars = c('Xscvi_1','Xscvi_2'))
plot_cells(cds_to_hopx, color_cells_by = "level3_ordered", alpha = 0.5)

#counts(cds) <- counts(sce_SCE) %>% `colnames<-`(colnames(sce_SCE))
assay(cds_to_hopx, "lognorm") <- sce[,colnames(cds_to_hopx)]@assays$RNA@data

cds_to_hopx <- cluster_cells(cds_to_hopx, cluster_method = "louvain", k = 15)
cds_to_hopx <- learn_graph(cds_to_hopx,learn_graph_control = list(nn.cores = 7, nn.k = 15))
cds_to_hopx@int_colData@listData$reducedDims@listData[["UMAP"]] <- as.matrix(cds_to_hopx@int_colData@listData$reducedDims@listData[["UMAP"]])
cds_to_hopx.degs <- graph_test(cds_to_hopx, neighbor_graph="principal_graph", cores=5)

cds_to_hopx.degs<-cds_to_hopx.degs %>%
  dplyr::filter(!is.na(p_value)) %>%
  dplyr::arrange(desc(morans_I)) %>%
  tibble::rownames_to_column(var = 'gene_name')
cds_to_hopx_cellnames <- colData(cds)%>%data.frame()%>%
  tibble::add_column(pseudotime = pseudotime(cds)) %>%
  dplyr::mutate(pseudotime_binned = dplyr::ntile(pseudotime, n = round(max(pseudotime(cds)))/0.1),
                pseudotime_binned_mean = (pseudotime_binned-1)*0.1+0.05)%>%
  .[colnames(cds_to_hopx),]
write.csv(cds_to_hopx_cellnames,'HD/monocle3/Fib_monocletoHopx_cellnames.csv')
write.csv(cds_to_hopx.degs,'HD/monocle3/Fib_monocletoHopx_degsAlongTrajectory.csv')
# Save INFLARE cds
saveRDS(cds_to_hopx,'HD/monocle3/Fib_onlyinOE_enrichOE_noHor_monocletoHOPX.rds')



###########################
cds_to_cdkn1a <- choose_graph_segments(cds)

n_cells_pseudotime <- cds_to_cdkn1a %>% colData() %>% data.frame() %>% 
  rstatix::freq_table(level3_ordered)
cds_to_cdkn1a <- cds_to_cdkn1a[, which(cds_to_cdkn1a$level3_ordered %in% 
                                     n_cells_pseudotime$level3_ordered[n_cells_pseudotime$prop >= 2])]

subcds = cds[,colnames(cds_to_cdkn1a)]

expr_mat <- colData(subcds) %>%
  data.frame() %>%
  tibble::add_column(pseudotime = pseudotime(subcds))%>%
  dplyr::mutate(pseudotime_binned = dplyr::ntile(pseudotime, n = round(max(pseudotime(subcds)))/0.1),
                pseudotime_binned_mean = (pseudotime_binned-1)*0.1+0.05)

# Extract order of cells in trajectory
cell_type_order = expr_mat %>%
  rstatix::freq_table(pseudotime_binned_mean, level3_ordered) %>%
  dplyr::group_by(level3_ordered) %>%
  dplyr::filter(max(n) == n) %>%
  dplyr::arrange(pseudotime_binned_mean) %>%
  dplyr::pull(level3_ordered) %>%
  unique()

p2<-expr_mat %>%
  dplyr::mutate(level_3_annot = factor(level3_ordered, levels = cell_type_order)) %>%
  ggplot(aes(x = pseudotime_binned_mean, y = level_3_annot)) +
  geom_violin(fill = "grey50") +
  scale_x_continuous(expand = expansion(0,0)) +
  #scale_y_discrete(labels = function(x) prettify_labels(x, 20)) +
  labs(x = "Pseudotime", y = "Cell type") +
  theme_classic(base_size = 12) +
  theme(axis.text.x.bottom = element_text(angle = 0, hjust = 0.5),
        panel.border = element_rect(fill = NA, color = "black", linewidth = 0.25))
ggsave('HD/monocle3/peg3tocdkn1a_alongPesudo.pdf', 
       p2,
       height = 30, width = 100, units = "mm", dpi = 300) 
####################
DimPlot(sce,group.by = 'level3_ordered',reduction = 'umap')

cds_to_myo <- choose_graph_segments(cds)

n_cells_pseudotime <- cds_to_myo %>% colData() %>% data.frame() %>% 
  rstatix::freq_table(level3_ordered)
cds_to_myo <- cds_to_myo[, which(cds_to_myo$level3_ordered %in% 
                                         n_cells_pseudotime$level3_ordered[n_cells_pseudotime$prop >= 2])]

subcds = cds[,colnames(cds_to_myo)]

expr_mat <- colData(subcds) %>%
  data.frame() %>%
  tibble::add_column(pseudotime = pseudotime(subcds))%>%
  dplyr::mutate(pseudotime_binned = dplyr::ntile(pseudotime, n = round(max(pseudotime(subcds)))/0.1),
                pseudotime_binned_mean = (pseudotime_binned-1)*0.1+0.05)

# Extract order of cells in trajectory
cell_type_order = expr_mat %>%
  rstatix::freq_table(pseudotime_binned_mean, level3_ordered) %>%
  dplyr::group_by(level3_ordered) %>%
  dplyr::filter(max(n) == n) %>%
  dplyr::arrange(pseudotime_binned_mean) %>%
  dplyr::pull(level3_ordered) %>%
  unique()

p2<-expr_mat %>%
  dplyr::mutate(level_3_annot = factor(level3_ordered, levels = cell_type_order)) %>%
  ggplot(aes(x = pseudotime_binned_mean, y = level_3_annot)) +
  geom_violin(fill = "grey50") +
  scale_x_continuous(expand = expansion(0,0)) +
  #scale_y_discrete(labels = function(x) prettify_labels(x, 20)) +
  labs(x = "Pseudotime", y = "Cell type") +
  theme_classic(base_size = 12) +
  theme(axis.text.x.bottom = element_text(angle = 0, hjust = 0.5),
        panel.border = element_rect(fill = NA, color = "black", linewidth = 0.25))
p2
ggsave('HD/monocle3/peg3tomyo_alongPesudo.pdf', 
       p2,
       height = 35, width = 100, units = "mm", dpi = 300) 


########################################################################################################
library(cowplot)
library(ggplot2)
sce <- schard::h5ad2seurat('HD/monocle3/Fib_onlyinOE_OEenriched_noHor.h5ad')


tra <- read.csv('HD/monocle3/Fib_monocletoHopx_cellnames.csv',row.names = 1)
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
  labs(x='Pseudotime',y='Fibroblast activation')

ggsave('HD/figures/OE_Fibroblast activation_pseudotime.pdf',p,width = 80,height = 75,units = 'mm')

sce@meta.data%>%ggplot(aes(pseudotime,Inflammatory.response.score1))+
  geom_smooth()+theme_cowplot()


library(decoupleR)
net <- decoupleR::get_progeny(organism = 'human', top = 500)
net

mat <- as.matrix(sce@assays$RNA@data)
acts <- decoupleR::run_mlm(mat = mat, 
                           net = net, 
                           .source = 'source', 
                           .target = 'target',
                           .mor = 'weight', 
                           minsize = 5)
pt <- sce@meta.data[,c("pseudotime","pseudotime_binned_mean")]
pt$barcodes = rownames(pt)

colnames(acts)[3] <- 'barcodes'
acts_pt <- merge(acts,pt,by='barcodes')

p2<-acts_pt%>%#filter(source%in%c('TGFb','VEGF','WNT','Estrogen'))%>%
  ggplot(aes(pseudotime_binned_mean,score))+geom_smooth(color='#dfaa69')+
  theme_cowplot()+
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())+
  facet_wrap(~source,scales = 'free_y')+
  labs(x='Pseudotime',y='');p2
ggsave('HD/figures/OE_allprogeny_pseudotime.pdf',p2,width = 200,height = 200,units = 'mm')
