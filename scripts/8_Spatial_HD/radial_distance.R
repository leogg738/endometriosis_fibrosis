library(semla)
library(tibble)
library(dplyr)
library(data.table)
#library(TabulaMurisSenisData)
library(SingleCellExperiment)
library(Seurat)
library(purrr)
library(patchwork)
library(ggplot2)
library(RcppML)
library(tidyr)
source('HD/sample/custom_functions.R')
source('HD/sample/custom_colors.R')


process_sample <- function(sample_dir,sample_id) {
  st.dir <- file.path(sample_dir)
  res <- "008um"  # 直接定义所需分辨率
  
  # 获取分辨率目录
  res.dir <- list.dirs(st.dir, recursive = FALSE) |> 
    stringr::str_subset(pattern = res)
  
  # 构建统一路径获取函数
  get_paths <- function(pattern) {
    list.files(res.dir, 
               recursive = TRUE, 
               full.names = TRUE, 
               pattern = pattern) |> 
      stringr::str_subset(res)
  }
  
  # 创建infoTable
  infoTable <- data.frame(
    samples = get_paths("^filtered_feature.+.h5$"),
    spotfiles = get_paths("parquet$|positions.csv$"),
    imgs = get_paths("hires"),
    json = list.files(st.dir,
                      recursive = TRUE,
                      full.names = TRUE, 
                      pattern = "^scalefactors") |> 
      stringr::str_subset(res),
    resolution = res,
    sample_ID = sample_id
  )
  
  # 读取并处理数据
  se <- semla::ReadVisiumData(infoTable)
  semla::SubsetSTData(se, expression = resolution == "008um")
}

spa <- process_sample(sample_dir = 'HD/sample/OE1/binned_outputs/','OE1')
rownames(spa@meta.data)[1:5]

meta = read.csv(gzfile('HD/sample/all_008um_meta.csv.gz'),row.names = 1)
meta_oe <- meta%>%filter(sampleID_x=='OE1')
rownames(meta_oe) <- gsub('_OE1','',rownames(meta_oe))

spa <- SubsetSTData(spa,spots = rownames(meta_oe))
spa <- AddMetaData(spa,meta_oe)

roi = read.csv('HD/sample/loupe/OE1_ROI.csv',row.names = 1)
table(roi$ROI)
spa <- AddMetaData(spa,roi)
#################
spa_smm <- SubsetSTData(spa,expression = ROI=='OE_minor')
MapLabels(spa_smm , column_name = "niche_ordered", ncol = 1) &
  theme(legend.position = "right")
spa_smm <- DisconnectRegions(spa_smm, column_name = "niche_ordered", 
                             selected_groups = "EnS Invasive Niche")
table(spa_smm@meta.data$`EnS Invasive Niche_split`)
colnames(spa_smm@meta.data)[86] <- 'EnS_Invasive_Niche_split'
MapLabels(spa_smm, column_name = "EnS_Invasive_Niche_split", 
          #override_plot_dims = TRUE, 
          #image_use = "raw", 
          drop_na = TRUE, pt_size = 0.5) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right") &
  guides(fill = guide_legend(override.aes = list(size = 3), ncol = 2))
spa_smm <- RadialDistance(spa_smm, column_name = "niche_ordered", selected_groups = "EnS Invasive Niche")

spa_smm$r_dist_nor <- sign(spa_smm$`r_dist_EnS Invasive Niche`)*sqrt(abs(spa_smm$`r_dist_EnS Invasive Niche`))
p1<-MapFeatures(spa_smm, features = "r_dist_nor", 
            center_zero = TRUE, 
            pt_size = 0.5, 
            colors = RColorBrewer::brewer.pal(n = 11, name = "RdBu") |> rev(),
            #override_plot_dims = TRUE,image_use = 'raw'
            );p1
p1 <- ggrastr::rasterise(p1,layer='Point',dpi=600)
ggsave('HD/sample/plot/OE_minor_EnS_distance.pdf',p1,height = 200,width = 150,units = 'mm')


library(ggplot2)
library(scales)

# 定义颜色向量
neg_colors <- c("#053061", "#2166AC", "#4393C3", "#92C5DE", "#D1E5F0", "#F7F7F7")
pos_colors <- c("#F7F7F7", "#FDDBC7", "#F4A582", "#D6604D", "#B2182B", "#67001F")
all_colors <- c(neg_colors, pos_colors[-1])  # 避免中间的白色重复

# 创建自定义的数值断点
value_breaks <- c(-250, -175, -100, -50, -20, 0, 50, 300, 800, 1400, 2000)

# 创建归一化的颜色位置 (0到1之间)
color_values <- rescale(value_breaks, to = c(0, 1))

# 创建图例
p_legend<-ggplot() +
  geom_point(aes(x = 0, y = 0, color = 0), size = 0) +  # 创建一个空点
  scale_color_gradientn(
    name = "Value",
    colours = all_colors,
    values = color_values,
    limits = c(-250, 2000),
    breaks = c(-250, -100, 0, 500, 1000, 1500, 2000),
    guide = guide_colourbar(
      barwidth = 20,
      barheight = 1,
      direction = "horizontal",
      title.position = "top"
    )
  ) +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 10)
  )
ggsave('HD/sample/plot/OE_distance_value_legend.pdf',p_legend,width = 50,height = 20,units = 'mm')

####

#cell_colnames <- colnames(spa_smm@meta.data)[24:48]
cell_data <-spa_smm[[]][, c("r_dist_EnS Invasive Niche", cell_colnames)]

cell_cor <- setNames(lapply(cell_colnames, function(g){
  cor_res <- cor.test(x = cell_data[["r_dist_EnS Invasive Niche"]], y = cell_data[[g]])
  cor_res <- cbind(cor_res$estimate, cor_res$p.value)
  colnames(cor_res) <- c("cor", "pval")
  rownames(cor_res) <- g
  return(cor_res)
}), nm = cell_colnames)

cell_cor_df <- do.call("rbind", cell_cor) %>% 
  as.data.frame() %>% 
  rownames_to_column(var = "cell_type") %>% 
  as_tibble() %>%
  arrange(-cor)


cell_cor_df$pval_FDR <- p.adjust(cell_cor_df$pval, method = "BH")
cell_cor_df$sign_005 <- ifelse(cell_cor_df$pval < 0.05, TRUE, FALSE)
cell_cor_df$sign_001 <- ifelse(cell_cor_df$pval < 0.01, TRUE, FALSE)
cell_cor_df$sign_padj_005 <- ifelse(cell_cor_df$pval_FDR < 0.05, TRUE, FALSE)
cell_cor_df$sign_padj_001 <- ifelse(cell_cor_df$pval_FDR < 0.01, TRUE, FALSE)

nrow(cell_cor_df)
sum(cell_cor_df$sign_padj_005)
sum(cell_cor_df$sign_padj_001)






# Plot all cell types
dist_cutoff_plot <- 1000
cell_selected <- cell_cor_df$cell_type%>% unique()
cell_selected <- c('Fib9_HOPX','Fib8','EC','EnS','Epithelial','B','Macrophage','Monocyte','Plasma','Fib5_PEG3','T')


plot_df_minor <- spa_smm[[]] %>% 
  filter(`r_dist_EnS Invasive Niche` < dist_cutoff_plot) %>% 
  pivot_longer(all_of(cell_selected), 
               names_to = "cell_type", values_to = "density") %>% 
  mutate_at(.vars="cell_type", ~ factor(., levels = cell_selected))
#plot_df$cell_type <- gsub("c2l_", "", plot_df$cell_type)

p_cell_all_minor <- ggplot(plot_df_minor, aes(x=`r_dist_EnS Invasive Niche`, y=density)) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), 
              linewidth=0.8, fill="grey70", color="#830051") + # color="#830051"
  geom_vline(aes(xintercept = 0, color = "border"), 
             linetype = "dashed", linewidth=0.5, color="black") +
  facet_wrap(~cell_type, scales = "free_y", ncol = 4, strip.position = "top") +
  scale_color_manual(values = c("#830051", col_scale_spec)) +
  labs(x="Distance (µm) from F14hiC0", y="Cell type density") +
  theme_classic() +
  theme(strip.text.y.right = element_text(angle=0, hjust=0), 
        strip.background = element_rect(color = NA), 
        legend.position = "none",
        # axis.text.x = element_text(angle=45, vjust = 1, hjust=1), 
        panel.grid.major.x = element_line(linewidth=0.5, color="grey90")
  );p_cell_all_minor




################
spa_big <- SubsetSTData(spa,expression = ROI=='OE_major')

roi2 <- read.csv('HD/sample/loupe/ROI2.csv',row.names = 1)
spa_big <- AddMetaData(spa_big,roi2)
spa_big <- SubsetSTData(spa,expression = ROI2=='remajor')

MapLabels(spa_big, column_name = "niche_ordered", ncol = 1) &
  theme(legend.position = "right")


########distance######
spa_big <- DisconnectRegions(spa_big, column_name = "niche_ordered", selected_groups = "EnS Invasive Niche")
table(spa_big@meta.data$`EnS Invasive Niche_split`)
colnames(spa_big@meta.data)[86] <- 'EnS_Invasive_Niche_split'

AnglePlot(spa_big, column_name = "EnS_Invasive_Niche_split", selected_group = "S1_region1", pt_size = 0.5,
          crop_area = c(0.2, 0.3, 1, 1),
          #image_use = "raw", 
          radius = 0.3, drop_na = TRUE)

spa_big <- RadialDistance(spa_big, column_name = "EnS_Invasive_Niche_split", selected_groups = "S1_region1")
max(spa_big@meta.data$r_dist_S1_region1)
spa_big@meta.data$r_dist_nor <-(spa_big@meta.data$r_dist_S1_region1)*0.6
OE1_dist <- spa_big@meta.data[,c('r_dist_nor','r_dist_S1_region1')]
OE1_dist$source <- 'major'
colnames(OE1_dist) <- c('nor','raw','source')

OE2_dist <- spa_smm@meta.data[,c('r_dist_nor',"r_dist_EnS Invasive Niche")]
OE2_dist$source <- 'minor'
colnames(OE2_dist) <- c('nor','raw','source')

OE_dist <- rbind(OE1_dist,OE2_dist)
write.csv(OE1_dist,'HD/sample/OE1_dist_formEnS.csv')


spa_big <- LoadImages(spa_big)

MapFeatures(spa_big, features = "r_dist_nor", center_zero = TRUE, pt_size = 0.5, 
            colors = RColorBrewer::brewer.pal(n = 11, name = "RdBu") |> rev(),
            override_plot_dims = TRUE,image_use = 'raw')
ggplot(spa_big@meta.data,aes(r_dist_S1_region1))+geom_histogram()

spa_big$r_dist_nor <- sign(spa_big$r_dist_S1_region1)*sqrt(abs(spa_big$r_dist_S1_region1))
p2<-MapFeatures(spa_big, features = "r_dist_nor", 
                center_zero = TRUE, 
                pt_size = 0.5, 
                colors = RColorBrewer::brewer.pal(n = 11, name = "RdBu") |> rev(),
                #override_plot_dims = TRUE,image_use = 'raw'
);p2
p2 <- ggrastr::rasterise(p2,layer='Point',dpi=600)
ggsave('HD/sample/plot/OE_major_EnS_distance.pdf',p2,height = 200,width = 150,units = 'mm')


###celltype_cor####
cell_colnames <- colnames(spa_big@meta.data)[24:48]
cell_data <-spa_big[[]][, c("r_dist_nor", cell_colnames)]

cell_cor <- setNames(lapply(cell_colnames, function(g){
  cor_res <- cor.test(x = cell_data[["r_dist_nor"]], y = cell_data[[g]])
  cor_res <- cbind(cor_res$estimate, cor_res$p.value)
  colnames(cor_res) <- c("cor", "pval")
  rownames(cor_res) <- g
  return(cor_res)
}), nm = cell_colnames)

cell_cor_df <- do.call("rbind", cell_cor) %>% 
  as.data.frame() %>% 
  rownames_to_column(var = "cell_type") %>% 
  as_tibble() %>%
  arrange(-cor)


cell_cor_df$pval_FDR <- p.adjust(cell_cor_df$pval, method = "BH")
cell_cor_df$sign_005 <- ifelse(cell_cor_df$pval < 0.05, TRUE, FALSE)
cell_cor_df$sign_001 <- ifelse(cell_cor_df$pval < 0.01, TRUE, FALSE)
cell_cor_df$sign_padj_005 <- ifelse(cell_cor_df$pval_FDR < 0.05, TRUE, FALSE)
cell_cor_df$sign_padj_001 <- ifelse(cell_cor_df$pval_FDR < 0.01, TRUE, FALSE)

nrow(cell_cor_df)
sum(cell_cor_df$sign_padj_005)
sum(cell_cor_df$sign_padj_001)

p_spat <- MapFeatures(spa_big, features = "r_dist_nor",
                      colors =  c("grey10", col_scale_earth), 
                      pt.size = 0.5, 
                      #ncol = 3, 
                      #max.cutoff = 2e3, 
                      #show.sb = F, 
                      label.by = "sample_name") + 
  labs(title = "Radial dist center") &
  theme(aspect.ratio = 1, plot.title = element_text(hjust=0.5), 
        legend.position = "bottom", 
        legend.text = element_text(angle=45, vjust = 1, hjust=1, color="black", size=10));p_spat




# Plot all cell types
dist_cutoff_plot <- 2000
cell_selected <- cell_cor_df$cell_type%>% unique()
cell_selected <- c('Fib9_HOPX','Fib8','EC','EnS','Epithelial','B','Macrophage','Monocyte','Plasma','Fib5_PEG3','T')


plot_df <- spa_big[[]] %>% 
  filter(r_dist_S1_region1 < dist_cutoff_plot) %>% 
  pivot_longer(all_of(cell_selected), 
               names_to = "cell_type", values_to = "density") %>% 
  mutate_at(.vars="cell_type", ~ factor(., levels = cell_selected))
#plot_df$cell_type <- gsub("c2l_", "", plot_df$cell_type)
plot_df$cell_type <- factor(plot_df$cell_type,
                            levels = c('Epithelial','EnS','Fib5_PEG3','Fib8','Fib9_HOPX',
                                       'Monocyte','Macrophage','T','B','Plasma',
                                       'EC'))
p_cell_all <- ggplot(plot_df, aes(x=r_dist_S1_region1, y=density)) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), 
              linewidth=0.8, fill="grey70", color="#830051") + # color="#830051"
  geom_vline(aes(xintercept = 0, color = "border"), 
             linetype = "dashed", linewidth=0.5, color="black") +
  facet_wrap(~cell_type, scales = "free_y", ncol = 4, strip.position = "top") +
  scale_color_manual(values = c("#830051", col_scale_spec)) +
  labs(x="Distance (µm) from F14hiC0", y="Cell type density") +
  theme_classic() +
  theme(strip.text.y.right = element_text(angle=0, hjust=0), 
        strip.background = element_rect(color = NA), 
        legend.position = "none",
        # axis.text.x = element_text(angle=45, vjust = 1, hjust=1), 
        panel.grid.major.x = element_line(linewidth=0.5, color="grey90")
  );p_cell_all

p_cell_all <-plot_df%>%filter(cell_type%in%c('Fib9_HOPX','Fib8','EnS','Fib5_PEG3','Epithelial'))%>%
  ggplot(aes(x=r_dist_S1_region1, y=density)) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), 
              linewidth=0.8, fill="grey70", aes(color=cell_type),
              #color="#830051"
              ) + # color="#830051"
  geom_vline(aes(xintercept = 0, color = "border"), 
             linetype = "dashed", linewidth=0.5, color="black") +
  facet_wrap(~cell_type, scales = "free_y", ncol = 1, strip.position = "top") +
  scale_color_manual(values = c("#B6992D", "#F28E2B",'#cbae90','#7291ad','#629fbe')) +
  labs(x="Distance (µm) from EnS niche", y="Cell type density") +
  theme_classic() +
  theme(strip.text.y.right = element_text(angle=0, hjust=0), 
        strip.background = element_rect(color = NA), 
        legend.position = "none",
        # axis.text.x = element_text(angle=45, vjust = 1, hjust=1), 
        panel.grid.major.x = element_line(linewidth=0.5, color="grey90")
  );p_cell_all
ggsave('HD/sample/plot/OE_distance_celltype_cor.pdf',p_cell_all,width = 50,height = 120,units = 'mm')

p_cell_all <-plot_df%>%filter(cell_type%in%c('Monocyte','Macrophage','T','B','Plasma'))%>%
  ggplot(aes(x=r_dist_S1_region1, y=density)) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), 
              linewidth=0.8, fill="grey70", aes(color=cell_type),
              #color="#830051"
  ) + # color="#830051"
  geom_vline(aes(xintercept = 0, color = "border"), 
             linetype = "dashed", linewidth=0.5, color="black") +
  facet_wrap(~cell_type, scales = "free_y", ncol = 1, strip.position = "top") +
  scale_color_manual(values = c('#5cae07','#476626',"#A0CBE8","#D37295",'#d5548d')) +
  labs(x="Distance (µm) from EnS niche", y="Cell type density") +
  theme_classic() +
  theme(strip.text.y.right = element_text(angle=0, hjust=0), 
        strip.background = element_rect(color = NA), 
        legend.position = "none",
        # axis.text.x = element_text(angle=45, vjust = 1, hjust=1), 
        panel.grid.major.x = element_line(linewidth=0.5, color="grey90")
  );p_cell_all
ggsave('HD/sample/plot/OE_distance_celltype_immune_cor.pdf',p_cell_all,width = 50,height = 120,units = 'mm')

#pdf(file.path(DIR_FIG_OUT, "hs_visium_A-NMF30-F14hi-C0_distance_cell_all.pdf"), width=8, height=8);p_cell_all;dev.off()

####plot progeny####
# Plot all cell types
dist_cutoff_plot <- 2000
cell_selected <- colnames(spa_big@meta.data)[64:77]


plot_df <- spa_big[[]] %>% 
  filter(r_dist_S1_region1 < dist_cutoff_plot) %>% 
  pivot_longer(all_of(cell_selected), 
               names_to = "cell_type", values_to = "density") %>% 
  mutate_at(.vars="cell_type", ~ factor(., levels = cell_selected))
#plot_df$cell_type <- gsub("c2l_", "", plot_df$cell_type)

p_cell_all <- ggplot(plot_df, aes(x=r_dist_S1_region1, y=density)) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), 
              linewidth=0.8, fill="grey70", color="#830051") + # color="#830051"
  geom_vline(aes(xintercept = 0, color = "border"), 
             linetype = "dashed", linewidth=0.5, color="black") +
  facet_wrap(~cell_type, scales = "free_y", ncol = 4, strip.position = "top") +
  scale_color_manual(values = c("#830051", col_scale_spec)) +
  #labs(x="Distance (µm) from F14hiC0", y="Cell type density") +
  theme_classic() +
  theme(strip.text.y.right = element_text(angle=0, hjust=0), 
        strip.background = element_rect(color = NA), 
        legend.position = "none",
        # axis.text.x = element_text(angle=45, vjust = 1, hjust=1), 
        panel.grid.major.x = element_line(linewidth=0.5, color="grey90")
  );p_cell_all

p_cell_all <- plot_df%>%filter(cell_type%in%c('progency_Estrogen','progency_Hypoxia','progency_JAK.STAT',
                                              'progency_NFkB','progency_TGFb','progency_VEGF'))%>%
  ggplot(aes(x=r_dist_S1_region1, y=density)) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), 
              linewidth=0.8, fill="grey70", color="#830051") + # color="#830051"
  geom_vline(aes(xintercept = 0, color = "border"), 
             linetype = "dashed", linewidth=0.5, color="black") +
  facet_wrap(~cell_type, scales = "free_y", ncol = 6, strip.position = "top") +
  scale_color_manual(values = c("#830051", col_scale_spec)) +
  labs(x="Distance (µm) from EnS niche", y="Progeny score") +
  theme_classic() +
  theme(strip.text.y.right = element_text(angle=0, hjust=0), 
        strip.background = element_rect(color = NA), 
        legend.position = "none",
        # axis.text.x = element_text(angle=45, vjust = 1, hjust=1), 
        panel.grid.major.x = element_line(linewidth=0.5, color="grey90")
  );p_cell_all
ggsave('HD/sample/plot/OE_distance_progeny_cor.pdf',p_cell_all,width = 300,height = 50,units = 'mm')

###### Fig 3d: Gene cor expr line ###### 
dist_cutoff_plot <- 2000
spa_big <- spa_big%>%NormalizeData()%>%FindVariableFeatures(nfeatures = 2000)
###### Genes ######

sel_genes <- spa_big @assays$Spatial@var.features

dist_cutoff<-2000
gene_data <- spa_big[[]] %>% 
  bind_cols(FetchData(spa_big, vars = sel_genes)) %>% 
  filter(r_dist_nor < dist_cutoff)

gene_cor <- setNames(lapply(sel_genes, function(g){
  cor_res <- cor.test(x = gene_data[["r_dist_nor"]], y = gene_data[[g]])
  cor_res <- cbind(cor_res$estimate, cor_res$p.value)
  colnames(cor_res) <- c("cor", "pval")
  rownames(cor_res) <- g
  return(cor_res)
}), nm = sel_genes)

gene_cor_df <- do.call("rbind", gene_cor) %>% 
  as.data.frame() %>% 
  rownames_to_column(var = "gene") %>% 
  as_tibble() %>%
  filter(!is.na(cor)) %>% 
  arrange(-cor)

gene_cor_df$pval_FDR <- p.adjust(gene_cor_df$pval, method = "BH")
gene_cor_df$sign_005 <- ifelse(gene_cor_df$pval < 0.05, TRUE, FALSE)
gene_cor_df$sign_001 <- ifelse(gene_cor_df$pval < 0.01, TRUE, FALSE)
gene_cor_df$sign_padj_005 <- ifelse(gene_cor_df$pval_FDR < 0.05, TRUE, FALSE)
gene_cor_df$sign_padj_001 <- ifelse(gene_cor_df$pval_FDR < 0.01, TRUE, FALSE)

nrow(gene_cor_df)
sum(gene_cor_df$sign_padj_005)
sum(gene_cor_df$sign_padj_001)

# Plot top n pos. cor
n_genes <- 20
genes_pos <- gene_cor_df %>% arrange(desc(cor)) %>% head(n_genes) %>% filter(sign_001 == TRUE) %>% pull(gene)

p_dat_g_pos_line <- spa_big[[]] %>% 
  bind_cols(FetchData(spa_big, vars = c(genes_pos))) %>% 
  filter(r_dist_nor < dist_cutoff_plot) %>% 
  pivot_longer(all_of(c(genes_pos)), names_to = "gene", values_to = "expression") %>% 
  mutate_at(.vars="gene", ~ factor(., levels = c(genes_pos)))
p_dat_g_pos_line$r_dist <- round(p_dat_g_pos_line$r_dist_nor)

p_dat_g_pos_cor <- gene_cor_df %>% arrange(desc(cor)) %>% filter(gene %in% genes_pos)
p_dat_g_pos_cor$gene <- factor(p_dat_g_pos_cor$gene, levels = genes_pos)

# Plot top n neg. cor
n_genes <- 20
genes_neg <- gene_cor_df %>% arrange(cor) %>% head(n_genes) %>% filter(sign_001 == TRUE) %>% pull(gene)

p_dat_g_neg_line <- spa_big[[]] %>% 
  bind_cols(FetchData(spa_big, vars = c(genes_neg))) %>% 
  filter(r_dist_nor < dist_cutoff_plot) %>% 
  pivot_longer(all_of(c(genes_neg)), names_to = "gene", values_to = "expression") %>% 
  mutate_at(.vars="gene", ~ factor(., levels = c(genes_neg)))
p_dat_g_neg_line$r_dist <- round(p_dat_g_neg_line$r_dist_nor)

p_dat_g_neg_cor <- gene_cor_df %>% arrange((cor)) %>% filter(gene %in% genes_neg)
p_dat_g_neg_cor$gene <- factor(p_dat_g_neg_cor$gene, levels = genes_neg)


# plot
# pos:
p_g_pos_line <- ggplot(p_dat_g_pos_line, aes(r_dist_nor, expression)) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), linewidth=0.5, fill="grey80", color = "black") +
  geom_vline(aes(xintercept = 0, color = "border"), 
             linetype = "dashed", linewidth=0.5, color="black") +
  facet_wrap(~gene, scales = "free_y", ncol = 1, strip.position = "right") +
  theme_classic() +
  theme(strip.text.y.right = element_text(angle=0, hjust=0), 
        strip.background = element_rect(color = NA), 
        legend.position = "none",
        axis.text.x = element_text(angle=45, vjust = 1, hjust=1), 
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        # axis.title.y = element_blank(),
        panel.grid.major.x = element_line(linewidth=0.5, color="grey90")
  ); p_g_pos_line

cor_lims <- max(abs(p_dat_g_pos_cor$cor))
p_g_pos_cor <- ggplot(p_dat_g_pos_cor, aes(x="cor", y=reorder(gene, cor), fill=cor)) +
  geom_tile(height = 0.75,color='black',size=0.25) +
  scale_fill_gradientn(colours = col_scale_div_custom2, limits = c(-cor_lims, cor_lims)) +
  theme_classic() +
  theme(text = element_text(color="black", size=10),
        axis.title = element_blank(), 
        axis.text.x = element_blank(),
        panel.grid = element_blank(),
        legend.position = "left",
        legend.text = element_text(color="black", size=10)); p_g_pos_cor

p1 <- (p_g_pos_cor | p_g_pos_line) + plot_layout(widths = c(1,3))

# neg:
p_g_neg_line <- ggplot(p_dat_g_neg_line, aes(r_dist_nor, expression)) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), linewidth=0.5, fill="grey80", color = "black") +
  geom_vline(aes(xintercept = 0, color = "border"), 
             linetype = "dashed", linewidth=0.5, color="black") +
  facet_wrap(~gene, scales = "free_y", ncol = 1, strip.position = "right") +
  theme_classic() +
  theme(strip.text.y.right = element_text(angle=0, hjust=0), 
        strip.background = element_rect(color = NA), 
        legend.position = "none",
        axis.text.x = element_text(angle=45, vjust = 1, hjust=1), 
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        # axis.title.y = element_blank(),
        panel.grid.major.x = element_line(linewidth=0.5, color="grey90")
  ); p_g_neg_line

cor_lims <- max(abs(p_dat_g_neg_cor$cor))
p_g_neg_cor <- ggplot(p_dat_g_neg_cor, aes(x="cor", y=reorder(gene, -cor), fill=cor)) +
  geom_tile(height = 0.75,color='black',size=0.25) +
  scale_fill_gradientn(colours = col_scale_div_custom2, limits = c(-cor_lims, cor_lims)) +
  theme_classic() +
  theme(text = element_text(color="black", size=10),
        axis.title = element_blank(), 
        axis.text.x = element_blank(),
        panel.grid = element_blank(),
        legend.position = "left",
        legend.text = element_text(color="black", size=10)); p_g_neg_cor

p2 <- (p_g_neg_cor | p_g_neg_line) + plot_layout(widths = c(1,3));p2
p1|p2
ggsave('HD/sample/plot/OE_distance_gene_pos_cor.pdf',p1,width = 90,height = 120,units = 'mm')
ggsave('HD/sample/plot/OE_distance_gene_neg_cor.pdf',p2,width = 90,height = 120,units = 'mm')
col_scale_div_custom2


###############################################################################################
sce <- schard::h5ad2seurat('HD/sample/EM_008um_merged.h5ad')
meta <- read.csv(gzfile('HD/sample/all_008um_meta.csv.gz'),row.names = 1)
sce <- AddMetaData(sce,meta)

lr <- read.table("geneset/human_lr_pair.txt",header=T)
genes=unique(c(lr[,2],lr[,3]))
genes=genes[genes %in% rownames(sce@assays$RNA@counts)]

sce$group=as.integer(sample(1:nrow(sce@meta.data)/14/200,nrow(sce@meta.data),replace=T))

exp_mat=aggregate(as.data.frame(t(as.matrix(sce@assays$RNA@counts[genes,]))),by=list("rank"=sce$cellcharter_niche,"group"=sce$group),mean)

res=apply(as.matrix(lr[ lr$ligand_gene_symbol %in% colnames(exp_mat) & lr$receptor_gene_symbol %in% colnames(exp_mat),]),1,
          function(x){x=as.vector(x); exp_mat[,x[2]] * exp_mat[,x[3]] })

colnames(res)=lr[ lr$ligand_gene_symbol %in% colnames(exp_mat) & lr$receptor_gene_symbol %in% colnames(exp_mat),"lr_pair"]
res=as.data.frame(res)
res$rank=exp_mat$rank
pvalues=apply(as.matrix(colnames(res)[1:(ncol(res)-1)]),1,function(x){test=kruskal.test( get(x) ~ rank, data = res);test$p.value})    # KW test
names(pvalues)=colnames(res)[1:(ncol(res)-1)]
test=aggregate(res,by=list("rank"=res$rank),mean)
test=as.data.frame(test)
rownames(test) <- test$rank
pheatmap::pheatmap(t(test[,names(na.omit(pvalues[pvalues<0.05]))]),scale="row",cluster_cols=T,cluster_rows=T)


niche_name <- test$rank
df=as.data.frame(cbind(t(test[,names(pvalues)]),pvalues))
colnames(df)=c(niche_name,"Pvalue")
df$FDR = p.adjust(df$Pvalue,method = 'fdr')
df <- df%>%filter(FDR<0.01)
df$lr <- rownames(df)
write.csv(df,'HD/sample/HD_niche_interactions_df.csv')


df_norm <- df
df_norm[niche_name] <- t(apply(df[niche_name], 1, function(x){
  (x - min(x)) / (max(x) - min(x))
}))

df_norm[df_norm$`EnS Invasive Niche`==1,]$lr


lr_selected <- c("CCL21_CCR7",'CCL13_CCR5','PF4_CXCR3',"IL15_IL2RA",'ICAM3_CD209','C1QA_CD93',
                 "CCN1_ITGB3","COL4A3_ITGA1", "CCL16_CCR8",
                 "SERPINE1_LRP2","TGFB3_ITGB1","CCN2_LRP1","CCN2_EGFR","SFRP1_FZD2",
                 'INHBB_ACVR1B','BMP2_BMPR2','JAG1_NOTCH1','EFNB1_EPHB4','VEGFA_NRP1','MMP7_ERBB4','FGF9_FGFR2',
                 'TNFSF13B_TNFRSF13C','CXCL9_DPP4','CSF1_CSF1R','FN1_ITGA6','CCL2_CCR2',
                 'SPP1_ITGA4','PLAU_ITGB2','CCL3_CCR3','APOE_TREM2','IL6_IL6R','CXCL8_CXCR2',
                 'FGF1_FGFR1','BMP8A_BMPR1A','GDF2_ACVR2B','SEMA6A_PLXNA4','DLK1_NOTCH2',
                 'C3_CD81','LEFTY2_ACVR1B','PDGFD_PDGFRA','TNFSF14_TNFRSF14','CCL26_CCR3',
                 'CXCL8_SDC1','F2_F2RL2','PDYN_OPRK1',
                 'EGF_FSHR','FSHB_FSHR',
                 'RSPO1_LRP6','COL4A3_ITGB1','NCAM1_CACNA1C',
                 'WNT3A_FZD8','RSPO1_LGR6','CCL16_CCR5','JAG1_NOTCH3','CXCL12_ACKR3'
                 )
df_plot <- df[lr_selected,]
p<-pheatmap::pheatmap(df_plot[,1:14],scale="row",cluster_cols=F,cluster_rows=F,
                      color = colorRampPalette(c('navy','white','firebrick3'))(100),
                      cellwidth = 20,cellheight = 15,fontsize = 12,border_color = NA);p
pdf('plot/sto_module_layer_interaction_score.pdf')
p
dev.off()

interactions <- setNames(
  lapply(lr_selected, function(x) strsplit(x, "_")[[1]]),
  lr_selected
)
sto <- AddModuleScore(sto,features = interactions)
colnames(sto@meta.data)[65:84]=names(interactions)

sto@meta.data%>%ggplot(aes(x,-y,color=Apoe_Sdc1))+
  geom_point()+
  coord_fixed()+
  scale_color_viridis_c(option = 'A')+
  theme_void()





