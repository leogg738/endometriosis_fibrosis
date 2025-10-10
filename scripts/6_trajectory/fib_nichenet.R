library(nichenetr) 
library(tidyr)
library(ggplotify)
library(Seurat)
library(SeuratWrappers)
library(Nebulosa)
library(ggalluvial)
library(dplyr)
library(stringr)
library(tibble)
library(RColorBrewer)
library(patchwork)
library(cowplot)
library(tidyverse)
library(clusterProfiler)
library(org.Hs.eg.db)


weighted_networks <- readRDS("../Nichenet/weighted_networks_nsga2r_final.rds")
ligand_target_matrix <- readRDS("../Nichenet/ligand_target_matrix_nsga2r_final.rds")
lr_network <- readRDS("../Nichenet/lr_network_human_21122021.rds")
#lr_network <- lr_network %>% distinct(from, to)

sce = schard::h5ad2seurat('HD/monocle3/Fib_onlyinOE_OEenriched_noHor.h5ad')
sce = schard::h5ad2seurat('HD/Fib_onlyinEcE_EcEenriched_noHor.h5ad')



sce = sce%>%NormalizeData()
table(sce@meta.data$level3_ordered)
Idents(sce)<- 'level3_ordered'
VlnPlot(sce,'CCL2')


markers_EcE = FindAllMarkers(sce,only.pos = T)
fib2 = FindMarkers(sce,ident.1 = 'Fib2',only.pos = T)
table(markers$cluster)




markers_filter <- markers_EcE%>%subset(p_val_adj<0.05)%>%group_by(cluster)%>%top_n(n = 100,wt = avg_log2FC)
gene_symbol <- bitr(markers_filter$gene, #需要转换的基因ID
                    fromType = "SYMBOL", #需要转换的类型
                    toType = c("ENTREZID"), #需要转换为的类型
                    OrgDb = org.Hs.eg.db) #注释包
colnames(gene_symbol)[1]='gene'
markers_filter <- merge(markers_filter,gene_symbol,by='gene')


markers_filter <- lapply(markers_filter, function(df) df$ENTREZID)

Fib8_enricGO <- enrichGO(markers_filter$Fib8,ont = 'BP',readable = TRUE,OrgDb = 'org.Hs.eg.db')
dotplot(Fib8_enricGO)


###################################


getNichenet <- function(gene.oi, gene.bg) {
  str(ligand_target_matrix)
  lr_network_expressed <- lr_network %>% filter(to %in% gene.bg)
  potential_ligands <- lr_network_expressed %>%
    pull(from) %>%
    unique()
  ligand_activities <- predict_ligand_activities(
    geneset = gene.oi,
    background_expressed_genes = gene.bg,
    ligand_target_matrix = ligand_target_matrix,
    potential_ligands = potential_ligands
  )
  return(ligand_activities)
}

plotNichenet <- function(gene.oi, gene.bg,  ligand_activities,
                         width.target = 7, width.pearson = 1.3, width.comb = 8, height = 7,
                         rel_widths = c(0.19, 0.81), comb.rel.height = c(10, 2),
                         n.top = 20 #pearson.max = 0.2
) {
  # ligand target
  best_upstream_ligands <- ligand_activities %>%
    top_n(n.top, pearson) %>%
    arrange(-pearson) %>%
    pull(test_ligand)
  active_ligand_target_links_df <- best_upstream_ligands %>%
    lapply(get_weighted_ligand_target_links,
           geneset = gene.oi,
           ligand_target_matrix = ligand_target_matrix, n = 250
    ) %>%
    bind_rows()
  active_ligand_target_links_df <- active_ligand_target_links_df %>% filter(!is.na(weight))
  active_ligand_target_links <- prepare_ligand_target_visualization(
    ligand_target_df = active_ligand_target_links_df,
    ligand_target_matrix = ligand_target_matrix,
    cutoff = 0.25
  )
  order_ligands <- intersect(best_upstream_ligands, colnames(active_ligand_target_links)) %>% rev()
  order_targets <- active_ligand_target_links_df$target %>% unique()
  order_targets <- intersect(order_targets, rownames(active_ligand_target_links))
  active_ligand_target_links.debug <<- active_ligand_target_links
  order_targets.debug <<- order_targets
  order_ligands.debug <<- order_ligands
  vis_ligand_target <- active_ligand_target_links[order_targets, order_ligands] %>% t()
  colnames(vis_ligand_target) <- make.names(colnames(vis_ligand_target))
  gene.unexplained <- setdiff(gene.oi, colnames(active_ligand_target_links))
  vis_ligand_target.debug <<- vis_ligand_target
  #vis_ligand_target[vis_ligand_target > 0.01] <- 0.01
  
  # ligand pearson
  ligand_pearson_matrix <- ligand_activities %>%
    dplyr::select(pearson) %>%
    as.matrix() %>%
    magrittr::set_rownames(ligand_activities$test_ligand)
  
  vis_ligand_pearson <- ligand_pearson_matrix[order_ligands, ] %>%
    as.matrix(ncol = 1) %>%
    magrittr::set_colnames("Pearson")
  vis_ligand_pearson.debug <<- vis_ligand_pearson
  #vis_ligand_pearson[vis_ligand_pearson > pearson.max] <- pearson.max
  
  # ligand target
  lr_network_top <- lr_network %>%
    filter(from %in% best_upstream_ligands & to %in% gene.bg) %>%
    distinct(from, to)
  best_upstream_receptors <- lr_network_top %>%
    pull(to) %>%
    unique()
  lr_network_top_df <- weighted_networks$lr_sig %>%
    filter(from %in% best_upstream_ligands & to %in% best_upstream_receptors)
  lr_network_top_df <- lr_network_top_df %>% spread("from", "weight", fill = 0)
  lr_network_top_matrix <- lr_network_top_df %>%
    dplyr::select(-to) %>%
    as.matrix() %>%
    magrittr::set_rownames(lr_network_top_df$to)
  
  dist_receptors <- dist(lr_network_top_matrix, method = "binary")
  hclust_receptors <- hclust(dist_receptors, method = "ward.D2")
  order_receptors <- hclust_receptors$labels[hclust_receptors$order]
  
  dist_ligands <- dist(lr_network_top_matrix %>% t(), method = "binary")
  hclust_ligands <- hclust(dist_ligands, method = "ward.D2")
  order_ligands_receptor <- hclust_ligands$labels[hclust_ligands$order]
  
  vis_ligand_receptor_network <- lr_network_top_matrix[order_receptors, order_ligands_receptor]
  
  p_ligand_pearson <- vis_ligand_pearson %>% make_heatmap_ggplot("Prioritized ligands", "Ligand activity",
                                                                 color = 'darkorange', legend_position = "top",
                                                                 x_axis_position = "top",
                                                                 legend_title = "Pearson correlation coefficient\ntarget gene prediction ability)"
  )
  p_ligand_pearson <- p_ligand_pearson + theme(legend.key.width = unit(2, "cm"), axis.text.y = element_text(face = "italic", size = 12, color = "black"))
  
  
  # ligand target
  p_ligand_target_network <- vis_ligand_target %>%
    make_heatmap_ggplot("Prioritized ligands", "genes in receiver cells",
                        color = "#602ca3", legend_position = "top",
                        x_axis_position = "top",
                        legend_title = "Regulatory potential"
    ) +
    theme(axis.text.x = element_text(face = "italic", size = 12), legend.key.width = unit(2, "cm"))
  
  
  # ligand combine
  figures_without_legend <- plot_grid(
    p_ligand_pearson +
      theme(legend.position = "none", axis.ticks = element_blank()) +
      theme(axis.title.x = element_text()),
    p_ligand_target_network + theme(
      legend.position = "none",
      axis.text.y = element_blank(),
      axis.title.y = element_blank(),
      axis.ticks = element_blank()
    ),
    align = "h", nrow = 1,
    rel_widths = rel_widths,
    rel_heights = c(
      nrow(vis_ligand_pearson),
      nrow(vis_ligand_target) + 3
    )
  )
  legends <- plot_grid(as.ggplot(get_legend(p_ligand_pearson)),
                       as.ggplot(get_legend(p_ligand_target_network)),
                       nrow = 2, align = "h"
  )
  pp <- plot_grid(figures_without_legend, legends, rel_heights = comb.rel.height, nrow = 2, align = "hv")
  return(pp)
}

plotNichenet <- function(gene.oi, gene.bg, out.prefix, ligand_activities,
                         width.target = 7, width.pearson = 1.3, width.comb = 8, height = 7,
                         rel_widths = c(0.19, 0.81), comb.rel.height = c(10, 2.5),
                         n.top = 20, pearson.max = 0.2) {
  # ligand target
  best_upstream_ligands <- ligand_activities %>%
    top_n(n.top, pearson) %>%
    arrange(-pearson) %>%
    pull(test_ligand)
  active_ligand_target_links_df <- best_upstream_ligands %>%
    lapply(get_weighted_ligand_target_links,
           geneset = gene.oi,
           ligand_target_matrix = ligand_target_matrix, n = 250
    ) %>%
    bind_rows()
  active_ligand_target_links_df <- active_ligand_target_links_df %>% filter(!is.na(weight))
  active_ligand_target_links <- prepare_ligand_target_visualization(
    ligand_target_df = active_ligand_target_links_df,
    ligand_target_matrix = ligand_target_matrix,
    cutoff = 0.25
  )
  order_ligands <- intersect(best_upstream_ligands, colnames(active_ligand_target_links)) %>% rev()
  order_targets <- active_ligand_target_links_df$target %>% unique()
  order_targets <- intersect(order_targets, rownames(active_ligand_target_links))
  active_ligand_target_links.debug <<- active_ligand_target_links
  order_targets.debug <<- order_targets
  order_ligands.debug <<- order_ligands
  vis_ligand_target <- active_ligand_target_links[order_targets, order_ligands] %>% t()
  colnames(vis_ligand_target) <- make.names(colnames(vis_ligand_target))
  gene.unexplained <- setdiff(gene.oi, colnames(active_ligand_target_links))
  vis_ligand_target.debug <<- vis_ligand_target
  #vis_ligand_target[vis_ligand_target > 0.01] <- 0.01
  
  # ligand pearson
  ligand_pearson_matrix <- ligand_activities %>%
    dplyr::select(pearson) %>%
    as.matrix() %>%
    magrittr::set_rownames(ligand_activities$test_ligand)
  
  vis_ligand_pearson <- ligand_pearson_matrix[order_ligands, ] %>%
    as.matrix(ncol = 1) %>%
    magrittr::set_colnames("Pearson")
  vis_ligand_pearson.debug <<- vis_ligand_pearson
  #vis_ligand_pearson[vis_ligand_pearson > pearson.max] <- pearson.max
  
  # ligand target
  lr_network_top <- lr_network %>%
    filter(from %in% best_upstream_ligands & to %in% gene.bg) %>%
    distinct(from, to)
  best_upstream_receptors <- lr_network_top %>%
    pull(to) %>%
    unique()
  lr_network_top_df <- weighted_networks$lr_sig %>%
    filter(from %in% best_upstream_ligands & to %in% best_upstream_receptors)
  lr_network_top_df <- lr_network_top_df %>% spread("from", "weight", fill = 0)
  lr_network_top_matrix <- lr_network_top_df %>%
    dplyr::select(-to) %>%
    as.matrix() %>%
    magrittr::set_rownames(lr_network_top_df$to)
  
  dist_receptors <- dist(lr_network_top_matrix, method = "binary")
  hclust_receptors <- hclust(dist_receptors, method = "ward.D2")
  order_receptors <- hclust_receptors$labels[hclust_receptors$order]
  
  dist_ligands <- dist(lr_network_top_matrix %>% t(), method = "binary")
  hclust_ligands <- hclust(dist_ligands, method = "ward.D2")
  order_ligands_receptor <- hclust_ligands$labels[hclust_ligands$order]
  
  vis_ligand_receptor_network <- lr_network_top_matrix[order_receptors, order_ligands_receptor]
  
  p_ligand_pearson <- vis_ligand_pearson %>% make_heatmap_ggplot("Prioritized ligands", "Ligand activity",
                                                                 color = brewer.pal(9, "Oranges")[6], legend_position = "top",
                                                                 x_axis_position = "top",
                                                                 legend_title = "Pearson correlation coefficient\ntarget gene prediction ability)"
  )
  p_ligand_pearson <- p_ligand_pearson + theme(legend.key.width = unit(2, "cm"), axis.text.y = element_text(face = "italic", size = 10, color = "black"))
  ggsave(file = sprintf("%s.ligand_pearson.pdf", out.prefix), width = width.pearson, height = height)
  
  # ligand target
  p_ligand_target_network <- vis_ligand_target %>%
    make_heatmap_ggplot("Prioritized ligands", "genes in receiver cells",
                        color = "#602ca3", legend_position = "top",
                        x_axis_position = "top",
                        legend_title = "Regulatory potential"
    ) +
    theme(axis.text.x = element_text(face = "italic", size = 10), legend.key.width = unit(2, "cm"))
  ggsave(file = sprintf("%s.ligand_target.pdf", out.prefix), width = width.target, height = height)
  
  # ligand combine
  figures_without_legend <- plot_grid(
    p_ligand_pearson +
      theme(legend.position = "none", axis.ticks = element_blank()) +
      theme(axis.title.x = element_text()),
    p_ligand_target_network + theme(
      legend.position = "none",
      axis.text.y = element_blank(),
      axis.title.y = element_blank(),
      axis.ticks = element_blank()
    ),
    align = "h", nrow = 1,
    rel_widths = rel_widths,
    rel_heights = c(
      nrow(vis_ligand_pearson),
      nrow(vis_ligand_target) + 3
    )
  )
  legends <- plot_grid(as.ggplot(get_legend(p_ligand_pearson)),
                       as.ggplot(get_legend(p_ligand_target_network)),
                       nrow = 2, align = "h"
  )
  pp <- plot_grid(figures_without_legend, legends, rel_heights = comb.rel.height, nrow = 2, align = "hv")
  ggsave(file = sprintf("%s.comb.pdf", out.prefix), pp, width = width.comb, height = height)
}



markers_filter <- markers%>%subset(p_val_adj<0.05)%>%group_by(cluster)%>%top_n(n = 100,wt = avg_log2FC)
#markers_filter <- fib2%>%subset(p_val_adj<0.05)%>%top_n(n = 100,wt = avg_log2FC)
markers_filter <- markers_filter %>%
  group_by(cluster) %>%
  group_split() %>%
  setNames(unique(markers_filter$cluster))
receiver = "Fib2"
gene.oi <- markers_filter[[receiver]]$gene %>% .[. %in% rownames(ligand_target_matrix)]
#gene.oi <- rownames(markers_filter)%>% .[. %in% rownames(ligand_target_matrix)]
expressed_genes_receiver <- get_expressed_genes(receiver, sce, pct = 0.1)
gene.bg <- expressed_genes_receiver %>% .[. %in% rownames(ligand_target_matrix)]
figdir = 'HD/figures/'
ligand_activities <- getNichenet(
  gene.oi = gene.oi,
  gene.bg = gene.bg
)
plotNichenet(gene.oi, gene.bg,
                out.prefix = sprintf("%s/%s.nichenet", figdir,'Fib2'),
                ligand_activities = ligand_activities, n.top = 10,
                width.target = 8,rel_widths = c(1.3,8),
                width.pearson = 1.3,
                width.comb = 9, height = 4.5
)
#ggsave('HD/figures/fib8_nichenet.pdf',p,width = 180,height = 80,units = 'mm')

get_targetgenes <- function(gene.oi, gene.bg, out.prefix, ligand_activities,
                           n.top = 20) {
  # ligand target
  best_upstream_ligands <- ligand_activities %>%
    top_n(n.top, pearson) %>%
    arrange(-pearson) %>%
    pull(test_ligand)
  active_ligand_target_links_df <- best_upstream_ligands %>%
    lapply(get_weighted_ligand_target_links,
           geneset = gene.oi,
           ligand_target_matrix = ligand_target_matrix, n = 250
    ) %>%
    bind_rows()
  active_ligand_target_links_df <- active_ligand_target_links_df %>% filter(!is.na(weight))
  active_ligand_target_links <- prepare_ligand_target_visualization(
    ligand_target_df = active_ligand_target_links_df,
    ligand_target_matrix = ligand_target_matrix,
    cutoff = 0.25
  )
  order_ligands <- intersect(best_upstream_ligands, colnames(active_ligand_target_links)) %>% rev()
  order_targets <- active_ligand_target_links_df$target %>% unique()
  order_targets <- intersect(order_targets, rownames(active_ligand_target_links))
  active_ligand_target_links.debug <<- active_ligand_target_links
  order_targets.debug <<- order_targets
  order_ligands.debug <<- order_ligands
  vis_ligand_target <- active_ligand_target_links[order_targets, order_ligands] %>% t()
  colnames(vis_ligand_target) <- make.names(colnames(vis_ligand_target))
  gene.unexplained <- setdiff(gene.oi, colnames(active_ligand_target_links))
  vis_ligand_target.debug <<- vis_ligand_target
  return(colnames(vis_ligand_target))
}
fib8_targetgene = get_targetgenes(gene.oi, gene.bg,ligand_activities = ligand_activities,n.top = 10)
Fib8_enricGO <- enrichGO(fib8_targetgene,ont = 'BP',keyType = 'SYMBOL',readable = TRUE,OrgDb = 'org.Hs.eg.db')
dotplot(Fib8_enricGO)

###############
markers_filter <- markers_EcE%>%subset(p_val_adj<0.05)%>%group_by(cluster)%>%top_n(n = 100,wt = avg_log2FC)
markers_filter <- markers_filter %>%
  group_by(cluster) %>%
  group_split() %>%
  setNames(unique(markers_filter$cluster))
table(markers_EcE$cluster)
receiver = "Fib2"
gene.oi <- markers_filter[[receiver]]$gene %>% .[. %in% rownames(ligand_target_matrix)]
expressed_genes_receiver <- get_expressed_genes(receiver, sce, pct = 0.1)
gene.bg <- expressed_genes_receiver %>% .[. %in% rownames(ligand_target_matrix)]

ligand_activities <- getNichenet(
  gene.oi = gene.oi,
  gene.bg = gene.bg
)
plotNichenet(gene.oi, gene.bg,
             out.prefix = sprintf("%s/%s.nichenet", figdir,'Fib3'),
             ligand_activities = ligand_activities, n.top = 10,
             width.target = 8,rel_widths = c(1.3,8),
             width.pearson = 1.3,
             width.comb = 9, height = 4.5
)

