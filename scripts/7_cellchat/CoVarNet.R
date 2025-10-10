library(CoVarNet)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggsci)
library(extrafont)
library(ComplexHeatmap)
library(RColorBrewer)
library(circlize)
meta = read.csv(gzfile('HD/all_meta_20250519.csv.gz'),row.names = 1)
rt_sp <- names(table(meta$sample))[table(meta$sample) >= 100]
meta <- meta[meta$sample %in% rt_sp, ]

meta <- meta[,c('sample','level1_anno','level3_reordered','Lesion_type_corrected')]

colnames(meta) <- c('sampleID','majorCluster','subCluster','tissue')

mat_fq_raw<-freq_calculate(meta)
mat_fq_norm<-freq_normalize(mat_fq_raw,normalize="minmax")
dim(mat_fq_norm)

res <- nmf(mat_fq_norm, rank = 2:20, method = "nsNMF", seed = rep(123456, 6), .options = "vp")
p <-plot(res)
ggsave('HD/figures/CoVarNet_allEM_celltype_NMF_rank_selection.pdf',p,width = 300,height = 200,units = 'mm')


K=14
NMF_K14<-nmf(mat_fq_norm, K, method = "nsNMF", seed = rep(77, 6), nrun = 30)
p1<-gr.weight_all(NMF_K14)
p2<-gr.weight_top(NMF_K14,num=15)
pdf('HD/figures/CoVarNet_allEM_celltype_NMF14_weight.pdf',width = 5,height = 10)
p1
dev.off()
ggsave('HD/figures/CoVarNet_allEM_celltype_NMF14_top.pdf',p2,width = 360,height = 180,units = 'mm')




K=10
NMF_K10<-nmf(mat_fq_norm, K, method = "nsNMF", seed = rep(77, 6), nrun = 30)
gr.weight_all(NMF_K10)
gr.weight_top(NMF_K10,num=15)


colnames(basis(NMF_K14))=c("CM01","CM02","CM03","CM04","CM05","CM06","CM07","CM08","CM09","CM10",'CM11','CM12','CM13','CM14')
rownames(coef(NMF_K14))=c("CM01","CM02","CM03","CM04","CM05","CM06","CM07","CM08","CM09","CM10",'CM11','CM12','CM13','CM14')
h<-coef(NMF_K14)
max_cm <- apply(h, 2, function(x) rownames(h)[which.max(x)])
max_cm<-gsub("CM", "CMT",max_cm)
max_cm[1:14]

library(scales)
hue_pal()(14)
show_col(hue_pal()(14)) 
pdf('HD/figures/CoVarNet_allEM_celltype_NMF14_distribution.pdf',width = 10,height = 5)
gr.distribution<-function(nmf_res,...){
  var_args <- list(...)
  meta <- if(!is.null(var_args[["meta"]])) var_args[["meta"]] else NULL
  group <- if(!is.null(var_args[["group"]])) var_args[["group"]] else NULL
  
  h=scoef(nmf_res) #得到nmf的coeffcient matrix
  if(is.null(rownames(h))){
    rownames(h) <- sprintf("CM%02d", 1:ncol(w))
  }
  sorted_rownames <- order(rownames(h))
  h <- h[sorted_rownames,]
  
  id <- apply(h, MARGIN = 2, FUN = which.max)
  
  if(is.null(meta)){
    meta_sp<-as.data.frame(sprintf("CMT%02d", 1:nrow(h))[id])
    rownames(meta_sp)<-colnames(h)
    colnames(meta_sp)<-"CMT"
    meta_sp["sampleID"]<-rownames(meta_sp)
    meta_sp<-meta_sp[order(meta_sp$CMT),]
  }
  else{
    meta_sp <- meta[!duplicated(meta$sampleID), ]
    rownames(meta_sp) <- meta_sp$sampleID
    meta_sp<-meta_sp[colnames(h),]
    meta_sp$CMT <- sprintf("CMT%02d", 1:nrow(h))[id]
    if(is.null(group)){
      meta_sp<-meta_sp[order(meta_sp$CMT),]
    }
    else{
      meta_sp <- meta_sp[
        order(meta_sp$CMT, meta_sp[,group]),
      ]
    }
  }
  
  h=h[,rownames(meta_sp)]
  
  CMTnames<-gsub("CM", "CMT",rownames(h))
  colors <- hue_pal()(14)
  colors_tissue <- c('EcE'='#feb6b7',
  'OE'='#c288d5',
  'EcPA'='#815689',
  'EuE'='#c1eeaa',
  'cEuE'='#acd2dc',
  'Ovary'='#896274',
  'Bladder'='#0f2fbe',
  'Peritoneum'='#a089a7',
  'Rectal_Serosa'='#888aa8',
  'Uterosacral ligament'='#363739')
  #colors=hue_pal()(14)
  names(colors)=CMTnames
  
  if(is.null(group)){
    ann_top <- ComplexHeatmap::HeatmapAnnotation(
      CMT = meta_sp$CMT,
      # color
      col=list(CMT=colors),
      #col = list(CMT = color$CMT,Tissue = color$tissue),
      border = TRUE, # show_legend = c(FALSE, FALSE, TRUE),
      annotation_name_side = "left",
      annotation_name_gp = grid::gpar(fontsize = 6),
      annotation_legend_param = list(
        legend_direction = "horizontal", ncol = 2,
        labels_gp = grid::gpar(fontsize = 6),
        title_gp = grid::gpar(fontsize = 6),
        grid_width = unit(3, "mm"),
        grid_height = unit(2, "mm")
      )
    )
  }
  else{
    ann_top <- ComplexHeatmap::HeatmapAnnotation(
      CMT = meta_sp$CMT,
      Group = meta_sp[,group],
      # color
      col=list(CMT=colors,
               Group = colors_tissue),
      #col = list(CMT = color$CMT,Tissue = color$tissue),
      border = TRUE, # show_legend = c(FALSE, FALSE, TRUE),
      annotation_name_side = "left",
      annotation_name_gp = grid::gpar(fontsize = 6),
      annotation_legend_param = list(
        legend_direction = "horizontal", ncol = 2,
        labels_gp = grid::gpar(fontsize = 6),
        title_gp = grid::gpar(fontsize = 6),
        grid_width = unit(3, "mm"),
        grid_height = unit(2, "mm")
      )
    )
  }
  ComplexHeatmap::Heatmap(h,
                          width = unit(3, "in"), height = unit(1.5, "in"),
                          name = "CM abundance", border = TRUE,
                          show_column_names = FALSE, row_names_side = "left",
                          cluster_rows = FALSE, cluster_columns = FALSE,
                          row_names_gp = grid::gpar(fontsize = 6),
                          column_title = "CM abundance in samples",
                          column_title_gp = grid::gpar(fontsize = 8),
                          col = circlize::colorRamp2(seq(0, 0.5, length.out = 4), viridis::viridis(4)),
                          top_annotation = ann_top,
                          heatmap_legend_param = list(
                            legend_direction = "horizontal", color_bar = "continuous",
                            title_position = "lefttop",
                            labels_gp = grid::gpar(fontsize = 6), title_gp = grid::gpar(fontsize = 6),
                            grid_height = unit(3, "mm")
                          )
  ) -> ht
  
  ComplexHeatmap::draw(ht,
                       heatmap_legend_side = "bottom", annotation_legend_side = "right",
                       merge_legends = FALSE, # adjust_annotation_extension = TRUE,
  )
  dup <- (which(!duplicated(meta_sp$CMT)) - 1)
  fract <- dup / nrow(meta_sp)
  width <- c(fract[-1], 1) - fract
  ComplexHeatmap::decorate_heatmap_body("CM abundance", {
    grid::grid.rect(
      x = unit(fract, "native"), y = unit(1 - (0:(length(dup) - 1)) / length(dup), "native"),
      width = unit(width, "native"), height = unit(1 / length(unique(meta_sp$CMT)), "native"),
      hjust = 0, vjust = 1, gp = grid::gpar(col = "white", fill = NA, lty = 1, lwd = 2)
    )
  })
  
  
  
}
gr.distribution(NMF_K14,meta=meta,group="tissue") 
dev.off()

cor_pair<-pair_correlation(mat_fq_raw,method="pearson")
saveRDS(cor_pair,"./cor_pair.rds")
saveRDS(NMF_K14,'./NMF_K14.rds')
head(cor_pair)
cor_pair <- readRDS('cor_pair.rds')
NMF_K14 <- readRDS('NMF_K14.rds')

gr.weight_top(NMF_K14,num=15)
h <- NMF_K14@fit@H


meta_sp <- meta%>%distinct(sampleID,.keep_all = T)
meta_sp$Lesion_binary = ifelse(meta_sp$tissue%in%c('Bladder','Ovary','Peritoneum','Rectal_Serosa','Uterosacral ligament'),'No lesion locations',
                             ifelse(meta_sp$tissue=='EcPA','EcE',
                                    ifelse(meta_sp$tissue=='cEuE','EuE',meta_sp$tissue)))
h <- h[, meta_sp$sampleID]


meta_sp <- cbind(meta_sp, t(h))
h_ts <- meta_sp %>%
  dplyr::group_by(Lesion_binary) %>%
  summarise_at(sprintf("CM%02d", 1:14), mean) %>%
  data.frame(row.names = 1) %>%
  t()
range(colSums(h_ts))
colSums(h_ts)
rowSums(h_ts)
roe <- h_ts / rowSums(h_ts) * sum(h_ts)
ann <- as.data.frame(meta_sp[!duplicated(meta_sp$Lesion_binary), c("tissue",'Lesion_binary')])

rownames(ann) <- ann$Lesion_binary
#ann <- ann[colnames(roe), ]

colors_tissue <- c('EcE'='#feb6b7',
                   'OE'='#c288d5',
                   'No lesion locations'='#896274',
                   'EuE'='#c1eeaa'
                   )
ann_top <- HeatmapAnnotation(
  System = ann$Lesion_binary,
  col = list(System = colors_tissue),
  simple_anno_size = unit(3, "mm"),
  border = TRUE, annotation_name_gp = gpar(fontsize = 12),
  annotation_legend_param = list(
    labels_gp = gpar(fontsize = 12),
    title_gp = gpar(fontsize = 12),
    grid_width = unit(3, "mm"),
    grid_height = unit(2, "mm")
  )
)
Heatmap(
  matrix = h_ts,
  # col = viridis_pal(begin = 0, end = 0.5)(7),
  col = colorRamp2(seq(0, 3, length.out = 4), brewer.pal(n = 7, name = "RdBu")[4:1]),
  border = TRUE, # name = "Ro/e",
  clustering_method_rows = "ward.D", clustering_method_columns = "ward.D",
  width = unit(6, "cm"), height = unit(8, "cm"),
  column_title = "CM abundance prevalence across tissues",
  column_title_gp = gpar(fontsize = 12),
  column_names_rot = 90, top_annotation = ann_top,
  row_names_gp = gpar(fontsize = 12), column_names_gp = gpar(fontsize = 12),
  column_dend_height = unit(5, "mm"), row_dend_width = unit(5, "mm"),
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (h_ts[i, j] > 3) {
      grid.text(print("+++"), x, y, gp = gpar(fontsize = 10))
    } else if (h_ts[i, j] > 2) {
      grid.text(print("++"), x, y, gp = gpar(fontsize = 10))
    } else if (h_ts[i, j] > 1) {
      grid.text(print("+"), x, y, gp = gpar(fontsize = 10))
    }
  },
  heatmap_legend_param = list(
    at = seq(0, 3.5, 0.5),
    labels = c("0", "0.5", "1", "(+)", "2", "(++)", "3", "(+++)"),
    title = "Abandunce",
    # legend_direction = "horizontal",
    grid_width = unit(3, "mm"), # legend_height = unit(1, "cm"),
    labels_gp = gpar(fontsize = 12), title_gp = gpar(fontsize = 12)
    # title_position = "topcenter"
  )
) -> p2
p2
pdf("HD/figures/CM_abundance_Lesion.pdf", width = 8, height = 8)
draw(p2,
     heatmap_legend_side = "right", annotation_legend_side = "right",
     merge_legends = FALSE # adjust_annotation_extension = TRUE,
)
dev.off()
