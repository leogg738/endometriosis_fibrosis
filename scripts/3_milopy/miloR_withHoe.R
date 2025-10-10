library(ggbeeswarm)
library(dplyr)
library(scales)
plotDAbeeswarm <- function(da.res, group.by=NULL, alpha=0.1, dotsize=0.5,subset.nhoods=NULL){
  if (!is.null(group.by)) {
    if (!group.by %in% colnames(da.res)) {
      stop(group.by, " is not a column in da.res. Have you forgot to run annotateNhoods(x, da.res, ", group.by,")?")
    }
    if (is.numeric(da.res[,group.by])) {
      # stop(group.by, " is a numeric variable. Please bin to use for grouping.")
    }
    da.res <- mutate(da.res, group_by = da.res[,group.by])
  } else {
    da.res <- mutate(da.res, group_by = "g1")
  }
  
  if (!is.factor(da.res[,"group_by"])) {
    message("Converting group_by to factor...")
    da.res <- mutate(da.res, group_by = factor(group_by, levels=unique(group_by)))
    # anno_vec <- factor(anno_vec, levels=unique(anno_vec))
  }
  
  if (!is.null(subset.nhoods)) {
    da.res <- da.res[subset.nhoods,]
  }
  
  # Get position with ggbeeswarm
  beeswarm_pos <- ggplot_build(
    da.res %>%
      mutate(is_signif = ifelse(SpatialFDR < alpha, 1, 0)) %>%
      arrange(group_by) %>%
      ggplot(aes(group_by, logFC)) +
      geom_quasirandom()
  )
  
  pos_x <- beeswarm_pos$data[[1]]$x
  pos_y <- beeswarm_pos$data[[1]]$y
  
  n_groups <- unique(da.res$group_by) %>% length()
  
  da.res %>%
    mutate(is_signif = ifelse(SpatialFDR < alpha, 1, 0)) %>%
    mutate(logFC_color = ifelse(is_signif==1, logFC, NA)) %>%
    arrange(group_by) %>%
    #mutate(Nhood=factor(Nhood, levels=unique(Nhood))) %>%
    mutate(pos_x = pos_x, pos_y=pos_y) %>%
    ggplot(aes(pos_x, pos_y, color=logFC_color)) +
    scale_color_gradient2(low = muted('blue'),mid = 'white',high = muted('red')) +
    guides(color="none") +
    xlab(group.by) + ylab("log(fold-change)") +
    scale_x_continuous(
      breaks = seq(1,n_groups),
      labels = setNames(levels(da.res$group_by), seq(1,n_groups))
    ) +
    geom_point(size=dotsize) +
    coord_flip() +
    theme_bw(base_size=14) +
    theme(strip.text.y =  element_text(angle=0))+
    geom_hline(yintercept = 0,linetype='dashed')+
    theme(panel.grid = element_blank())+
    labs(x='')
  
}

EcE<- read.csv('milo_withHor/EcE_withHormonal_milo_20250605.csv',row.names = 1)
table(EcE$nhood_annotation)
EcE_filter <- EcE[EcE$nhood_annotation != 'Mixed',]
EcE_filter <- EcE_filter[EcE_filter$nhood_annotation != 'Neural',]
length(unique(EcE_filter$nhood_annotation))
EcE_filter$level2_anno = factor(EcE_filter$level2_anno,
                                    levels =c('EnS','Fibroblast','Perivascular',
                                                'Epithelial','Endothelial','Mesothelial',
                                                'T/NK','B/Plasma','Myeloid'))

p1<-plotDAbeeswarm(EcE_filter,group.by = 'level2_anno',alpha = 0.1)
p1
ggsave('EcE_withHor_milo_level2.pdf',p1,width = 120,height = 100,units = 'mm',dpi = 600)

nature_colors <- c(
  "#F28E2B",
  "#4E79A7",  # 沉稳蓝 (主色)
  "#59A14F",
  "#B6992D",
  "#FFBE7D",
  "#E15759",
  "#A0CBE8",  # 浅蓝 (辅助色)
  "#D37295",   
  # 浅橙
  # 自然绿
  "#8CD17D"  # 浅绿
  # 橄榄黄
  # 暗红
  # 紫粉
)

p2<-ggplot(EcE_filter,aes(nhood_annotation, logFC)) +
  geom_quasirandom(size=0.5, color="grey") +
  geom_quasirandom(data=EcE_filter%>% filter(SpatialFDR < 0.1), size=0.7, aes(color=level2_anno)) +
  #geom_point(data= . %>% distinct(organ, nhood_anno, anno_group, mean_logFC), aes(x=nhood_anno, y=mean_logFC), color="black")  +
  facet_grid(level2_anno~., scales="free", space="free_y") +
  coord_flip() +
  scale_color_manual(values=nature_colors) +
  #scale_fill_manual(values=organ_palette) +
  guides(color="none", fill="none") +
  geom_hline(yintercept=0, linetype=2) +
  theme_bw(base_size=14) +
  xlab("") + 
  #ylab("log-Fold Ectopic vs Eutopic") +
  #scale_y_continuous(breaks=seq(-3,3, by=1)) +
  theme(strip.text.y=element_text(angle=0))
ggsave('EcE_withHor_milo_level3.pdf',p2,width = 120,height = 300,units = 'mm',dpi = 600)


OE<- read.csv('milo_withHor/OE_withHormonal_milo_20250605.csv',row.names = 1)
table(OE$nhood_annotation)
OE_filter <- OE[OE$nhood_annotation != 'Mixed',]
OE_filter <- OE_filter[OE_filter$nhood_annotation != 'Neural',]
length(unique(OE_filter$nhood_annotation))
OE_filter$level2_anno = factor(OE_filter$level2_anno,
                                levels =c('EnS','Fibroblast','Perivascular',
                                          'Epithelial','Endothelial','Mesothelial',
                                          'T/NK','B/Plasma','Myeloid'))

p1<-plotDAbeeswarm(OE_filter,group.by = 'level2_anno',alpha = 0.1)
p1
ggsave('OE_withHor_milo_level2.pdf',p1,width = 120,height = 100,units = 'mm',dpi = 600)

nature_colors <- c(
  "#F28E2B",
  "#4E79A7",  # 沉稳蓝 (主色)
  "#59A14F",
  "#B6992D",
  "#FFBE7D",
  "#E15759",
  "#A0CBE8",  # 浅蓝 (辅助色)
  "#D37295",   
  # 浅橙
  # 自然绿
  "#8CD17D"  # 浅绿
  # 橄榄黄
  # 暗红
  # 紫粉
)

p2<-ggplot(OE_filter,aes(nhood_annotation, logFC)) +
  geom_quasirandom(size=0.5, color="grey") +
  geom_quasirandom(data=OE_filter%>% filter(SpatialFDR < 0.1), size=0.7, aes(color=level2_anno)) +
  #geom_point(data= . %>% distinct(organ, nhood_anno, anno_group, mean_logFC), aes(x=nhood_anno, y=mean_logFC), color="black")  +
  facet_grid(level2_anno~., scales="free", space="free_y") +
  coord_flip() +
  scale_color_manual(values=nature_colors) +
  #scale_fill_manual(values=organ_palette) +
  guides(color="none", fill="none") +
  geom_hline(yintercept=0, linetype=2) +
  theme_bw(base_size=14) +
  xlab("") + 
  #ylab("log-Fold Ectopic vs Eutopic") +
  #scale_y_continuous(breaks=seq(-3,3, by=1)) +
  theme(strip.text.y=element_text(angle=0))
p2
ggsave('OE_withHor_milo_level3.pdf',p2,width = 120,height = 300,units = 'mm',dpi = 600)
