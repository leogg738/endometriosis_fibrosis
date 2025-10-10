library(CellChat)
library(Seurat)
library(dplyr)
library(ggalluvial)
library(circlize)
library(stringr)
library(RColorBrewer)
library(ggplot2)
library(pheatmap)
library(cowplot)
library(reshape2)
library(plyr)
library(GGally)
library(patchwork)
library(cowplot)
library(ggpubr)


create_dot_plot <- function(
    data, 
    id_col = "id", 
    feature_col = "features.plot", 
    exp_col = "avg.exp.scaled", 
    pct_col = "pct.exp",
    legend_loc = "right",
    color_low = brewer.pal(n = 5, name = 'Blues')[4],
    color_mid = 'grey90',
    color_high = brewer.pal(n = 5, name = 'Reds')[4],
    size_breaks = c(0, 25, 50, 75, 100),
    legend_title_size = 12,
    legend_text_size = 10,
    axis_text_size = 10,
    axis_text_angle = 90,
    y_position = "right"
) {
  # 创建基础点图
  p <- ggplot(data, aes(
    x = .data[[feature_col]],
    y = .data[[id_col]],
    color = .data[[exp_col]],
    size = .data[[pct_col]]
  )) +
    geom_point() +
    scale_color_gradient2(
      low = color_low,
      high = color_high,
      mid = color_mid,
      name = "Mean expression (zscore)"
    ) +
    scale_size_continuous(
      breaks = size_breaks,
      name = "Fraction of cells"
    ) +
    theme_bw() +
    theme(
      axis.text.x = element_text(
        angle = axis_text_angle,
        vjust = 0.5,
        hjust = 1,
        size = axis_text_size
      ),
      axis.title = element_blank(),
      legend.position = legend_loc,
      legend.margin = margin(),
      legend.key.height = unit(0.4, 'cm'),
      legend.key.width = unit(0.25, 'cm'),
      legend.text = element_text(size = legend_text_size),
      legend.title = element_text(size = legend_title_size)
    )
  
  # 设置y轴位置
  if (y_position == "right") {
    p <- p + scale_y_discrete(position = "right")
  } else if (y_position == "left") {
    p <- p + scale_y_discrete(position = "left")
  }
  
  return(p)
}
CellChatDB <- CellChatDB.human
sce <- schard::h5ad2seurat('HD/ad_OE_CM10enriched_for_cpdb.h5ad')
sce <- NormalizeData(sce)
max(sce@assays$RNA@data)

unique(sce@meta.data$level3_reordered)
sce@meta.data$level3_reordered <- factor(sce@meta.data$level3_reordered,
                                         levels = rev(c("Fib5_PEG3","Fib7_CDKN1A","Fib8","Fib9_HOPX",
                                                    "EC_Venous","EC_Capillary","EC_Arterial",
                                                    "Macrophage_IL1B","Macrophage_LYVE1","Macrophage_ADM",
                                                    "Tem_CD4","Trm_CD4_Th17","Trm/em_CD8_GZMK","Temra_CD8_GNLY","MAIT"
                                                    )))

deg <- read.csv('HD/cellchat/OE')



#################################################
cm10_liana <- read.csv('HD/cellchat/OE_CM10_prop0.05_liana_res.csv',row.names = 1)
cm10_liana <- cm10_liana%>%filter(cellphone_pvals<0.05)
cm10_liana$receptor_complex_a <- str_split(cm10_liana$receptor_complex,pattern = '_',simplify = T)[,1]
cm10_liana$receptor_complex_b <- str_split(cm10_liana$receptor_complex,pattern = '_',simplify = T)[,2]
cm10_liana$log10_pvals <- -log10(cm10_liana$cellphone_pvals+0.0001)

fib_deg <- read.csv('HD/cellchat/fib_sig_markers.csv',row.names = 1)
fib_deg <- fib_deg%>%filter(logfoldchanges>0.5)%>%filter(pvals_adj<0.05)%>%filter(pct_nz_group>0.1)

fib8_deg <- fib_deg%>%filter(group=='Fib8')
fib9_deg <- fib_deg%>%filter(group=='Fib9_HOPX')


cm10_liana_fib8_source <- cm10_liana%>%filter(ligand_complex%in%fib8_deg$names)%>%
  filter(source=='Fib8')%>%filter(!target%in%c('Fib8','Fib9_HOPX','Fib5_PEG3','Fib7_CDKN1A'))
unique(cm10_liana_fib8_source$lr)  
DotPlot(sce%>%subset(level3_reordered%in%c("Fib5_PEG3","Fib7_CDKN1A","Fib8","Fib9_HOPX")),
        features = unique(cm10_liana_fib8_source$ligand_complex),group.by = 'level3_reordered')+RotatedAxis()

fib8_ligand <- c("PLA2G2A",'NAMPT','TNFSF13B','TNFSF14',"TNFSF10",'IGFBP4','DLK1','JAM3','FGF7',
                 'CFH','CXCL2','CXCL3','CXCL8','IL6','CCL26','PLTP','SDC2','SEMA6A')

fib8_ligand <- c('TNFSF13B','TNFSF14',"TNFSF10",'IGFBP4','DLK1','JAM3','FGF7',
                 'CFH','CXCL2','CXCL3','CXCL8','IL6','CCL26')

p1<-DotPlot(sce%>%subset(level3_reordered%in%c("Fib5_PEG3","Fib7_CDKN1A","Fib8","Fib9_HOPX")),
        features = unique(fib8_ligand),group.by = 'level3_reordered')+RotatedAxis();p1
create_dot_plot(p1$data)

cm10_liana_fib8_source <- cm10_liana%>%filter(ligand_complex%in%fib8_ligand)%>%
  filter(source=='Fib8')%>%filter(!target%in%c('Fib8','Fib9_HOPX','Fib5_PEG3','Fib7_CDKN1A'))

DotPlot(sce%>%subset(level3_reordered%in%c("EC_Venous","EC_Capillary","EC_Arterial",
                                           "Macrophage_IL1B","Macrophage_LYVE1","Macrophage_ADM",
                                           "Tem_CD4","Trm_CD4_Th17","Trm/em_CD8_GZMK","Temra_CD8_GNLY","MAIT")),
        features =c(unique(cm10_liana_fib8_source$receptor_complex_a),'ITGB2'),group.by = 'level3_reordered')+RotatedAxis()
fib8_recepor <- c('ITGB1','ITGB2','ITGA5','ITGAM','ITGAV','ITGA4','INSR','HLA-DPB1','ACKR1',
                  'LRP6','NOTCH4','NRP1','FGFR1','ABCA1','NOTCH2','TFRC','NOTCH1','TNFRSF10A',
                  'ADORA2A','TNFRSF10D','CCR6','CD40','CCR1','TNFRSF14','SDC3','TNFRSF10B',
                  'KDR','LTBR','IL6R')
fib8_recepor <- c('HLA-DPB1','TFRC','TNFRSF14','TNFRSF10B','TNFRSF10D','CCR6','LRP6','NOTCH1','NOTCH2','NOTCH4',
                  'ITGB2','ITGB1','FGFR1','ITGAM','ACKR1','KDR','IL6R','CCR1')

p2<-DotPlot(sce%>%subset(level3_reordered%in%c("EC_Venous","EC_Capillary","EC_Arterial",
                                           "Macrophage_IL1B","Macrophage_LYVE1","Macrophage_ADM",
                                           "Tem_CD4","Trm_CD4_Th17","Trm/em_CD8_GZMK","Temra_CD8_GNLY","MAIT")),
        features =unique(fib8_recepor),group.by = 'level3_reordered')+RotatedAxis();p2

cm10_liana_fib8_source <- cm10_liana%>%filter(ligand_complex%in%fib8_ligand)%>%
  filter(source=='Fib8')%>%filter(!target%in%c('Fib8','Fib9_HOPX','Fib5_PEG3','Fib7_CDKN1A'))%>%
  filter(receptor_complex_a%in%fib8_recepor|receptor_complex_b%in%fib8_recepor)

LR_sec  <- cm10_liana_fib8_source%>%distinct(lr)
LR_sec $ligand <- str_split(LR_sec $lr,pattern = "&",simplify = T)[,1]
LR_sec $receptor <- str_split(LR_sec $lr,pattern = "&",simplify = T)[,2]
LR_sec $receptor_a <- str_split(LR_sec $receptor,pattern = "_",simplify = T)[,1]
LR_sec $receptor_b <- str_split(LR_sec $receptor,pattern = "_",simplify = T)[,2]
LR_sec_a <- LR_sec[,c('ligand','receptor_a')]%>%
  distinct(ligand, receptor_a, .keep_all = FALSE)
LR_sec_b <- LR_sec[,c('ligand','receptor_b')]%>%filter(receptor_b!='')%>%
  distinct(ligand, receptor_b, .keep_all = FALSE)
colnames(LR_sec_a)[2]<-'receptor'
colnames(LR_sec_b)[2]<-'receptor'
LR_sec <- rbind(LR_sec_a,LR_sec_b)
LR_sec <- LR_sec%>%distinct(ligand, receptor, .keep_all = FALSE)


unique(LR_sec $ligand)
unique(LR_sec$receptor)

LR_sec  <-LR_sec [order(LR_sec$ligand),]
rownames(LR_sec) <-NULL

receptor <- unique(LR_sec $receptor)
receptor
LR_sec $Target <- LR_sec $receptor
for (i in 1:length(receptor)){
  LR_sec [, "receptor"][LR_sec [, "receptor"]==receptor[i]] = i
}
ligand <- unique(LR_sec $ligand)
LR_sec $source <- LR_sec $ligand

for (i in 1:length(ligand)){
  LR_sec [, "ligand"][LR_sec [, "ligand"]==ligand[i]] = i
}


LR_sec$ligand <- factor(LR_sec$ligand, levels = c(1:length(unique(LR_sec$ligand))))
LR_sec$receptor <- factor(LR_sec$receptor, levels = c(1:length(unique(LR_sec$receptor))))

p1 <- LR_sec %>%
  ggparcoord(
    columns = 1:2, #需要连线的列
    #groupColumn = 3, #分组的列
    showPoints = F, #不显示点
    alphaLines = 0.6,scale="globalminmax")+#更紧凑
  annotate('text', x = 2,
           y = c(1:length(unique(LR_sec$Target))) ,
           label = unique(LR_sec$Target),size=2 ,hjust=0)+
  annotate('text', x = 1,
           y = c(1:length(unique(LR_sec$source))) ,
           label = unique(LR_sec$source),size=2 ,hjust=1)+
  theme(legend.position = 'none')+
  theme(plot.margin = margin(t = 0,  # 顶部边缘距离
                             r = 0,  # 右边边缘距离
                             b = 0,  # 底部边缘距离
                             l = 0,  # 左边边缘距离
                             unit = "cm"))+
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        panel.background = element_blank(),
        legend.position = 'none',
        axis.title = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_blank())
p1
ggsave('HD/cellchat/fib9_ligand_linelink.pdf',p1,width = 100,height = 300,units = 'mm')


fib8_ligand <- c('CCL26','CFH','JAM3','CXCL2','CXCL3','CXCL8','DLK1','FGF7','IL6','TNFSF10','TNFSF13B','TNFSF14')
p2<-DotPlot(sce%>%subset(level3_reordered%in%c("Fib5_PEG3","Fib7_CDKN1A","Fib8","Fib9_HOPX")),
            features = fib8_ligand,group.by = 'level3_reordered')+RotatedAxis();p2

p222<-create_dot_plot(p2$data);p222

fib8_receptor <- c('CCR1','ITGAM','ITGB1','ITGB2','ACKR1','KDR','NOTCH1','NOTCH2','NOTCH4','FGFR1','IL6R',
                   'TNFRSF10B','TNFRSF10D','CCR6','TNFRSF14','TFRC','HLA-DPB1')
p3<-DotPlot(sce%>%subset(level3_reordered%in%c("EC_Venous","EC_Capillary","EC_Arterial",
                                               "Macrophage_IL1B","Macrophage_LYVE1","Macrophage_ADM",
                                               "Tem_CD4","Trm_CD4_Th17","Trm/em_CD8_GZMK","Temra_CD8_GNLY","MAIT")),
            features = fib8_receptor,group.by = 'level3_reordered')+RotatedAxis();p3

p333<-create_dot_plot(p3$data);p333

P1<-p222+p333+plot_layout(heights  = c(1,2.5))
ggarrange(p22, p33, common.legend = TRUE, legend="right")
ggsave('HD/cellchat/fib8_ligand_all.pdf',p22+p33+plot_layout(widths = c(1,2.2)),width = 220,height = 120,units = 'mm')

###fib8_receptor####
cm10_liana_fib8_target <- cm10_liana%>%
  filter(receptor_complex_a%in%fib8_deg$names|receptor_complex_b%in%fib8_deg$names)%>%
  filter(target=='Fib8')%>%filter(!source%in%c('Fib8','Fib9_HOPX','Fib5_PEG3','Fib7_CDKN1A'))
DotPlot(sce%>%subset(level3_reordered%in%c("Fib5_PEG3","Fib7_CDKN1A","Fib8","Fib9_HOPX")),
        features = unique(c(cm10_liana_fib8_target$receptor_complex_a,
                            cm10_liana_fib8_target$receptor_complex_b)),
        group.by = 'level3_reordered')+RotatedAxis()


fib8_recepor <- c('CD63','SDC2','ENG','IL1R1','RAMP1','CD74','OSMR')
DotPlot(sce%>%subset(level3_reordered%in%c("Fib5_PEG3","Fib7_CDKN1A","Fib8","Fib9_HOPX")),
        features = fib8_recepor,group.by = 'level3_reordered')+RotatedAxis()
cm10_liana_fib8_target <- cm10_liana%>%
  filter(receptor_complex_a%in%fib8_recepor|receptor_complex_b%in%fib8_recepor)%>%
  filter(target=='Fib8')%>%filter(!source%in%c('Fib8','Fib9_HOPX','Fib5_PEG3','Fib7_CDKN1A'))
DotPlot(sce%>%subset(level3_reordered%in%c("EC_Venous","EC_Capillary","EC_Arterial",
                                           "Macrophage_IL1B","Macrophage_LYVE1","Macrophage_ADM",
                                           "Tem_CD4","Trm_CD4_Th17","Trm/em_CD8_GZMK","Temra_CD8_GNLY","MAIT")),
        features = unique(cm10_liana_fib8_target$ligand_complex),group.by = 'level3_reordered')+RotatedAxis()
fib8_ligand <- c('TIMP1','CXCL8','SPARC','FN1','IL1B','APOE','ADM','APP','TNFSF13',
                 'BMP2','IL1A','OSM','INHBA')

cm10_liana_fib8_target <- cm10_liana%>%
  filter(ligand_complex%in%fib8_ligand)%>%
  filter(receptor_complex_a%in%fib8_recepor|receptor_complex_b%in%fib8_recepor)%>%
  filter(target=='Fib8')%>%filter(!source%in%c('Fib8','Fib9_HOPX','Fib5_PEG3','Fib7_CDKN1A'))



LR_sec  <- cm10_liana_fib8_target%>%distinct(lr)
LR_sec $ligand <- str_split(LR_sec $lr,pattern = "&",simplify = T)[,1]
LR_sec $receptor <- str_split(LR_sec $lr,pattern = "&",simplify = T)[,2]
unique(LR_sec $ligand)
fib8_ligand_order <- rev(c('IL1A','IL1B','CXCL8','OSM','APP','TNFSF13','ADM','INHBA',
                       'TIMP1','SPARC','FN1','APOE','TGFB1','FGF2','BMP2'))
LR_sec  <-LR_sec [order(match(LR_sec $ligand,fib8_ligand_order)),]
rownames(LR_sec ) <-NULL

receptor <- unique(LR_sec $receptor)
receptor
LR_sec $Target <- LR_sec $receptor
for (i in 1:length(receptor)){
  LR_sec [, "receptor"][LR_sec [, "receptor"]==receptor[i]] = i
}
ligand <- unique(LR_sec $ligand)
LR_sec $source <- LR_sec $ligand

for (i in 1:length(ligand)){
  LR_sec [, "ligand"][LR_sec [, "ligand"]==ligand[i]] = i
}


LR_sec$ligand <- factor(LR_sec$ligand, levels = c(1:length(unique(LR_sec$ligand))))
LR_sec$receptor <- factor(LR_sec$receptor, levels = c(1:length(unique(LR_sec$receptor))))

p1 <- LR_sec %>%
  ggparcoord(
    columns = 2:3, #需要连线的列
    #groupColumn = 3, #分组的列
    showPoints = F, #不显示点
    alphaLines = 0.6,scale="globalminmax")+#更紧凑
  annotate('text', x = 2,
           y = c(1:length(unique(LR_sec$Target))) ,
           label = unique(LR_sec$Target),size=2 ,hjust=0)+
  annotate('text', x = 1,
           y = c(1:length(unique(LR_sec$source))) ,
           label = unique(LR_sec$source),size=2 ,hjust=1)+
  theme(legend.position = 'none')+
  theme(plot.margin = margin(t = 0,  # 顶部边缘距离
                             r = 0,  # 右边边缘距离
                             b = 0,  # 底部边缘距离
                             l = 0,  # 左边边缘距离
                             unit = "cm"))+
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        panel.background = element_blank(),
        legend.position = 'none',
        axis.title = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_blank())
p1

fib8_ligand <- c('IL1A','IL1B','OSM','CXCL8','FN1','APOE','TNFSF13','APP','ADM','INHBA','SPARC','BMP2','TIMP1')
p2<-DotPlot(sce%>%subset(level3_reordered%in%c("EC_Venous","EC_Capillary","EC_Arterial",
                                               "Macrophage_IL1B","Macrophage_LYVE1","Macrophage_ADM",
                                               "Tem_CD4","Trm_CD4_Th17","Trm/em_CD8_GZMK","Temra_CD8_GNLY","MAIT")),
            features = fib8_ligand,group.by = 'level3_reordered')+RotatedAxis();p2

p22<-create_dot_plot(p2$data);p22

fib8_receptor <- c('IL1R1','OSMR','SDC2','CD74','RAMP1','ENG','CD63')
p3<-DotPlot(sce%>%subset(level3_reordered%in%c("Fib5_PEG3","Fib7_CDKN1A","Fib8","Fib9_HOPX")),
            features = fib8_receptor,group.by = 'level3_reordered')+RotatedAxis();p3

p33<-create_dot_plot(p3$data);p33

P2<-p33+p22+plot_layout(heights = c(1,2.5))

p222+p33+p333+p22+plot_layout(widths = c(1,1),heights = c(1,2.5))
ggsave('HD/cellchat/fib8_lr_all_all.pdf',p,width = 240,height = 220,units = 'mm')

ggarrange(p22, p33, common.legend = TRUE, legend="right")

p222+p333+p33+p22+plot_layout(widths = c(1,2.2),heights = c(6,5))
ggsave('HD/cellchat/fib8_lr_all.pdf',p222+p333+p33+p22+plot_layout(widths = c(1,2.2),heights = c(6,5)),width = 240,height = 220,units = 'mm')

#############fib9##############
cm10_liana_fib9_source <- cm10_liana%>%filter(ligand_complex%in%fib9_deg$names)%>%
  filter(source=='Fib9_HOPX')%>%filter(!target%in%c('Fib8','Fib9_HOPX','Fib5_PEG3','Fib7_CDKN1A'))
unique(cm10_liana_fib9_source$lr)  
DotPlot(sce%>%subset(level3_reordered%in%c("Fib5_PEG3","Fib7_CDKN1A","Fib8","Fib9_HOPX")),
        features = unique(cm10_liana_fib9_source$ligand_complex),group.by = 'level3_reordered')+
  theme_bw(base_size = 8)+
  RotatedAxis()

fib9_ligand <- unique(cm10_liana_fib9_source$ligand_complex)
fib9_ligand <- fib9_ligand[fib9_ligand%in%deg$X]
fib9_ligand
fib9_ligand <- c('TIMP1','COL10A1','COL8A1','RARRES1','RARRES2','CTHRC1','SEMA3C','FAM3C')
p1<-DotPlot(sce%>%subset(level3_reordered%in%c("Fib5_PEG3","Fib7_CDKN1A","Fib8","Fib9_HOPX")),
            features = unique(fib9_ligand),group.by = 'level3_reordered')+RotatedAxis();p1
pp <- p1$data[order(p1$data$features.plot),]
create_dot_plot(pp)

cm10_liana_fib9_source <- cm10_liana%>%filter(ligand_complex%in%fib9_ligand)%>%
  filter(source=='Fib9_HOPX')%>%filter(!target%in%c('Fib8','Fib9_HOPX','Fib5_PEG3','Fib7_CDKN1A'))

p1<-DotPlot(sce%>%subset(level3_reordered%in%c("EC_Venous","EC_Capillary","EC_Arterial",
                                           "Macrophage_IL1B","Macrophage_LYVE1","Macrophage_ADM",
                                           "Tem_CD4","Trm_CD4_Th17","Trm/em_CD8_GZMK","Temra_CD8_GNLY","MAIT")),
        features =unique(c(cm10_liana_fib9_source$receptor_complex_a,
                    cm10_liana_fib9_source$receptor_complex_b)),group.by = 'level3_reordered')+
  theme_bw(base_size = 8)+
  RotatedAxis();p1
fib9_receptor <- unique(c(cm10_liana_fib9_source$receptor_complex_a,
                          cm10_liana_fib9_source$receptor_complex_b))
fib9_receptor <- fib9_receptor[!fib9_receptor %in% fib8_recepor_order]
fib9_receptor <- fib9_receptor[!fib9_receptor %in% 
                                 c('','DPP4','CMKLR1','CD47','SDC2','SELL','TNFRSF11B',
                                   'ADRB2','EGFR','TLR1','IL17RC','NT5E','FZD8','FZD5','ITGA8',
                                   'CADM1','TSPAN17','EPHA3','ITGB7','ITGB8','ITGB3','PLXNA1',
                                   'PLXNA3','ITGA10','ITGA2')]
p1<-DotPlot(sce%>%subset(level3_reordered%in%c("EC_Venous","EC_Capillary","EC_Arterial",
                                               "Macrophage_IL1B","Macrophage_LYVE1","Macrophage_ADM",
                                               "Tem_CD4","Trm_CD4_Th17","Trm/em_CD8_GZMK","Temra_CD8_GNLY","MAIT")),
            features =fib9_receptor,group.by = 'level3_reordered')+
  theme_bw(base_size = 8)+
  RotatedAxis();p1

create_dot_plot(p1$data)

cm10_liana_fib9_source <- cm10_liana%>%filter(ligand_complex%in%fib9_ligand)%>%
  filter(source%in%c('Fib9_HOPX'))%>%filter(!target%in%c('Fib8','Fib9_HOPX','Fib5_PEG3','Fib7_CDKN1A'))%>%
  filter(receptor_complex_a%in%fib9_receptor|receptor_complex_b%in%fib9_receptor)

unique(cm10_liana_fib9_source$ligand_complex)

LR_sec  <- cm10_liana_fib9_source%>%distinct(lr)
LR_sec $ligand <- str_split(LR_sec $lr,pattern = "&",simplify = T)[,1]
LR_sec $receptor <- str_split(LR_sec $lr,pattern = "&",simplify = T)[,2]
LR_sec $receptor_a <- str_split(LR_sec $receptor,pattern = "_",simplify = T)[,1]
LR_sec $receptor_b <- str_split(LR_sec $receptor,pattern = "_",simplify = T)[,2]
LR_sec_a <- LR_sec[,c('ligand','receptor_a')]%>%
  distinct(ligand, receptor_a, .keep_all = FALSE)
LR_sec_b <- LR_sec[,c('ligand','receptor_b')]%>%filter(receptor_b!='')%>%
  distinct(ligand, receptor_b, .keep_all = FALSE)
colnames(LR_sec_a)[2]<-'receptor'
colnames(LR_sec_b)[2]<-'receptor'
LR_sec <- rbind(LR_sec_a,LR_sec_b)
LR_sec <- LR_sec%>%distinct(ligand, receptor, .keep_all = FALSE)


unique(LR_sec $ligand)
unique(LR_sec$receptor)
fib9_ligand_order <- rev(c('IL1A','IL1B','CXCL8','OSM','APP','TNFSF13','ADM','INHBA',
                           'TIMP1','SPARC','FN1','APOE','TGFB1','FGF2','BMP2'))
LR_sec  <-LR_sec [order(LR_sec$ligand),]
rownames(LR_sec ) <-NULL

receptor <- unique(LR_sec $receptor)
receptor
LR_sec $Target <- LR_sec $receptor
for (i in 1:length(receptor)){
  LR_sec [, "receptor"][LR_sec [, "receptor"]==receptor[i]] = i
}
ligand <- unique(LR_sec $ligand)
LR_sec $source <- LR_sec $ligand

for (i in 1:length(ligand)){
  LR_sec [, "ligand"][LR_sec [, "ligand"]==ligand[i]] = i
}


LR_sec$ligand <- factor(LR_sec$ligand, levels = c(1:length(unique(LR_sec$ligand))))
LR_sec$receptor <- factor(LR_sec$receptor, levels = c(1:length(unique(LR_sec$receptor))))

p1 <- LR_sec %>%
  ggparcoord(
    columns = 1:2, #需要连线的列
    #groupColumn = 3, #分组的列
    showPoints = F, #不显示点
    alphaLines = 0.6,scale="globalminmax")+#更紧凑
  annotate('text', x = 2,
           y = c(1:length(unique(LR_sec$Target))) ,
           label = unique(LR_sec$Target),size=2 ,hjust=0)+
  annotate('text', x = 1,
           y = c(1:length(unique(LR_sec$source))) ,
           label = unique(LR_sec$source),size=2 ,hjust=1)+
  theme(legend.position = 'none')+
  theme(plot.margin = margin(t = 0,  # 顶部边缘距离
                             r = 0,  # 右边边缘距离
                             b = 0,  # 底部边缘距离
                             l = 0,  # 左边边缘距离
                             unit = "cm"))+
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        panel.background = element_blank(),
        legend.position = 'none',
        axis.title = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_blank())
p1
ggsave('HD/cellchat/fib9_ligand_linelink.pdf',p1,width = 100,height = 300,units = 'mm')
LR_sec

p2<-DotPlot(sce%>%subset(level3_reordered%in%c("Fib5_PEG3","Fib7_CDKN1A","Fib8","Fib9_HOPX")),
            features = unique(LR_sec$source),group.by = 'level3_reordered')+RotatedAxis();p2

pp22<-create_dot_plot(p2$data);pp22
ggsave('HD/cellchat/fib9_ligand_ligand.pdf',p2,width = 80,height = 130,units = 'mm')

p3<-DotPlot(sce%>%subset(level3_reordered%in%c("EC_Venous","EC_Capillary","EC_Arterial",
                                               "Macrophage_IL1B","Macrophage_LYVE1","Macrophage_ADM",
                                               "Tem_CD4","Trm_CD4_Th17","Trm/em_CD8_GZMK","Temra_CD8_GNLY","MAIT")),
            features = unique(LR_sec$Target),group.by = 'level3_reordered')+RotatedAxis();p3

pp33<-create_dot_plot(p3$data);pp33

p22+p33+plot_layout(widths = c(1,2))
ggarrange(p22, p33, common.legend = TRUE, legend="right")
ggsave('HD/cellchat/fib9_ligand_all.pdf',p22+p33+plot_layout(widths = c(1,2.2)),width = 220,height = 120,units = 'mm')



############fib9_receptor#################
cm10_liana_fib9_target <- cm10_liana%>%
  filter(receptor_complex_a%in%fib9_deg$names|receptor_complex_b%in%fib9_deg$names)%>%
  filter(receptor_complex_a%in%deg$X|receptor_complex_b%in%deg$X)%>%
  filter(target=='Fib9_HOPX')%>%filter(!source%in%c('Fib8','Fib9_HOPX','Fib5_PEG3','Fib7_CDKN1A'))
unique(cm10_liana_fib9_target$lr) 
DotPlot(sce%>%subset(level3_reordered%in%c("Fib5_PEG3","Fib7_CDKN1A","Fib8","Fib9_HOPX")),
        features = unique(c(cm10_liana_fib9_target$receptor_complex_a,
                            cm10_liana_fib9_target$receptor_complex_b)),
        group.by = 'level3_reordered')+RotatedAxis()

fib9_receptor <- c('CD9','PTGER2','LY96','FAP','ITGB1','ITGA5')
cm10_liana_fib9_target <- cm10_liana%>%
  filter(receptor_complex_a%in%fib9_receptor|receptor_complex_b%in%fib9_receptor)%>%
  filter(target=='Fib9_HOPX')%>%filter(!source%in%c('Fib8','Fib9_HOPX','Fib5_PEG3','Fib7_CDKN1A'))
DotPlot(sce%>%subset(level3_reordered%in%c("EC_Venous","EC_Capillary","EC_Arterial",
                                           "Macrophage_IL1B","Macrophage_LYVE1","Macrophage_ADM",
                                           "Tem_CD4","Trm_CD4_Th17","Trm/em_CD8_GZMK","Temra_CD8_GNLY","MAIT")),
        features = unique(cm10_liana_fib9_target$ligand_complex),group.by = 'level3_reordered')+RotatedAxis()

fib9_ligand <- c('IL16','APP','BGN','PAM','SPP1','VCAN','ADAM9','CD40LG','ICAM4','TGFB1','VCAN')
cm10_liana_fib9_target <- cm10_liana%>%
  filter(receptor_complex_a%in%fib9_receptor|receptor_complex_b%in%fib9_receptor)%>%
  filter(ligand_complex%in%fib9_ligand)%>%
  filter(target=='Fib9_HOPX')%>%filter(!source%in%c('Fib8','Fib9_HOPX','Fib5_PEG3','Fib7_CDKN1A'))

LR_sec  <- cm10_liana_fib9_target%>%distinct(lr)
LR_sec $ligand <- str_split(LR_sec $lr,pattern = "&",simplify = T)[,1]
LR_sec $receptor <- str_split(LR_sec $lr,pattern = "&",simplify = T)[,2]
LR_sec $receptor_a <- str_split(LR_sec $receptor,pattern = "_",simplify = T)[,1]
LR_sec $receptor_b <- str_split(LR_sec $receptor,pattern = "_",simplify = T)[,2]
LR_sec_a <- LR_sec[,c('ligand','receptor_a')]%>%
  distinct(ligand, receptor_a, .keep_all = FALSE)
LR_sec_b <- LR_sec[,c('ligand','receptor_b')]%>%filter(receptor_b!='')%>%
  distinct(ligand, receptor_b, .keep_all = FALSE)
colnames(LR_sec_a)[2]<-'receptor'
colnames(LR_sec_b)[2]<-'receptor'
LR_sec <- rbind(LR_sec_a,LR_sec_b)
LR_sec <- LR_sec%>%distinct(ligand, receptor, .keep_all = FALSE)


unique(LR_sec $ligand)
unique(LR_sec$receptor)

LR_sec  <-LR_sec [order(LR_sec$receptor),]
rownames(LR_sec ) <-NULL

receptor <- unique(LR_sec $receptor)
receptor
LR_sec $Target <- LR_sec $receptor
for (i in 1:length(receptor)){
  LR_sec [, "receptor"][LR_sec [, "receptor"]==receptor[i]] = i
}
ligand <- unique(LR_sec $ligand)
LR_sec $source <- LR_sec $ligand

for (i in 1:length(ligand)){
  LR_sec [, "ligand"][LR_sec [, "ligand"]==ligand[i]] = i
}


LR_sec$ligand <- factor(LR_sec$ligand, levels = c(1:length(unique(LR_sec$ligand))))
LR_sec$receptor <- factor(LR_sec$receptor, levels = c(1:length(unique(LR_sec$receptor))))

p1 <- LR_sec %>%
  ggparcoord(
    columns = 1:2, #需要连线的列
    #groupColumn = 3, #分组的列
    showPoints = F, #不显示点
    alphaLines = 0.6,scale="globalminmax")+#更紧凑
  annotate('text', x = 2,
           y = c(1:length(unique(LR_sec$Target))) ,
           label = unique(LR_sec$Target),size=2 ,hjust=0)+
  annotate('text', x = 1,
           y = c(1:length(unique(LR_sec$source))) ,
           label = unique(LR_sec$source),size=2 ,hjust=1)+
  theme(legend.position = 'none')+
  theme(plot.margin = margin(t = 0,  # 顶部边缘距离
                             r = 0,  # 右边边缘距离
                             b = 0,  # 底部边缘距离
                             l = 0,  # 左边边缘距离
                             unit = "cm"))+
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        panel.background = element_blank(),
        legend.position = 'none',
        axis.title = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_blank())
p1
ggsave('HD/cellchat/fib9_ligand_linelink.pdf',p1,width = 100,height = 300,units = 'mm')
LR_sec

fib9_receptor <- c('CD9','ITGA5','ITGB1','ITGA8','ITGAV','PTGER2','LY96','FAP')
p2<-DotPlot(sce%>%subset(level3_reordered%in%c("Fib5_PEG3","Fib7_CDKN1A","Fib8","Fib9_HOPX")),
            features = fib9_receptor,group.by = 'level3_reordered')+RotatedAxis();p2

pp222<-create_dot_plot(p2$data);pp222
ggsave('HD/cellchat/fib9_ligand_ligand.pdf',p2,width = 80,height = 130,units = 'mm')

fib9_ligand <- c('IL16','CD40LG','SPP1','VCAN','TGFB1','ADAM9','ICAM4','APP','BGN','PAM')
p3<-DotPlot(sce%>%subset(level3_reordered%in%c("EC_Venous","EC_Capillary","EC_Arterial",
                                               "Macrophage_IL1B","Macrophage_LYVE1","Macrophage_ADM",
                                               "Tem_CD4","Trm_CD4_Th17","Trm/em_CD8_GZMK","Temra_CD8_GNLY","MAIT")),
            features = fib9_ligand,group.by = 'level3_reordered')+RotatedAxis();p3

pp333<-create_dot_plot(p3$data);p333

p22+p33+plot_layout(widths = c(1,2.2))
ggarrange(p22, p33, common.legend = TRUE, legend="right")
ggsave('HD/cellchat/fib9_receptor_all.pdf',p22+p33+plot_layout(widths = c(1,2.2)),width = 220,height = 100,units = 'mm')

P_final <-p222+p33+pp22+pp222+p333+p22+pp33+pp333+plot_layout(widths = c(1,1,1,1),heights = c(1,2.5))
ggsave('HD/cellchat/CM10_lr_all.pdf',P_final,width = 650,height =150,units = 'mm')
cm10_liana_lr_plot <- rbind(list(cm10_liana_fib8_source,cm10_liana_fib8_target,cm10_liana_fib9_source,cm10_liana_fib9_target))
write.csv(cm10_liana_lr_plot,'HD/cellchat/cm10_liana_lr_plot.csv')


gene = ['CXCL1','CXCL2','CXCL3','CXCL6','CXCL8','CXCL12','CXCL14','CXCL16',
        'CCL2','CCL11','CCL26','VEGFA','VEGFB','CSF1',]
################################################################
cellchat <- createCellChat(object = sce@assays$RNA@data, 
                           meta = sce@meta.data, 
                           group.by = "level3_reordered")

groupSize <- as.numeric(table(cellchat@idents)) 
cellchat@DB <- CellChatDB

cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

cellchat <- projectData(cellchat, PPI.human)
cellchat <- computeCommunProb(cellchat, raw.use = TRUE, type = "truncatedMean", trim = 0.05)

cellchat <- filterCommunication(cellchat, min.cells = 10)
df.net <- subsetCommunication(cellchat)
de.netP<- subsetCommunication(cellchat,slot.name = 'netP')

cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
saveRDS(cellchat,'HD/cellchat/OE_CM10_cellchat.rds')

cellchat <- readRDS('HD/cellchat/OE_CM10_cellchat.rds')

par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")

cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing", width = 10, height = 20, font.size = 6)
ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming", width = 10, height = 20, font.size = 6)
ht1 + ht2

gg1 <- netAnalysis_signalingRole_scatter(cellchat,color.use = c('#cbae90','#daf5db','#7291ad','#629fbe',
                                                                '#2a4757','#845e99','#f96d6c',
                                                                '#476626','#a3ef01','#8ed8cf',
                                                                '#7f07ec','#1c083e','#2744c0','#5e0930','#20b595'))
gg1

cellchat@netP$pathways
pathways.show <- c("CXCL")
par(mfrow=c(1,2))
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle")
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle",label.edge= T)

netVisual_chord_gene <- function(object, slot.name = "net", color.use = NULL,
                                 signaling = NULL, pairLR.use = NULL, net = NULL,
                                 sources.use = NULL, targets.use = NULL,
                                 lab.cex = 0.8,small.gap = 1, big.gap = 10, annotationTrackHeight = c(0.03),
                                 link.visible = TRUE, scale = FALSE, directional = 1, link.target.prop = TRUE, reduce = -1,
                                 transparency = 0.4, link.border = NA,
                                 title.name = NULL, legend.pos.x = 20, legend.pos.y = 20, show.legend = TRUE,
                                 thresh = 0.05,
                                 ...){
  if (!is.null(pairLR.use)) {
    if (!is.data.frame(pairLR.use)) {
      stop("pairLR.use should be a data frame with a signle column named either 'interaction_name' or 'pathway_name' ")
    } else if ("pathway_name" %in% colnames(pairLR.use)) {
      message("slot.name is set to be 'netP' when pairLR.use contains signaling pathways")
      slot.name = "netP"
    }
  }
  
  if (!is.null(pairLR.use) & !is.null(signaling)) {
    stop("Please do not assign values to 'signaling' when using 'pairLR.use'")
  }
  
  if (is.null(net)) {
    prob <- slot(object, "net")$prob
    pval <- slot(object, "net")$pval
    prob[pval > thresh] <- 0
    net <- reshape2::melt(prob, value.name = "prob")
    colnames(net)[1:3] <- c("source","target","interaction_name")
    
    pairLR = dplyr::select(object@LR$LRsig, c("interaction_name_2", "pathway_name",  "ligand",  "receptor" ,"annotation","evidence"))
    idx <- match(net$interaction_name, rownames(pairLR))
    temp <- pairLR[idx,]
    net <- cbind(net, temp)
  }
  
  if (!is.null(signaling)) {
    pairLR.use <- data.frame()
    for (i in 1:length(signaling)) {
      pairLR.use.i <- searchPair(signaling = signaling[i], pairLR.use = object@LR$LRsig, key = "pathway_name", matching.exact = T, pair.only = T)
      pairLR.use <- rbind(pairLR.use, pairLR.use.i)
    }
  }
  
  if (!is.null(pairLR.use)){
    if ("interaction_name" %in% colnames(pairLR.use)) {
      net <- subset(net,interaction_name %in% pairLR.use$interaction_name)
    } else if ("pathway_name" %in% colnames(pairLR.use)) {
      net <- subset(net, pathway_name %in% as.character(pairLR.use$pathway_name))
    }
  }
  
  if (slot.name == "netP") {
    net <- dplyr::select(net, c("source","target","pathway_name","prob"))
    net$source_target <- paste(net$source, net$target, sep = "sourceTotarget")
    net <- net %>% dplyr::group_by(source_target, pathway_name) %>% dplyr::summarize(prob = sum(prob))
    a <- stringr::str_split(net$source_target, "sourceTotarget", simplify = T)
    net$source <- as.character(a[, 1])
    net$target <- as.character(a[, 2])
    net$ligand <- net$pathway_name
    net$receptor <- " "
  }
  
  # keep the interactions associated with sources and targets of interest
  if (!is.null(sources.use)){
    if (is.numeric(sources.use)) {
      sources.use <- levels(object@idents)[sources.use]
    }
    net <- subset(net, source %in% sources.use)
  } else {
    sources.use <- levels(object@idents)
  }
  if (!is.null(targets.use)){
    if (is.numeric(targets.use)) {
      targets.use <- levels(object@idents)[targets.use]
    }
    net <- subset(net, target %in% targets.use)
  } else {
    targets.use <- levels(object@idents)
  }
  # remove the interactions with zero values
  df <- subset(net, prob > 0)
  
  if (nrow(df) == 0) {
    stop("No signaling links are inferred! ")
  }
  
  if (length(unique(net$ligand)) == 1) {
    message("You may try the function `netVisual_chord_cell` for visualizing individual signaling pathway")
  }
  
  df$id <- 1:nrow(df)
  # deal with duplicated sector names
  ligand.uni <- unique(df$ligand)
  for (i in 1:length(ligand.uni)) {
    df.i <- df[df$ligand == ligand.uni[i], ]
    source.uni <- unique(df.i$source)
    for (j in 1:length(source.uni)) {
      df.i.j <- df.i[df.i$source == source.uni[j], ]
      df.i.j$ligand <- paste0(df.i.j$ligand, paste(rep(' ',j-1),collapse = ''))
      df$ligand[df$id %in% df.i.j$id] <- df.i.j$ligand
    }
  }
  receptor.uni <- unique(df$receptor)
  for (i in 1:length(receptor.uni)) {
    df.i <- df[df$receptor == receptor.uni[i], ]
    target.uni <- unique(df.i$target)
    for (j in 1:length(target.uni)) {
      df.i.j <- df.i[df.i$target == target.uni[j], ]
      df.i.j$receptor <- paste0(df.i.j$receptor, paste(rep(' ',j-1),collapse = ''))
      df$receptor[df$id %in% df.i.j$id] <- df.i.j$receptor
    }
  }
  
  cell.order.sources <- levels(object@idents)[levels(object@idents) %in% sources.use]
  cell.order.targets <- levels(object@idents)[levels(object@idents) %in% targets.use]
  
  df$source <- factor(df$source, levels = cell.order.sources)
  df$target <- factor(df$target, levels = cell.order.targets)
  # df.ordered.source <- df[with(df, order(source, target, -prob)), ]
  # df.ordered.target <- df[with(df, order(target, source, -prob)), ]
  df.ordered.source <- df[with(df, order(source, -prob)), ]
  df.ordered.target <- df[with(df, order(target, -prob)), ]
  
  order.source <- unique(df.ordered.source[ ,c('ligand','source')])
  order.target <- unique(df.ordered.target[ ,c('receptor','target')])
  
  # define sector order
  order.sector <- c(order.source$ligand, order.target$receptor)
  
  # define cell type color
  if (is.null(color.use)){
    color.use = scPalette(nlevels(object@idents))
    names(color.use) <- levels(object@idents)
    color.use <- color.use[levels(object@idents) %in% as.character(union(df$source,df$target))]
  } else if (is.null(names(color.use))) {
    names(color.use) <- levels(object@idents)
    color.use <- color.use[levels(object@idents) %in% as.character(union(df$source,df$target))]
  }
  
  # define edge color
  edge.color <- color.use[as.character(df.ordered.source$source)]
  names(edge.color) <- as.character(df.ordered.source$source)
  
  # define grid colors
  grid.col.ligand <- color.use[as.character(order.source$source)]
  names(grid.col.ligand) <- as.character(order.source$source)
  grid.col.receptor <- color.use[as.character(order.target$target)]
  names(grid.col.receptor) <- as.character(order.target$target)
  grid.col <- c(as.character(grid.col.ligand), as.character(grid.col.receptor))
  names(grid.col) <- order.sector
  
  df.plot <- df.ordered.source[ ,c('ligand','receptor','prob')]
  
  if (directional == 2) {
    link.arr.type = "triangle"
  } else {
    link.arr.type = "big.arrow"
  }
  circos.clear()
  chordDiagram(df.plot,
               order = order.sector,
               col = edge.color,
               grid.col = grid.col,
               transparency = transparency,
               link.border = link.border,
               directional = directional,
               direction.type = c("diffHeight","arrows"),
               link.arr.type = link.arr.type,
               annotationTrack = "grid",
               annotationTrackHeight = annotationTrackHeight,
               preAllocateTracks = list(track.height = max(strwidth(order.sector))),
               small.gap = small.gap,
               big.gap = big.gap,
               link.visible = link.visible,
               scale = scale,
               link.target.prop = link.target.prop,
               reduce = reduce,
               ...)
  
  circos.track(track.index = 1, panel.fun = function(x, y) {
    xlim = get.cell.meta.data("xlim")
    xplot = get.cell.meta.data("xplot")
    ylim = get.cell.meta.data("ylim")
    sector.name = get.cell.meta.data("sector.index")
    circos.text(mean(xlim), ylim[1], sector.name, facing = "bending", niceFacing = TRUE, adj=c(0.5,0.01),cex = lab.cex)
  }, bg.border = NA)
  
  
  # https://jokergoo.github.io/circlize_book/book/legends.html
  if (show.legend) {
    lgd <- ComplexHeatmap::Legend(at = names(color.use), type = "grid", legend_gp = grid::gpar(fill = color.use), title = "Cell State")
    ComplexHeatmap::draw(lgd, x = unit(1, "npc")-unit(legend.pos.x, "mm"), y = unit(legend.pos.y, "mm"), just = c("right", "bottom"))
  }
  
  circos.clear()
  if(!is.null(title.name)){
    text(-0, 1.02, title.name, cex=1)
  }
  gg <- recordPlot()
  return(gg)
}
rm(netVisual_chord_gene)
netVisual_chord_gene(cellchat, 
                     sources.use = c(3,4), 
                     targets.use = c(5:15),
                     #lab.cex = 3,
                     color.use = c('#cbae90','#daf5db','#7291ad','#629fbe',
                                   '#2a4757','#845e99','#f96d6c',
                                   '#476626','#a3ef01','#8ed8cf',
                                   '#7f07ec','#1c083e','#2744c0','#5e0930','#20b595'),
                     signaling = c('CXCL'),
                     scale = T,slot.name = 'net') 
netVisual_individual(cellchat, signaling = c('CXCL'), sources.use = c(3,4), 
                     targets.use = c(5:15),pairLR.use = "CXCL2_ACKR1", layout = "chord")

netVisual_bubble(cellchat, targets.use = c(3,4), sources.use = c(5:15),
                 signaling = c('TGFb'), remove.isolate = FALSE)
netVisual_bubble(cellchat, targets.use = c(3,4), sources.use = c(5:15),
                 signaling = c('EGF'), remove.isolate = FALSE)
netVisual_bubble(cellchat, targets.use = c(3,4), sources.use = c(5:15),
                 signaling = c('PDGF'), remove.isolate = FALSE)
netVisual_bubble(cellchat, targets.use = c(3,4), sources.use = c(5:15),
                 signaling = c('OSM'), remove.isolate = FALSE)
netVisual_bubble(cellchat, targets.use = c(3,4), sources.use = c(5:15),
                 signaling = c('IL1'), remove.isolate = FALSE)
netVisual_bubble(cellchat, targets.use = c(3,4), sources.use = c(5:15),
                 signaling = c('IFN-II'), remove.isolate = FALSE)
netVisual_bubble(cellchat, targets.use = c(3,4), sources.use = c(5:15),
                 signaling = c('TNF','LIGHT','TWEAK'), remove.isolate = FALSE)
netVisual_bubble(cellchat, targets.use = c(3,4), sources.use = c(5:15),
                 signaling = c('SPP1'), remove.isolate = FALSE)
netVisual_bubble(cellchat, targets.use = c(3,4), sources.use = c(5:15),
                 signaling = c('CALCR','FN1'), remove.isolate = FALSE)
netVisual_bubble(cellchat, targets.use = c(3,4), sources.use = c(5:15),
                 signaling = c('NOTCH'), remove.isolate = FALSE)
netVisual_bubble(cellchat, targets.use = c(3,4), sources.use = c(5:15),
                 signaling = c('SEMA4','SEMA5','SEMA6','SEMA7'), remove.isolate = FALSE)
netVisual_bubble(cellchat, targets.use = c(3,4), sources.use = c(5:15),
                 signaling = c('TIGIT'), remove.isolate = FALSE)

df.net_receptor <- df.net%>%filter(target%in%c('Fib8','Fib9_HOPX'))%>%filter(pval<0.05)%>%
  filter(!source%in%c("Fib5_PEG3","Fib7_CDKN1A","Fib8","Fib9_HOPX"))

df.net_receptor$receptor_a <- str_split(df.net_receptor$receptor,pattern = '_',simplify = T)[,1]
df.net_receptor$receptor_b <- str_split(df.net_receptor$receptor,pattern = '_',simplify = T)[,2]


df.net_ligand <- df.net%>%filter(source%in%c('Fib8','Fib9_HOPX'))%>%filter(pval<0.05)%>%
  filter(!target%in%c("Fib5_PEG3","Fib7_CDKN1A","Fib8","Fib9_HOPX"))

deg <- read.csv('HD/cellchat/Fib_enrichinOE_OEvsOvary_noHor_pseudoDEG.csv')
deg <- deg%>%filter(padj<0.05)%>%filter(log2FoldChange>0)

df.net_ligand_sig <- df.net_ligand%>%filter(ligand%in%deg$X)
table(df.net_ligand_sig$source)

df.net_receptor_sig <- df.net_receptor%>%filter(receptor_a%in%deg$X|receptor_b%in%deg$X)
table(df.net_ligand_sig$source)

myColorPalette <- colorRampPalette(rev(brewer.pal(11, "Spectral")))


df.net_ligand_sig$lr <- paste(df.net_ligand_sig$source,df.net_ligand_sig$target,sep = '_')
df.net_ligand_sig$log10_pvals <- -log10(df.net_ligand_sig$pval+0.0001)
df.net_ligand_sig %>%ggplot(aes(lr,interaction_name_2))+geom_point(aes(size=log10_pvals,color=prob))+
  theme_minimal() +
  theme(
    axis.ticks = element_line(size = 1),
    axis.ticks.length = unit(0.1,"in"),
    strip.text.x = element_blank(),
    axis.text.y = element_text(color = "black", size = 12),
    axis.text.x = element_text(color = "black", angle = 90, hjust = 1, vjust = 0.5, size = 8),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 12),
    panel.background = element_rect(colour = "black", fill = "white"),
    panel.grid = element_line(colour = "grey", linetype = "dashed"),
    panel.grid.major = element_line(
      colour = "lightgrey",
      linetype = "dashed",
      size = 0.2
    )) +
  labs(x = "", y = "") +
  
  scale_color_gradientn(name = "lr_means", colours = myColorPalette(100), 
                        #limits = c(min(cm10_liana_ligand$lr_means), max(cm10_liana_ligand$lr_means)), 
                        guide = guide_colorbar(frame.colour = "black", ticks.colour = "black", barwidth = 0.8))

df.net_receptor_sig$lr <- paste(df.net_receptor_sig$source,df.net_receptor_sig$target,sep = '_')
df.net_receptor_sig$log10_pvals <- -log10(df.net_receptor_sig$pval+0.0001)
df.net_receptor_sig %>%ggplot(aes(lr,interaction_name_2))+geom_point(aes(size=log10_pvals,color=prob))+
  theme_minimal() +
  theme(
    axis.ticks = element_line(size = 1),
    axis.ticks.length = unit(0.1,"in"),
    strip.text.x = element_blank(),
    axis.text.y = element_text(color = "black", size = 12),
    axis.text.x = element_text(color = "black", angle = 90, hjust = 1, vjust = 0.5, size = 8),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 12),
    panel.background = element_rect(colour = "black", fill = "white"),
    panel.grid = element_line(colour = "grey", linetype = "dashed"),
    panel.grid.major = element_line(
      colour = "lightgrey",
      linetype = "dashed",
      size = 0.2
    )) +
  labs(x = "", y = "") +
  
  scale_color_gradientn(name = "lr_means", colours = myColorPalette(100), 
                        #limits = c(min(cm10_liana_ligand$lr_means), max(cm10_liana_ligand$lr_means)), 
                        guide = guide_colorbar(frame.colour = "black", ticks.colour = "black", barwidth = 0.8))
