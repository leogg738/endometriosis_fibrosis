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




sce <- schard::h5ad2seurat('HD/ad_EcE_CM11enriched_for_cpdb.h5ad')
sce <- NormalizeData(sce)
max(sce@assays$RNA@data)

unique(sce@meta.data$level3_reordered)
sce@meta.data$level3_reordered <- factor(sce@meta.data$level3_reordered,
                                         levels = rev(c("Mesothelial","Fib4_KRT8",
                                                    "EC_Venous","EC_Arterial","Macrophage_ADM","Macrophage_LYVE1","Macrophage_MHCII",
                                                    "Tem_CD4","Trm_CD4_Th17","Treg_CD4","Trm_CD8_ITGAE","Trm/em_CD8_GZMK","T_gdT","MAIT",
                                                    "B_Memory"       
                                         )))


cm11_liana <- read.csv('HD/cellchat/EcE_CM11_prop0.05_liana_res.csv',row.names = 1)
cm11_liana <- cm10_liana%>%filter(cellphone_pvals<0.05)
cm11_liana$receptor_complex_a <- str_split(cm11_liana$receptor_complex,pattern = '_',simplify = T)[,1]
cm11_liana$receptor_complex_b <- str_split(cm11_liana$receptor_complex,pattern = '_',simplify = T)[,2]
cm11_liana$log10_pvals <- -log10(cm11_liana$cellphone_pvals+0.0001)
cm11_liana$lr <- paste(cm11_liana$ligand_complex,cm11_liana$receptor_complex,sep = '&')


deg <- read.csv('HD/cellchat/Fib_enrichinEcE_EcEvsPeri_noHor_pseudoDEG.csv')
deg <- deg%>%filter(pvalue<0.05)%>%filter(log2FoldChange>0.5)

fib_deg <- read.csv('HD/cellchat/fib_sig_markers.csv',row.names = 1)
fib_deg <- fib_deg%>%filter(logfoldchanges>0.5)%>%filter(pvals_adj<0.05)%>%filter(pct_nz_group>0.1)

fib4_deg <- fib_deg%>%filter(group=='Fib4_KRT8')
meso_deg <- fib_deg%>%filter(group=='Mesothelial')

cm11_liana_fib4_source <- cm11_liana%>%#filter(ligand_complex%in%fib4_deg$names)%>%
  filter(ligand_complex%in%deg$X)%>%
  filter(source=='Fib4_KRT8')%>%filter(!target%in%c('Fib4_KRT8','Mesothelial'))

DotPlot(sce%>%subset(level3_reordered%in%c("Fib4_KRT8","Mesothelial")),
        features = unique(cm11_liana_fib4_source$ligand_complex),group.by = 'level3_reordered')+RotatedAxis()
fib4_ligand <- c('GIP','COL6A6','IL11','WNT4','SEMA3A','IL10')
cm11_liana_fib4_source <- cm11_liana%>%
  filter(ligand_complex%in%fib4_ligand)%>%
  filter(source=='Fib4_KRT8')%>%filter(!target%in%c('Fib4_KRT8','Mesothelial'))

DotPlot(sce%>%subset(level3_reordered%in%c("EC_Venous","EC_Arterial","Macrophage_ADM","Macrophage_LYVE1","Macrophage_MHCII",
                                           "Tem_CD4","Trm_CD4_Th17","Treg_CD4","Trm_CD8_ITGAE","Trm/em_CD8_GZMK","T_gdT","MAIT",
                                           "B_Memory" )),
        features = unique(c(cm11_liana_fib4_source$receptor_complex_a,
                            cm11_liana_fib4_source$receptor_complex_b)),group.by = 'level3_reordered')+RotatedAxis()
fib4_receptor <- c('ADRB2','CD44','IL6R','NOTCH1','IL11RA',
                   'NRP1','FZD4','IL10RA','PLXNA2','ITGB1',
                   'LRP5','LRP6','CD70','RAMP3','CD27','ITGA9',
                   'INSR','ITGA2','ITGA1','FZD6','NRP2',
                   'RAMP2','ITGAV')
DotPlot(sce%>%subset(level3_reordered%in%c("EC_Venous","EC_Arterial","Macrophage_ADM","Macrophage_LYVE1","Macrophage_MHCII",
                                           "Tem_CD4","Trm_CD4_Th17","Treg_CD4","Trm_CD8_ITGAE","Trm/em_CD8_GZMK","T_gdT","MAIT",
                                           "B_Memory" )),
        features = fib4_receptor,group.by = 'level3_reordered')+RotatedAxis()
cm11_liana_fib4_source <- cm11_liana%>%
  filter(ligand_complex%in%fib4_ligand)%>%
  filter(receptor_complex_a%in%fib4_receptor|receptor_complex_b%in%fib4_receptor)%>%
  filter(source=='Fib4_KRT8')%>%filter(!target%in%c('Fib4_KRT8','Mesothelial'))

LR_sec  <- cm11_liana_fib4_source%>%distinct(lr)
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


fib4_ligand <- c('WNT4','SEMA3A','IL11','IL10','GIP','COL6A6')
p2<-DotPlot(sce%>%subset(level3_reordered%in%c("Fib4_KRT8","Mesothelial")),
            features = fib4_ligand,group.by = 'level3_reordered')+RotatedAxis();p2

fib4_ligand_l<-create_dot_plot(p2$data);fib4_ligand_l

fib4_receptor <- c('LRP5','LRP6','FZD6','FZD4','NOTCH1','PLXNA2',
                   'NRP1','NRP2','IL11RA','IL6R','IL10RB','IL10RA','CD70','CD27','RAMP3','INSR',
                   'RAMP2','ADRB2','ITGA1','ITGA2','ITGA9','ITGAV','ITGB1')
p3<-DotPlot(sce%>%subset(level3_reordered%in%c("EC_Venous","EC_Arterial","Macrophage_ADM","Macrophage_LYVE1","Macrophage_MHCII",
                                               "Tem_CD4","Trm_CD4_Th17","Treg_CD4","Trm_CD8_ITGAE","Trm/em_CD8_GZMK","T_gdT","MAIT",
                                               "B_Memory" )),
            features = fib4_receptor,group.by = 'level3_reordered')+RotatedAxis();p3

fib4_ligand_r<-create_dot_plot(p3$data);fib4_ligand_r

#########fib4_receptor##########
cm11_liana_fib4_target <- cm11_liana%>%
  filter(receptor_complex_a%in%fib4_deg$names|receptor_complex_b%in%fib4_deg$names)%>%
  filter(target=='Fib4_KRT8')%>%filter(!source%in%c('Fib4_KRT8','Mesothelial'))
DotPlot(sce%>%subset(level3_reordered%in%c('Fib4_KRT8','Mesothelial')),
        features = unique(c(cm11_liana_fib4_target$receptor_complex_a,
                            cm11_liana_fib4_target$receptor_complex_b)),group.by = 'level3_reordered')+RotatedAxis()
fib4_receptor <- c('ITGB1','ITGAV','ITGA5','ITGA8','MRC2','TGFBR1','TGFBR2','OSMR','CD248','FAP')
cm11_liana_fib4_target <- cm11_liana%>%
  filter(receptor_complex_a%in%fib4_receptor|receptor_complex_b%in%fib4_receptor)%>%
  filter(target=='Fib4_KRT8')%>%filter(!source%in%c('Fib4_KRT8','Mesothelial'))
DotPlot(sce%>%subset(level3_reordered%in%c("EC_Venous","EC_Arterial","Macrophage_ADM","Macrophage_LYVE1","Macrophage_MHCII",
                                           "Tem_CD4","Trm_CD4_Th17","Treg_CD4","Trm_CD8_ITGAE","Trm/em_CD8_GZMK","T_gdT","MAIT",
                                           "B_Memory" )),
        features = unique(cm11_liana_fib4_target$ligand_complex),group.by = 'level3_reordered')+RotatedAxis()
fib4_ligand <- c('CXCL12','VEGFA','ADAM9','SPP1','TGFB1','LGALS9','OSM','MMRN2','PAM')
DotPlot(sce%>%subset(level3_reordered%in%c("EC_Venous","EC_Arterial","Macrophage_ADM","Macrophage_LYVE1","Macrophage_MHCII",
                                           "Tem_CD4","Trm_CD4_Th17","Treg_CD4","Trm_CD8_ITGAE","Trm/em_CD8_GZMK","T_gdT","MAIT",
                                           "B_Memory" )),
        features = fib4_ligand,group.by = 'level3_reordered')+RotatedAxis()

cm11_liana_fib4_target <- cm11_liana%>%
  filter(receptor_complex_a%in%fib4_receptor|receptor_complex_b%in%fib4_receptor)%>%
  filter(ligand_complex%in%fib4_ligand)%>%
  filter(target=='Fib4_KRT8')%>%filter(!source%in%c('Fib4_KRT8','Mesothelial'))

LR_sec  <- cm11_liana_fib4_target%>%distinct(lr)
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


fib4_receptor <- c('ITGB1','ITGAV','ITGA5','ITGA8','MRC2','TGFBR1','TGFBR2','OSMR','CD248','FAP')
p2<-DotPlot(sce%>%subset(level3_reordered%in%c("Fib4_KRT8","Mesothelial")),
            features = fib4_receptor,group.by = 'level3_reordered')+RotatedAxis();p2

fib4_receptor_l<-create_dot_plot(p2$data);fib4_receptor_l

fib4_ligand <- c('CXCL12','VEGFA','ADAM9','SPP1','TGFB1','LGALS9','OSM','MMRN2','PAM')
p3<-DotPlot(sce%>%subset(level3_reordered%in%c("EC_Venous","EC_Arterial","Macrophage_ADM","Macrophage_LYVE1","Macrophage_MHCII",
                                               "Tem_CD4","Trm_CD4_Th17","Treg_CD4","Trm_CD8_ITGAE","Trm/em_CD8_GZMK","T_gdT","MAIT",
                                               "B_Memory" )),
            features = fib4_ligand,group.by = 'level3_reordered')+RotatedAxis();p3

fib4_receptor_r<-create_dot_plot(p3$data);fib4_receptor_r

##########meso##############
cm11_liana_meso_source <- cm11_liana%>%filter(ligand_complex%in%meso_deg$names)%>%
  #filter(ligand_complex%in%deg$X)%>%
  filter(source=='Mesothelial')%>%filter(!target%in%c('Fib4_KRT8','Mesothelial'))
unique(cm11_liana_meso_source$ligand_complex)

meso_ligand <- c('CCL2','CXCL1',"CXCL6","CXCL16",'RARRES1','RARRES2',"TNFSF10","TNFSF14","IL15","IL18")
cm11_liana_meso_source <- cm11_liana%>%filter(ligand_complex%in%meso_ligand)%>%
  #filter(ligand_complex%in%deg$X)%>%
  filter(source=='Mesothelial')%>%filter(!target%in%c('Fib4_KRT8','Mesothelial'))
DotPlot(sce%>%subset(level3_reordered%in%c("Fib4_KRT8","Mesothelial")),
        features = unique(cm11_liana_meso_source$ligand_complex),group.by = 'level3_reordered')+RotatedAxis()

DotPlot(sce%>%subset(level3_reordered%in%c("EC_Venous","EC_Arterial","Macrophage_ADM","Macrophage_LYVE1","Macrophage_MHCII",
                                           "Tem_CD4","Trm_CD4_Th17","Treg_CD4","Trm_CD8_ITGAE","Trm/em_CD8_GZMK","T_gdT","MAIT",
                                           "B_Memory" )),
        features = unique(c(cm11_liana_meso_source$receptor_complex_a,
                            cm11_liana_meso_source$receptor_complex_b)),group.by = 'level3_reordered')+RotatedAxis()
meso_receptor <- c('ACKR1','CCR1','CCR4','CCR5','CXCR6','NRP2','CCRL2','TNFRSF10B','TNFRSF14','IL2RA','IL18R1')
cm11_liana_meso_source <- cm11_liana%>%filter(ligand_complex%in%meso_ligand)%>%
  filter(receptor_complex_a%in%meso_receptor|receptor_complex_b%in%meso_receptor)%>%
  filter(source=='Mesothelial')%>%filter(!target%in%c('Fib4_KRT8','Mesothelial'))

LR_sec  <- cm11_liana_meso_source%>%distinct(lr)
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

meso_ligand <- c('CCL2','CXCL1',"CXCL6","CXCL16",'RARRES1','RARRES2',"TNFSF10","TNFSF14","IL15","IL18")
p2<-DotPlot(sce%>%subset(level3_reordered%in%c("Fib4_KRT8","Mesothelial")),
            features = meso_ligand,group.by = 'level3_reordered')+RotatedAxis();p2

meso_ligand_l<-create_dot_plot(p2$data);meso_ligand_l

meso_receptor <- c('ACKR1','CCR1','CCR4','CCR5','CXCR6','NRP2','CCRL2','TNFRSF10B','TNFRSF14','IL2RA','IL18R1')
p3<-DotPlot(sce%>%subset(level3_reordered%in%c("EC_Venous","EC_Arterial","Macrophage_ADM","Macrophage_LYVE1","Macrophage_MHCII",
                                               "Tem_CD4","Trm_CD4_Th17","Treg_CD4","Trm_CD8_ITGAE","Trm/em_CD8_GZMK","T_gdT","MAIT",
                                               "B_Memory" )),
            features = meso_receptor,group.by = 'level3_reordered')+RotatedAxis();p3

meso_ligand_r<-create_dot_plot(p3$data);meso_ligand_r

######meso_receptor#####
deg <- read.csv('HD/cellchat/Meso_enrichinEcE_EcEvsPeri_noHor_pseudoDEG.csv')
deg <- deg%>%filter(log2FoldChange>1)%>%filter(padj<0.05)

cm11_liana_meso_target <- cm11_liana%>%
  filter(receptor_complex_a%in%meso_deg$names|receptor_complex_b%in%meso_deg$names)%>%
  filter(receptor_complex_a%in%deg$X|receptor_complex_b%in%deg$X)%>%
  filter(target=='Mesothelial')%>%filter(!source%in%c('Fib4_KRT8','Mesothelial'))

DotPlot(sce%>%subset(level3_reordered%in%c('Fib4_KRT8','Mesothelial')),
        features = unique(c(cm11_liana_meso_target$receptor_complex_a,
                            cm11_liana_meso_target$receptor_complex_b)),group.by = 'level3_reordered')+RotatedAxis()
meso_receptor <- c('MET','KDR','ADRA2A','BCAM','IL6R','IL1RAP','IL1R1','PTPRF','TNFRSF19','CELSR2','FGFR2')
cm11_liana_meso_target <- cm11_liana%>%
  filter(receptor_complex_a%in%meso_receptor|receptor_complex_b%in%meso_receptor)%>%
  filter(target=='Mesothelial')%>%filter(!source%in%c('Fib4_KRT8','Mesothelial'))
DotPlot(sce%>%subset(level3_reordered%in%c("EC_Venous","EC_Arterial","Macrophage_ADM","Macrophage_LYVE1","Macrophage_MHCII",
                                           "Tem_CD4","Trm_CD4_Th17","Treg_CD4","Trm_CD8_ITGAE","Trm/em_CD8_GZMK","T_gdT","MAIT",
                                           "B_Memory" )),
        features = unique(cm11_liana_meso_target$ligand_complex),group.by = 'level3_reordered')+RotatedAxis()

meso_ligand <- c('ADAM10','SEMA4D','LGALS9','CXCL8','PDGFC','CCL5','CCL20','LAMA5','IL6','IL1B','IL33','NID1','RTN4','TNF','FGF2')
DotPlot(sce%>%subset(level3_reordered%in%c("EC_Venous","EC_Arterial","Macrophage_ADM","Macrophage_LYVE1","Macrophage_MHCII",
                                           "Tem_CD4","Trm_CD4_Th17","Treg_CD4","Trm_CD8_ITGAE","Trm/em_CD8_GZMK","T_gdT","MAIT",
                                           "B_Memory" )),
        features = meso_ligand,group.by = 'level3_reordered')+RotatedAxis()

cm11_liana_meso_target <- cm11_liana%>%
  filter(receptor_complex_a%in%meso_receptor|receptor_complex_b%in%meso_receptor)%>%
  filter(ligand_complex%in%meso_ligand)%>%
  filter(target=='Mesothelial')%>%filter(!source%in%c('Fib4_KRT8','Mesothelial'))

LR_sec  <- cm11_liana_meso_target%>%distinct(lr)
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


meso_receptor <- c('MET','KDR','ADRA2A','BCAM','IL6R','IL1RAP','PTPRF','TNFRSF19','CELSR2','FGFR2')
p2<-DotPlot(sce%>%subset(level3_reordered%in%c("Fib4_KRT8","Mesothelial")),
            features = meso_receptor,group.by = 'level3_reordered')+RotatedAxis();p2

meso_receptor_r<-create_dot_plot(p2$data);meso_receptor_r

meso_ligand <- c('ADAM10','SEMA4D','LGALS9','CXCL8','PDGFC','CCL5','CCL20','LAMA5','IL6','IL1B','IL33','NID1','RTN4','TNF','FGF2')
p3<-DotPlot(sce%>%subset(level3_reordered%in%c("EC_Venous","EC_Arterial","Macrophage_ADM","Macrophage_LYVE1","Macrophage_MHCII",
                                               "Tem_CD4","Trm_CD4_Th17","Treg_CD4","Trm_CD8_ITGAE","Trm/em_CD8_GZMK","T_gdT","MAIT",
                                               "B_Memory" )),
            features = meso_ligand,group.by = 'level3_reordered')+RotatedAxis();p3

meso_receptor_l<-create_dot_plot(p3$data);meso_receptor_l

p<-meso_ligand_l+meso_receptor_r+fib4_ligand_l+fib4_receptor_l+meso_ligand_r+
  meso_receptor_l+fib4_ligand_r+fib4_receptor_r+plot_layout(widths = c(1,1,1,1),heights = c(1,3));p
ggsave('HD/cellchat/CM11_EcE_lr_all.pdf',p,width = 650,height =150,units = 'mm')

##############################################################################################################
cellchat <- createCellChat(object = sce@assays$RNA@data, 
                           meta = sce@meta.data, 
                           group.by = "level3_reordered")

groupSize <- as.numeric(table(cellchat@idents)) 
CellChatDB <- CellChatDB.human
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
saveRDS(cellchat,'HD/cellchat/EcE_CM11_cellchat.rds.rds')

cellchat <- readRDS('HD/cellchat/OE_CM10_cellchat.rds')


par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")

cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing", width = 10, height = 20, font.size = 6)
ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming", width = 10, height = 20, font.size = 6)
ht1 + ht2

gg1 <- netAnalysis_signalingRole_scatter(cellchat)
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
                     #sources.use = c(3,4), 
                     targets.use = c(1,2),
                     #lab.cex = 3,
                     color.use = c('#CD6600', '#FF8C00', '#CD00CD', '#388E8E', 
                                   '#BC8F8F', '#8FBC8F', '#C1FFC1', '#228B22',
                                   '#2a4757','#f96d6c','#c05ffe','#3e8b08','#9a0217','#e6a418','#a3ef01'),
                     signaling = c('TGFb'),
                     scale = T,slot.name = 'net') 
netVisual_bubble(cellchat, 
                     sources.use = c(3:15), 
                     targets.use = c(1,2),
                     #lab.cex = 3,
                     signaling = c('TGFb'),
                     ) 
netVisual_bubble(cellchat, sources.use = c(3,4),targets.use = c(13),
                 signaling = c("","MHC-I"), remove.isolate = FALSE)