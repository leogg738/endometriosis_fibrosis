#library(spacexr)
#library(semla)
library(Seurat)
library(schard)
library(tidyverse)
library(scattermore)
library(cowplot)
library(RColorBrewer)
library(scales)
library(ggrepel)
library(ggrastr)
library(ggpubr)
#devtools::install_github('dmcable/spacexr#206',force = TRUE)

spa = schard::h5ad2seurat_spatial('HD/sample/OE1_008um_filtered.h5ad')
sce = schard::h5ad2seurat('HD/EMref_fordeconv_noHor_onlyEcEandOE_sampled2000.h5ad')

SpatialFeaturePlot(spa, features = "nCount_Spatial",pt.size.factor = 0.1) + theme(legend.position = "right")


nUMI <- setNames(sce@meta.data$n_counts, rownames(sce@meta.data))
celltype <- as.factor(sce@meta.data$spatial_anno)
names(celltype) <- rownames(sce@meta.data)
reference<-Reference(
  counts = sce@assays$RNA@counts,
  cell_types = celltype,
  nUMI = nUMI
)

coords = spa@meta.data[,c("array_row","array_col")]
nUMI = spa@meta.data$nCount_Spatial
names(nUMI) <- rownames(coords)

puck <- SpatialRNA(
  coords = coords,
  counts = spa@assays$Spatial@counts,
  nUMI = nUMI
)
myRCTD <- create.RCTD(
  spatialRNA = puck,
  reference = reference,
  max_cores = 16  # 单个样本使用的核心数
)
myRCTD <- run.RCTD(myRCTD, doublet_mode = "doublet")

table(myRCTD@results$results_df$first_type)
saveRDS(myRCTD, file = "RCTD_results/OE1_008um_filtered_RCTD.rds")


OE2 = readRDS('RCTD_results/OE2_008um_filtered_RCTD.rds')
DIE1 = readRDS('RCTD_results/DIE1_008um_filtered_RCTD.rds')
DIE2 = readRDS('RCTD_results/DIE2_008um_filtered_RCTD.rds')


create_rctd_df <- function(myRCTD, sample_id) {
  # 确保所有数据框使用相同的列提取方式
  df <- myRCTD@results %>%
    {
      results_df <- as.data.frame(.$results_df)
      weights_doublet_df <- as.data.frame(.$weights_doublet) %>%
        rename_with(~ paste0("doublet_", .x))
      weights_df <- as.data.frame(.$weights)
      cbind(results_df, weights_doublet_df, weights_df)
    } %>%
    tibble::rownames_to_column("spot_id") %>%
    mutate(sampleID = sample_id)
  
  # 返回规范化的数据框
  return(df)
}
# 重新创建所有数据框（确保结构一致）
OE1_RCTD <- create_rctd_df(myRCTD, "OE1")
colnames(OE1_RCTD)[4] = 'scond_type'
OE2_RCTD <- create_rctd_df(OE2, "OE2")
DIE1_RCTD <- create_rctd_df(DIE1, "DIE1")
DIE2_RCTD <- create_rctd_df(DIE2, "DIE2")


allRCTD <- rbind(OE1_RCTD,OE2_RCTD,DIE1_RCTD,DIE2_RCTD)
write.csv(allRCTD,'RCTD_results/all_008um_RCTD_doublet.csv')





##########################################################################
source('RCTD_results/AuxFunctions.R')
sc_reducion_meta = read.csv(gzfile('HD/sample/EM_008um_merged_harmony_broad_level2_annoted_meta_202569.csv.gz'),row.names = 1)
sc_reducion_meta_OE1 = sc_reducion_meta%>%filter(sampleID_x=='OE1')
rownames(sc_reducion_meta_OE1) = gsub('_OE1','',rownames(sc_reducion_meta_OE1))
#OE1_RCTD <- readRDS('RCTD_results/OE1_008um_filtered_RCTD.rds')
#colnames(OE1_RCTD@results$results_df)[3] = 'scond_type'

OE1_meta = GenerateSampleData('HD/sample/OE1/')
OE1_meta = OE1_meta$bcs

#OE1_meta<-AddDeconvolutionInfo(OE1_meta,OE1_RCTD,AddWeights=FALSE)

index<- match(rownames(sc_reducion_meta_OE1),OE1_meta$barcode)
OE1_meta$DeconvolutionLabel1 <- NA
OE1_meta$DeconvolutionLabel1[index]<-as.character(sc_reducion_meta_OE1$level2_anno)

PeripheryBCs<-SelectPeripheryDiscrete(bcs = OE1_meta,CellType = 'EnS',distance=50,PATH = 'HD/sample/OE1/')


peri_celltype = OE1_meta[OE1_meta$barcode%in%PeripheryBCs,]
table(peri_celltype$DeconvolutionLabel1)

spa = schard::h5ad2seurat_spatial("HD/sample/OE1_008um_filtered.h5ad")
spa <- AddMetaData(spa,sc_reducion_meta_OE1[,c('broad_anno','level2_anno')])

OE1_meta$Periphery<-NA
OE1_meta$Periphery[OE1_meta$barcode%in%PeripheryBCs]<-"50 micron"
OE1_meta$Periphery[is.na(OE1_meta$Periphery)]<-"Tissue"
OE1_meta$Periphery[OE1_meta$Periphery=="Tissue" & OE1_meta$DeconvolutionLabel1=='EnS']<-"EnS"

OE1_target = OE1_meta%>%
  filter(imagecol_scaled>330)%>%
  filter(imagecol_scaled<340)%>%
  filter(imagerow_scaled>340)%>%
  filter(imagerow_scaled<350)%>%
  filter(DeconvolutionLabel1=='Fib9_HOPX')
OE1_meta$barcode <- rownames(OE1_meta)
Slice<-GetSquare("s_008um_00272_00207-1",SizeMicrons = 500,BarcodeDF =OE1_meta)
DFRect<-data.frame(Xmin=min(OE1_meta$imagecol_scaled[match(Slice,OE1_meta$barcode)]),
                   Xmax=max(OE1_meta$imagecol_scaled[match(Slice,OE1_meta$barcode)]),
                   Ymin=min(-OE1_meta$imagerow_scaled[match(Slice,OE1_meta$barcode)]),
                   Ymax=max(-OE1_meta$imagerow_scaled[match(Slice,OE1_meta$barcode)]),
                   imagecol_scaled=NA,
                   image_row_scaled=NA)

Slice1<-GetSquare("s_008um_00267_00406-1",SizeMicrons = 500,BarcodeDF =OE1_meta)
DFRect1<-data.frame(Xmin=min(OE1_meta$imagecol_scaled[match(Slice1,OE1_meta$barcode)]),
                   Xmax=max(OE1_meta$imagecol_scaled[match(Slice1,OE1_meta$barcode)]),
                   Ymin=min(-OE1_meta$imagerow_scaled[match(Slice1,OE1_meta$barcode)]),
                   Ymax=max(-OE1_meta$imagerow_scaled[match(Slice1,OE1_meta$barcode)]),
                   imagecol_scaled=NA,
                   image_row_scaled=NA)

Plot1<-OE1_meta %>%filter(!is.na(DeconvolutionLabel1))%>%
  ggplot(aes(x = imagecol_scaled, y = -imagerow_scaled,color=Periphery)) +
  geom_scattermore(pointsize = 2,pixels = rep(2000,2))+
  coord_cartesian(expand = FALSE) +
  xlab("") +
  ylab("") +
  theme_set(theme_bw(base_size = 10))+
  theme_minimal() +
  theme(axis.text = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_blank())+
  scale_color_manual(values=c("dodgerblue","firebrick1","lightgray"))+
  labs(color="")+NoLegend()+geom_rect(aes(xmin=DFRect1$Xmin, xmax=DFRect1$Xmax, ymin=DFRect1$Ymax, ymax=DFRect1$Ymin),fill=NA,color="black");Plot1

Plot2<-OE1_meta %>%filter(!is.na(DeconvolutionLabel1))%>% 
  filter(barcode %in% Slice) %>%
  ggplot(aes(x = imagecol_scaled, y = -imagerow_scaled,fill=Periphery)) +
  geom_point(shape=22,size=3,color="black",stroke=0)+
  coord_cartesian(expand = FALSE) +
  xlab("") +
  ylab("") +
  theme_set(theme_bw(base_size = 10))+
  theme_minimal() +
  theme(axis.text = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_blank())+
  scale_fill_manual(values=c("dodgerblue","firebrick1","lightgray"))+
  labs(color="")+NoLegend();Plot2

Plot1|Plot2
###############################################
library(dplyr)

# 定义处理单个样本的函数
process_sample <- function(sample_id) {
  # 1. 读取单细胞meta数据并过滤当前样本
  sc_reducion_meta <- read.csv(
    gzfile('HD/sample/EM_008um_merged_harmony_broad_level2_annoted_meta_202569.csv.gz'),
    row.names = 1
  )
  
  sc_reducion_meta_sample <- sc_reducion_meta %>%
    filter(sampleID_x == sample_id) %>%
    mutate(barcode = gsub(paste0('_', sample_id), '', rownames(.)))
  
  # 2. 读取空间转录组样本数据
  sample_path <- paste0('HD/sample/', sample_id, '/')
  sample_data <- GenerateSampleData(sample_path)$bcs
  
  # 3. 匹配并转移细胞类型注释
  sample_data <- sample_data %>%
    mutate(
      DeconvolutionLabel1 = ifelse(
        barcode %in% sc_reducion_meta_sample$barcode,
        sc_reducion_meta_sample$level2_anno[match(barcode, sc_reducion_meta_sample$barcode)],
        NA_character_
      )
    )
  
  # 4. 筛选周边区域
  SelectPeripheryDiscrete(
    bcs = sample_data,
    CellType = 'EnS',
    distance = 50,
    PATH = sample_path
  )
}

# 批量处理所有样本
sample_ids <- c('OE1', 'OE2', 'DIE1', 'DIE2')
results <- lapply(sample_ids, process_sample)
names(results) <- sample_ids
results1 = results
for(i in sample_ids){
  results[[i]] = paste(results[[i]],i,sep = '_')
}

all_periphery_bcs_with_sample <- as.data.frame(unlist(results))
rownames(all_periphery_bcs_with_sample)<-NULL
colnames(all_periphery_bcs_with_sample)<-'PeripheryEnS_barcodes'
all_periphery_bcs_with_sample$samples = str_split(all_periphery_bcs_with_sample$PeripheryEnS_barcodes,pattern = '_',simplify = T)[,5]
write.csv(all_periphery_bcs_with_sample,'HD/sample/EnS_008um_Periphery50um_barcodes.csv')
############################################################################################
OE_meta = read.csv('HD/sample/OE_CN_niche.csv',row.names = 1)
rownames(OE_meta)[1:5]
rownames(OE_meta) <- gsub('_OE1','',rownames(OE_meta))

OE1_meta = GenerateSampleData('HD/sample/OE1/')
OE1_meta = OE1_meta$bcs

index<- match(rownames(OE_meta),OE1_meta$barcode)
OE1_meta$DeconvolutionLabel1 <- NA
OE1_meta$DeconvolutionLabel1[index]<-as.character(OE_meta$fined_type)

PeripheryBCs<-SelectPeripheryDiscrete(bcs = OE1_meta,CellType = 'Fib8',distance=50,PATH = 'HD/sample/OE1/')

peri_celltype = OE1_meta[OE1_meta$barcode%in%PeripheryBCs,]
table(peri_celltype$DeconvolutionLabel1)

OE1_meta$Periphery<-NA
OE1_meta$Periphery[OE1_meta$barcode%in%PeripheryBCs]<-"50 micron"
OE1_meta$Periphery[is.na(OE1_meta$Periphery)]<-"Tissue"
OE1_meta$Periphery[OE1_meta$Periphery=="Tissue" & OE1_meta$DeconvolutionLabel1=='Fib8']<-"Fib8"

Plot1<-OE1_meta %>%filter(!is.na(DeconvolutionLabel1))%>%
  ggplot(aes(x = imagecol_scaled, y = -imagerow_scaled,color=Periphery)) +
  geom_scattermore(pointsize = 2,pixels = rep(2000,2))+
  coord_cartesian(expand = FALSE) +
  xlab("") +
  ylab("") +
  theme_set(theme_bw(base_size = 10))+
  theme_minimal() +
  theme(axis.text = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_blank())+
  scale_color_manual(values=c("dodgerblue","firebrick1","lightgray"))+
  coord_fixed();Plot1
  #labs(color="")+NoLegend()#+geom_rect(aes(xmin=DFRect$Xmin, xmax=DFRect$Xmax, ymin=DFRect$Ymax, ymax=DFRect$Ymin),fill=NA,color="black");Plot1
ggsave('HD/sample/plot/OE1_fib8_peri_spatial.pdf',Plot1,width = 120,height = 100,units = 'mm')

OE1_meta$Macrophage <-NA
OE1_meta$Macrophage <- ifelse((OE1_meta$Periphery=='50 micron')&(OE1_meta$DeconvolutionLabel1=='Macrophage'),
                              'Fib8_peri','Other')
table(OE1_meta$Macrophage)

PeripheryBCs<-SelectPeripheryDiscrete(bcs = OE1_meta,CellType = 'Fib9_HOPX',distance=50,PATH = 'HD/sample/OE1/')
peri_Fib9_celltype = OE1_meta[OE1_meta$barcode%in%PeripheryBCs,]
table(peri_Fib9_celltype$DeconvolutionLabel1)

OE1_meta$Periphery9<-NA
OE1_meta$Periphery9[OE1_meta$barcode%in%PeripheryBCs]<-"50 micron"
OE1_meta$Periphery9[is.na(OE1_meta$Periphery9)]<-"Tissue"
OE1_meta$Periphery9[OE1_meta$Periphery9=="Tissue" & OE1_meta$DeconvolutionLabel1=='Fib9_HOPX']<-"Fib9_HOPX"

Plot2<-OE1_meta %>%filter(!is.na(DeconvolutionLabel1))%>%
  ggplot(aes(x = imagecol_scaled, y = -imagerow_scaled,color=Periphery9)) +
  geom_scattermore(pointsize = 2,pixels = rep(2000,2))+
  coord_cartesian(expand = FALSE) +
  xlab("") +
  ylab("") +
  theme_set(theme_bw(base_size = 10))+
  theme_minimal() +
  theme(axis.text = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_blank())+
  scale_color_manual(values=c("dodgerblue","firebrick1","lightgray"))+
  coord_fixed();Plot2
  #labs(color="")+
  #NoLegend();#+geom_rect(aes(xmin=DFRect$Xmin, xmax=DFRect$Xmax, ymin=DFRect$Ymax, ymax=DFRect$Ymin),fill=NA,color="black");Plot1
ggsave('HD/sample/plot/OE1_fib9_peri_spatial.pdf',Plot2,width = 120,height = 100,units = 'mm')

OE1_meta$Macrophage <- ifelse((OE1_meta$Periphery9=='50 micron')&(OE1_meta$DeconvolutionLabel1=='Macrophage'),'Fib9_peri',OE1_meta$Macrophage)
OE1_meta$Macrophage <- ifelse((OE1_meta$Periphery9=='50 micron')&(OE1_meta$Periphery=='50 micron')&(OE1_meta$DeconvolutionLabel1=='Macrophage'),
                              'Both_peri',OE1_meta$Macrophage)
table(OE1_meta$Macrophage)
Plot1|Plot2
OE1_meta$Macrophage <- ifelse(OE1_meta$DeconvolutionLabel1=='Fib8','Fib8',OE1_meta$Macrophage)
OE1_meta$Macrophage <- ifelse(OE1_meta$DeconvolutionLabel1=='Fib9_HOPX','Fib9_HOPX',OE1_meta$Macrophage)

Plot3<-OE1_meta1 %>%subset(!is.na(DeconvolutionLabel1))%>%
  ggplot(aes(x = imagecol_scaled, y = -imagerow_scaled,color=Peri_Macro)) +
  geom_scattermore(pointsize = 2,pixels = rep(2000,2))+
  coord_cartesian(expand = FALSE) +
  xlab("") +
  ylab("") +
  theme_set(theme_bw(base_size = 10))+
  theme_minimal() +
  theme(axis.text = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_blank())+
  scale_color_manual(values=c('#1F77B4FF','#FF7F0EFF','#2CA02CFF',"#DBDB8DFF","#9467BDFF","lightgray"))+
  coord_fixed()+
  #labs(color="")+NoLegend()+
  geom_rect(aes(xmin=DFRect$Xmin, xmax=DFRect$Xmax, ymin=DFRect$Ymax, ymax=DFRect$Ymin),fill=NA,color="black")+
  geom_rect(aes(xmin=DFRect1$Xmin, xmax=DFRect1$Xmax, ymin=DFRect1$Ymax, ymax=DFRect1$Ymin),fill=NA,color="black")
  #labs(color="")+NoLegend();Plot3
Plot3
ggsave('HD/sample/plot/OE1_fib89_periMacro_spatial.pdf',Plot3,width = 120,height = 100,units = 'mm')
OE1_meta1$barcode <- rownames(OE1_meta1)
Plot4<-OE1_meta1 %>%subset(!is.na(DeconvolutionLabel1))%>%
  filter(barcode %in% Slice) %>%
  ggplot(aes(x = imagecol_scaled, y = -imagerow_scaled,color=Peri_Macro)) +
  geom_point(shape=15)+
  coord_cartesian(expand = FALSE) +
  xlab("") +
  ylab("") +
  theme_set(theme_bw(base_size = 10))+
  theme_minimal() +
  theme(axis.text = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_blank())+
  scale_color_manual(values=c('#1F77B4FF','#FF7F0EFF','#2CA02CFF',"#DBDB8DFF","#9467BDFF","lightgray"))+
  coord_fixed();Plot4
ggsave('HD/sample/plot/OE1_fib8_periMacro_spatial.pdf',Plot4,width = 120,height = 100,units = 'mm')
OE1_meta1$barcode <- rownames(OE1_meta1)
Plot6<-OE1_meta1 %>%subset(!is.na(DeconvolutionLabel1))%>%
  filter(barcode %in% Slice1) %>%
  ggplot(aes(x = imagecol_scaled, y = -imagerow_scaled,color=Peri_Macro)) +
  geom_point(shape=15)+
  coord_cartesian(expand = FALSE) +
  xlab("") +
  ylab("") +
  theme_set(theme_bw(base_size = 10))+
  theme_minimal() +
  theme(axis.text = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_blank())+
  scale_color_manual(values=c('#FF7F0EFF',"#DBDB8DFF","#9467BDFF","lightgray"))+
  coord_fixed();Plot6
ggsave('HD/sample/plot/OE1_fib9_periMacro_spatial.pdf',Plot6,width = 120,height = 100,units = 'mm')



OE1_meta1 <- OE1_meta %>%filter(!is.na(DeconvolutionLabel1))
OE1_meta1 <- column_to_rownames(var = 'barcode',OE1_meta1)
OE1_meta1 <- OE1_meta1[rownames(OE_meta),]
OE1_meta1 <- cbind(OE1_meta1,OE_meta)
write.csv(OE1_meta1,'HD/sample/OE1_Fib89_peri_macro_meta.csv')
####################################################################
OE1_meta <- read.csv('HD/sample/OE1_Fib89_peri_macro_meta.csv',row.names = 1)
all_meta <- read.csv(gzfile('HD/sample/all_008um_meta.csv.gz'),row.names = 1)
OE1_meta1<- all_meta%>%filter(sampleID_x=='OE1')
rownames(OE1_meta1) <- gsub('_OE1','',rownames(OE1_meta1))
OE1_meta1 <- OE1_meta1[rownames(OE1_meta),]
colnames(OE1_meta)[17] <-'Peri_Macro'
#table(OE1_meta1$Macrophage)
OE1_meta1 <- cbind(OE1_meta1,OE1_meta)

spa = schard::h5ad2seurat_spatial("HD/sample/OE1_008um_filtered.h5ad")
spa = spa[,rownames(OE1_meta1)]
spa = AddMetaData(spa,OE1_meta1)
spa <- spa%>%NormalizeData()
VlnPlot(spa,paste0('IGFBP',1:7),group.by = 'niche_ordered',pt.size = 0)


#####
#macro_meta = OE1_meta1%>%subset(Peri_Macro%in%c('Fib8_peri','Fib9_peri','Both_peri'))
table(spa@meta.data$fined_type)

spa_macro = spa%>%
  subset(niche_ordered%in%c('OE Progressive Fibrotic Niche1','OE Severe Fibrotic Niche',
                            'B/Plasma-Fibrotic Niche'))%>%
  subset(fined_type=='Macrophage')
  


spa_macro = spa_macro%>%NormalizeData()%>%
  FindVariableFeatures()%>%
  ScaleData()%>%
  RunPCA()%>%
  FindNeighbors(dims = 1:20)%>%
  FindClusters(resolution = 0.2)%>%
  RunUMAP(dims = 1:20)

DimPlot(spa_macro,group.by = 'niche_ordered')|DimPlot(spa_macro)
gene_list = c(
  "IL23",
  "TNF",
  "CXCL9",
  "CXCL10",
  "CXCL11",
  "CD86",
  "IL1A",
  "IL1B",
  "IL6",
  "CCL5",
  "IRF5",
  "IRF1",
  "CD40",
  "IDO1",
  "KYNU",
  "CCR7"
)
spa_macro <- AddModuleScore(spa_macro,features = list(gene_list),name = 'M1')
FeaturePlot(spa,'M11',max.cutoff = 'q5')


gene_list <- c(
  "IL4R", "CCL4", "CCL13", "CCL20", "CCL17", "CCL18", "CCL22", "CCL24", 
  "LYVE1", "VEGFA", "VEGFB", "VEGFC", "VEGFD", "EGF", "CTSA", "CTSB", 
  "CTSC", "CTSD", "TGFB1", "TGFB2", "TGFB3", "MMP14", "MMP19", "MMP9", 
  "CLEC7A", "WNT7B", "FASL", "TNFSF12", "TNFSF8", "CD276", "VTCN1", 
  "MSR1", "FN1", "IRF4"
)
spa_macro <- AddModuleScore(spa_macro,features = list(gene_list),name = 'M2')
FeaturePlot(spa_macro,'M21')
p<-VlnPlot(spa_macro,'M21',group.by = 'Peri_Macro',pt.size = 0)

p1<-p[[1]]$data%>%filter(ident%in%c('Fib8_peri','Fib9_peri'))%>%
  ggplot(aes(ident,M21))+geom_violin(aes(fill=ident))+geom_boxplot(width=0.1)+
  scale_fill_manual(values = c('#3492A8FF','#93658F'))+
  theme_cowplot(font_size = 12)+
  stat_compare_means(comparisons = list(c('Fib8_peri','Fib9_peri')))+
  labs(x='',y='M2 score')+
  guides(fill='none')
ggsave('HD/sample/plot/OE1_Fib89_peri_macro_M2.pdf',p1,width =2.5,height = 2)


macro_markers = FindAllMarkers(spa_macro,logfc.threshold = 0.1,only.pos = F)
macro_markers <- macro_markers%>%filter(cluster=='1')%>%
  filter(p_val_adj<0.05)
macro_markers$logp <- -log10(macro_markers$p_val_adj)
macro_markers$highlight <- 'no'

gene_list <- c('IGFBP3','RARRES1','APOE','IGFBP4','IGFBP5','IL1R1','C1QA','C1QC','CD163','C3')
for (nn in gene_list) {
  macro_markers[which(macro_markers$gene == nn),'highlight'] <- 'yes'
}


p<- macro_markers%>%ggplot(aes(avg_log2FC,-log10(p_val_adj)))+
  ggrastr::geom_point_rast(aes(size=-log10(p_val_adj),color=avg_log2FC))+
  geom_hline(yintercept = -log10(0.05),linetype='dashed')+
  geom_vline(xintercept = 0.25,linetype='dashed')+
  geom_vline(xintercept = -0.25,linetype='dashed')+
  scale_color_viridis_c(option = 'A')+
  theme_cowplot(font_size = 12)+
  geom_text_repel(data =  macro_markers %>% filter(highlight == 'yes'),
                  aes(x = avg_log2FC, y = -log10(p_val_adj), label = gene),
                  box.padding = 0.5,
                  nudge_x = 0.5,
                  nudge_y = 0.2,
                  segment.curvature = -0.1,
                  segment.ncp = 3,
                  segment.angle = 10,
                  direction = "y", 
                  hjust = "left",
                  force = 10,
                  point.padding = 1
  );p

ggsave('HD/sample/plot/OE1_Fib89_peri_macro_volcano.pdf',p,width = 5,height = 4)

VlnPlot(spa,paste0('IGFBP',2:5))

#################################################
