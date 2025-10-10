#!/usr/bin/env Rscript

# 加载必要的包
suppressMessages({
  library(Seurat)
  library(SingleCellExperiment)
  library(dplyr)
  library(ggplot2)
  library(nichenetr)
  library(multinichenetr)
  library(EnvStats)
})

# 设置随机种子保证可重复性
set.seed(1234)

# 定义输入输出路径
input_h5ad <- "HD/EM_all_immune_withEndo_nohor_for_lesion_cellchat.h5ad"
output_path <- "HD/EcEvsEuE_immune_withEndo_nohor_multinichenet_output.rds"

# 读取数据并预处理
message("Reading and processing data...")
sce <- schard::h5ad2seurat(input_h5ad)

# 简化细胞类型注释
sce@meta.data$anno_for_nichechat <- ifelse(
  sce@meta.data$level3_reordered %in% 
    c('Epi_Basalis','Epi_Glandular','Epi_Luminal','Epi_preGlandular'),
  'Epithelial',
  sce@meta.data$level3_reordered
)
sce@meta.data$anno_for_nichechat <- gsub('/', '_', sce@meta.data$anno_for_nichechat)

# 转换数据格式
message("Converting to SingleCellExperiment...")
sce <- Seurat::as.SingleCellExperiment(sce, assay = "RNA")
sce <- alias_to_symbol_SCE(sce, "human") %>% makenames_SCE()

# 加载NicheNet数据库
message("Loading NicheNet databases...")
lr_network_all <- readRDS("../Nichenet/lr_network_human_allInfo_30112033.rds") %>% 
  mutate(
    ligand = convert_alias_to_symbols(ligand, organism = "human"), 
    receptor = convert_alias_to_symbols(receptor, organism = "human")
  ) %>% 
  mutate(ligand = make.names(ligand), receptor = make.names(receptor)) 

lr_network <- lr_network_all %>% distinct(ligand, receptor)

# 加载配体-靶点矩阵
ligand_target_matrix <- readRDS("../Nichenet/ligand_target_matrix_nsga2r_final.rds")
colnames(ligand_target_matrix) <- convert_alias_to_symbols(colnames(ligand_target_matrix), organism = "human") %>% make.names()
rownames(ligand_target_matrix) <- convert_alias_to_symbols(rownames(ligand_target_matrix), organism = "human") %>% make.names()
lr_network <- lr_network %>% filter(ligand %in% colnames(ligand_target_matrix))
ligand_target_matrix <- ligand_target_matrix[, unique(lr_network$ligand)]

# 设置分析参数
message("Setting analysis parameters...")
sample_id <- "sample"
group_id <- "Lesion_binary"
celltype_id <- "anno_for_nichechat"
batches <- "Dataset"
contrasts_oi <- c("'EcE-EuE','EuE-EcE'")
contrast_tbl <- tibble(
  contrast = c('EcE-EuE','EuE-EcE'), 
  group = c("EcE","EuE")
)

# 确定发送者和接收者细胞类型
message("Identifying sender/receiver cell types...")
senders_oi <- unique(colData(sce)[[celltype_id]])
receivers_oi <- unique(colData(sce)[[celltype_id]])

# 过滤数据
#sce <- sce[, colData(sce)[[celltype_id]] %in% c(senders_oi, receivers_oi)]
sce = sce[, SummarizedExperiment::colData(sce)[,group_id] %in% c('EcE','EuE')]

# 获取丰度信息
message("Calculating abundance...")
min_cells <- 10
abundance_info <- get_abundance_info(
  sce = sce, 
  sample_id = sample_id, 
  group_id = group_id, 
  celltype_id = celltype_id, 
  min_cells = min_cells, 
  senders_oi = senders_oi, 
  receivers_oi = receivers_oi, 
  batches = batches
)

# 过滤低频细胞类型
abundance_df_summarized = abundance_info$abundance_data %>% 
  mutate(keep = as.logical(keep)) %>% 
  group_by(group_id, celltype_id) %>% 
  summarise(samples_present = sum((keep)))

celltypes_absent_one_condition = abundance_df_summarized %>% 
  filter(samples_present == 0) %>% pull(celltype_id) %>% unique() 

celltypes_present_one_condition = abundance_df_summarized %>% 
  filter(samples_present >= 2) %>% pull(celltype_id) %>% unique() 

condition_specific_celltypes = intersect(
  celltypes_absent_one_condition, 
  celltypes_present_one_condition)

total_nr_conditions = SummarizedExperiment::colData(sce)[,group_id] %>% 
  unique() %>% length() 

absent_celltypes = abundance_df_summarized %>% 
  filter(samples_present < 2) %>% 
  group_by(celltype_id) %>% 
  count() %>% 
  filter(n == total_nr_conditions) %>% 
  pull(celltype_id)

print("condition-specific celltypes:")
## [1] "condition-specific celltypes:"
print(condition_specific_celltypes)
## character(0)

print("absent celltypes:")
## [1] "absent celltypes:"
print(absent_celltypes)
## character(0)

senders_oi = senders_oi %>% 
  setdiff(union(absent_celltypes, condition_specific_celltypes))
receivers_oi = receivers_oi %>% 
  setdiff(union(absent_celltypes, condition_specific_celltypes))

sce = sce[, SummarizedExperiment::colData(sce)[,celltype_id] %in% 
            c(senders_oi, receivers_oi)
]

# 获取表达分数
message("Calculating expression fractions...")
min_sample_prop <- 0.50
fraction_cutoff <- 0.05
frq_list <- get_frac_exprs(
  sce = sce, 
  sample_id = sample_id, 
  celltype_id = celltype_id, 
  group_id = group_id, 
  batches = batches, 
  min_cells = min_cells, 
  fraction_cutoff = fraction_cutoff, 
  min_sample_prop = min_sample_prop
)

genes_oi <- frq_list$expressed_df %>% 
  filter(expressed == TRUE) %>% 
  pull(gene) %>% 
  unique()
sce <- sce[genes_oi, ]

# 处理丰度和表达信息
message("Processing abundance and expression info...")
abundance_expression_info <- process_abundance_expression_info(
  sce = sce, 
  sample_id = sample_id, 
  group_id = group_id, 
  celltype_id = celltype_id, 
  min_cells = min_cells, 
  senders_oi = senders_oi, 
  receivers_oi = receivers_oi, 
  lr_network = lr_network, 
  batches = batches, 
  frq_list = frq_list, 
  abundance_info = abundance_info
)

# 差异表达分析
message("Performing differential expression analysis...")
DE_info <- get_DE_info(
  sce = sce, 
  sample_id = sample_id, 
  group_id = group_id, 
  celltype_id = celltype_id, 
  batches = batches, 
  covariates = NA, 
  contrasts_oi = contrasts_oi, 
  min_cells = min_cells, 
  expressed_df = frq_list$expressed_df
)

# 使用标准p值（非经验p值）
celltype_de <- DE_info$celltype_de$de_output_tidy

# 组合发送者和接收者的DE结果
message("Combining sender-receiver DE...")
sender_receiver_de <- combine_sender_receiver_de(
  sender_de = celltype_de,
  receiver_de = celltype_de,
  senders_oi = senders_oi,
  receivers_oi = receivers_oi,
  lr_network = lr_network
)

# 配体活动分析
message("Calculating ligand activities...")
logFC_threshold <- 0.50
p_val_threshold <- 0.05
p_val_adj <- TRUE 
top_n_target <- 250

verbose = TRUE
cores_system = 8
n.cores = min(cores_system, celltype_de$cluster_id %>% unique() %>% length()) 

ligand_activities_targets_DEgenes = suppressMessages(suppressWarnings(
  get_ligand_activities_targets_DEgenes(
    receiver_de = celltype_de,
    receivers_oi = intersect(receivers_oi, celltype_de$cluster_id %>% unique()),
    ligand_target_matrix = ligand_target_matrix,
    logFC_threshold = logFC_threshold,
    p_val_threshold = p_val_threshold,
    p_val_adj = p_val_adj,
    top_n_target = top_n_target,
    verbose = verbose, 
    n.cores = n.cores
  )
))

# 生成分组表
message("Generating prioritization tables...")
ligand_activity_down = FALSE
sender_receiver_tbl = sender_receiver_de %>% distinct(sender, receiver)
metadata_combined <- as_tibble(colData(sce))
grouping_tbl = metadata_combined[,c(sample_id, group_id)] %>% 
  tibble::as_tibble() %>% distinct()
colnames(grouping_tbl) = c("sample","group")

# 生成优先表
prioritization_tables = suppressMessages(generate_prioritization_tables(
  sender_receiver_info = abundance_expression_info$sender_receiver_info,
  sender_receiver_de = sender_receiver_de,
  ligand_activities_targets_DEgenes = ligand_activities_targets_DEgenes,
  contrast_tbl = contrast_tbl,
  sender_receiver_tbl = sender_receiver_tbl,
  grouping_tbl = grouping_tbl,
  scenario = "regular", # all prioritization criteria will be weighted equally
  fraction_cutoff = fraction_cutoff, 
  abundance_data_receiver = abundance_expression_info$abundance_data_receiver,
  abundance_data_sender = abundance_expression_info$abundance_data_sender,
  ligand_activity_down = ligand_activity_down
))

# 计算相关性
message("Calculating ligand-target correlations...")
lr_target_prior_cor <- lr_target_prior_cor_inference(
  receivers_oi = prioritization_tables$group_prioritization_tbl$receiver %>% unique(), 
  abundance_expression_info = abundance_expression_info, 
  celltype_de = celltype_de, 
  grouping_tbl = grouping_tbl, 
  prioritization_tables = prioritization_tables, 
  ligand_target_matrix = ligand_target_matrix, 
  logFC_threshold = logFC_threshold, 
  p_val_threshold = p_val_threshold, 
  p_val_adj = p_val_adj
)


# 保存结果
message("Saving results...")
multinichenet_output = list(
  celltype_info = abundance_expression_info$celltype_info,
  celltype_de = celltype_de,
  sender_receiver_info = abundance_expression_info$sender_receiver_info,
  sender_receiver_de =  sender_receiver_de,
  ligand_activities_targets_DEgenes = ligand_activities_targets_DEgenes,
  prioritization_tables = prioritization_tables,
  grouping_tbl = grouping_tbl,
  lr_target_prior_cor = lr_target_prior_cor
) 
multinichenet_output = make_lite_output(multinichenet_output)

saveRDS(multinichenet_output, output_path)

message(paste0("Analysis complete! Results saved to: ", output_path))