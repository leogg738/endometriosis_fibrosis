library(Seurat)
library(SingleCellExperiment)
library(dplyr)
library(ggplot2)
library(nichenetr)
library(multinichenetr)


multinichenet_output <- readRDS('HD/EcEvsEuE_immune_withEndo_nohor_multinichenet_output.rds')
 
prioritized_tbl_oi_all = get_top_n_lr_pairs(
  multinichenet_output$prioritization_tables,
  senders_oi = c('EnS_eS','EnS_dS','Epithelial','Epi_Ciliated'),
  receivers_oi = c('Tnaive_cm_CD4','Tem_CD4','Trm_CD4_Th17','Treg_CD4','Trm_em_CD8','Trm_em_CD8_GZMK',
                   'Trm_CD8_ITGAE','Temra_CD8_GNLY','Trm_em_CD8_MT','T_gdT','MAIT','NK_CD16','NK_CD56bright','ILC3',
                   'B_Naive','B_Memory','B_GC','B_Plasma',
                   'Monocyte','Macrophage_IL1B','Macrophage_CLEC5A','Macrophage_ADM','Macrophage_LYVE1','Macrophage_TREM2','Macrophage_MHCII',
                   'pDC', 'cDC2','cDC1','Mast'
  ),
  top_n = 50, 
  rank_per_group = FALSE
)


prioritized_tbl_oi = 
  multinichenet_output$prioritization_tables$group_prioritization_tbl %>%
  filter(id %in% prioritized_tbl_oi_all$id) %>%
  distinct(id, sender, receiver, ligand, receptor, group) %>% 
  left_join(prioritized_tbl_oi_all)
prioritized_tbl_oi$prioritization_score[is.na(prioritized_tbl_oi$prioritization_score)] = 0

senders_receivers = union(prioritized_tbl_oi$sender %>% unique(), prioritized_tbl_oi$receiver %>% unique()) %>% sort()

c('Tnaive/cm_CD4':'#c05ffe',
'Tem_CD4':'#7f07ec',
'Trm_CD4_Th17':'#1c083e',
'Treg_CD4':'#f8815f',
'Trm/em_CD8':'#246985',
'Trm/em_CD8_GZMK':'#2744c0',
'Trm_CD8_ITGAE':'#5ca2cc',
'Temra_CD8_GNLY':'#5e0930',
'Trm/em_CD8_MT':'#5d3b54',
'T_gdT':'#3eadb4',
'MAIT':'#20b595',
'NK_CD16':'#0b1d0d',
'NK_CD56bright':'#3e8b08',
'ILC3':'#768b01',
'T/NK_Cycling':'#c05ffe',

'B_Naive':'#9a0217',
'B_Memory':'#f0b38f',
'B_GC':'#e1cf37',
'B_Plasma':'#d5548d',

'Monocyte':'#5cae07',
'Macrophage_IL1B':'#476626',
'Macrophage_CLEC5A':'#c9f8ce',
'Macrophage_ADM':'#8ed8cf',
'Macrophage_LYVE1':'#a3ef01',
'Macrophage_TREM2':'#3fc5a9',
'Macrophage_MHCII':'#294879',
'pDC':'#bcb095',
'cDC2':'#8b533e',
'cDC1':'#ceda65',
'Mast':'#816d90',
'Myeloid_Cycling':'#e6a418',
'EnS_eS':'#efc034',
'EnS_dS':'#ef972b',
'Epi_Luminal':'#7acaf1',
'Epi_Ciliated':'#fddd2c',)






colors_sender = c('Tnaive_cm_CD4'='#c05ffe',
                  'Tem_CD4'='#7f07ec',
                  'Trm_CD4_Th17'='#1c083e',
                  'Treg_CD4'='#f8815f',
                  'Trm_em_CD8'='#246985',
                  'Trm_em_CD8_GZMK'='#2744c0',
                  'Trm_CD8_ITGAE'='#5ca2cc',
                  'Temra_CD8_GNLY'='#5e0930',
                  'Trm_em_CD8_MT'='#5d3b54',
                  'T_gdT'='#3eadb4',
                  'MAIT'='#20b595',
                  'NK_CD16'='#0b1d0d',
                  'NK_CD56bright'='#3e8b08',
                  'ILC3'='#768b01',
                  
                  'B_Naive'='#9a0217',
                  'B_Memory'='#f0b38f',
                  'B_GC'='#e1cf37',
                  'B_Plasma'='#d5548d',
                  
                  'Monocyte'='#5cae07',
                  'Macrophage_IL1B'='#476626',
                  'Macrophage_CLEC5A'='#c9f8ce',
                  'Macrophage_ADM'='#8ed8cf',
                  'Macrophage_LYVE1'='#a3ef01',
                  'Macrophage_TREM2'='#3fc5a9',
                  'Macrophage_MHCII'='#294879',
                  'pDC'='#bcb095',
                  'cDC2'='#8b533e',
                  'cDC1'='#ceda65',
                  'Mast'='#816d90',
                  'Myeloid_Cycling'='#e6a418',
                  'EnS_eS'='#efc034',
                  'EnS_dS'='#ef972b',
                  'Epithelial'='#7acaf1',
                  'Epi_Ciliated'='#fddd2c')

colors_receiver = c('Tnaive_cm_CD4'='#c05ffe',
                    'Tem_CD4'='#7f07ec',
                    'Trm_CD4_Th17'='#1c083e',
                    'Treg_CD4'='#f8815f',
                    'Trm_em_CD8'='#246985',
                    'Trm_em_CD8_GZMK'='#2744c0',
                    'Trm_CD8_ITGAE'='#5ca2cc',
                    'Temra_CD8_GNLY'='#5e0930',
                    'Trm_em_CD8_MT'='#5d3b54',
                    'T_gdT'='#3eadb4',
                    'MAIT'='#20b595',
                    'NK_CD16'='#0b1d0d',
                    'NK_CD56bright'='#3e8b08',
                    'ILC3'='#768b01',
                    
                    'B_Naive'='#9a0217',
                    'B_Memory'='#f0b38f',
                    'B_GC'='#e1cf37',
                    'B_Plasma'='#d5548d',
                    
                    'Monocyte'='#5cae07',
                    'Macrophage_IL1B'='#476626',
                    'Macrophage_CLEC5A'='#c9f8ce',
                    'Macrophage_ADM'='#8ed8cf',
                    'Macrophage_LYVE1'='#a3ef01',
                    'Macrophage_TREM2'='#3fc5a9',
                    'Macrophage_MHCII'='#294879',
                    'pDC'='#bcb095',
                    'cDC2'='#8b533e',
                    'cDC1'='#ceda65',
                    'Mast'='#816d90',
                    'Myeloid_Cycling'='#e6a418',
                    'EnS_eS'='#efc034',
                    'EnS_dS'='#ef972b',
                    'Epithelial'='#7acaf1',
                    'Epi_Ciliated'='#fddd2c')

circos_list = make_circos_group_comparison(prioritized_tbl_oi,colors_sender, colors_receiver)

circos_list$EcE
circos_list$EuE
circos_list$legend
pdf('HD/EM_immune_nohor_OE_chord.pdf',width =6,height = 6)
circos_list$OE
dev.off()
pdf('HD/EM_immune_nohor_OE_chord_legend.pdf',width =6,height = 6)
circos_list$legend
dev.off()

group_oi = "EcE"
prioritized_tbl_oi_A_50 = prioritized_tbl_oi_all %>% 
  filter(group == group_oi) 
prioritized_tbl_oi_A_50 = get_top_n_lr_pairs(
  multinichenet_output$prioritization_tables, 
  50, 
  groups_oi = group_oi) 
circos_list = make_circos_group_comparison(prioritized_tbl_oi_A_50,colors_sender, colors_receiver)
circos_list$EcE
pdf('HD/EM_immune_nohor_EcE_chord.pdf',width =6,height = 6)
circos_list$EcE
dev.off()

pdf('HD/EM_immune_nohor_EcE_chord_legend.pdf',width =6,height = 6)
circos_list$legend
dev.off()

group_oi = "EuE"
prioritized_tbl_oi_B_50 = prioritized_tbl_oi_all %>% 
  filter(group == group_oi) 

prioritized_tbl_oi_B_50 = get_top_n_lr_pairs(
  multinichenet_output$prioritization_tables, 
  50, 
  groups_oi = group_oi) 
circos_list = make_circos_group_comparison(prioritized_tbl_oi_B_50,colors_sender, colors_receiver)
circos_list$EuE



table(senders_receivers)

prioritized_tbl_oi_50 = get_top_n_lr_pairs(
  multinichenet_output$prioritization_tables, 
  50,
  senders_oi = c('EnS_eS','EnS_dS','Epithelial','Epi_Ciliated'),
  groups_oi = 'EcE',  
  rank_per_group = F,
  receivers_oi = c('Tnaive_cm_CD4','Tem_CD4','Trm_CD4_Th17','Treg_CD4','Trm_em_CD8','Trm_em_CD8_GZMK',
                   'Trm_CD8_ITGAE','Temra_CD8_GNLY','Trm_em_CD8_MT','T_gdT','MAIT','NK_CD16','NK_CD56bright','ILC3',
                   'B_Naive','B_Memory','B_GC','B_Plasma',
                   'Monocyte','Macrophage_IL1B','Macrophage_CLEC5A','Macrophage_ADM','Macrophage_LYVE1','Macrophage_TREM2','Macrophage_MHCII',
                   'pDC', 'cDC2','cDC1','Mast'
  ))

circos_list = make_circos_group_comparison(prioritized_tbl_oi_50,colors_sender, colors_receiver)
pdf('EcEvsEuE_immune_withendo_multinichenet_chord.pdf',width = 6,height = 6)
circos_list$EcE
dev.off()
pdf('EcEvsEuE_immune_withendo_multinichenet_chord_legend.pdf',width = 6,height = 6)
circos_list$legend
dev.off()

prioritized_tbl_oi_50 = get_top_n_lr_pairs(
  multinichenet_output$prioritization_tables, 
  top_n = 50,
  senders_oi = c('EnS_eS','EnS_dS','Epithelial','Epi_Ciliated'),
  #groups_oi = 'EcE',  
  rank_per_group = F,
  receivers_oi = c('Tnaive_cm_CD4','Tem_CD4','Trm_CD4_Th17','Treg_CD4','Trm_em_CD8','Trm_em_CD8_GZMK',
                   'Trm_CD8_ITGAE','Temra_CD8_GNLY','Trm_em_CD8_MT','T_gdT','MAIT','NK_CD16','NK_CD56bright','ILC3',
                   'B_Naive','B_Memory','B_GC','B_Plasma',
                   'Monocyte','Macrophage_IL1B','Macrophage_CLEC5A','Macrophage_ADM','Macrophage_LYVE1','Macrophage_TREM2','Macrophage_MHCII',
                   'pDC', 'cDC2','cDC1','Mast'
  ))

circos_list = make_circos_group_comparison(prioritized_tbl_oi_50,colors_sender, colors_receiver)
pdf('EuEvsEcE_immune_withendo_multinichenet_chord.pdf',width = 6,height = 6)
circos_list$EuE
dev.off()
pdf('EuEvsEcE_immune_withendo_multinichenet_chord_legend.pdf',width = 6,height = 6)
circos_list$legend
dev.off()



multinichenet_output2 <- readRDS('HD/OEvsEuE_immune_withEndo_nohor_multinichenet_output.rds')

prioritized_tbl_oi_all = get_top_n_lr_pairs(
  multinichenet_output2$prioritization_tables, 
  groups_oi = 'OE',
  top_n = 50, 
  senders_oi = c('EnS_eS','EnS_dS','Epithelial','Epi_Ciliated'),
  receivers_oi = c('Tnaive_cm_CD4','Tem_CD4','Trm_CD4_Th17','Treg_CD4','Trm_em_CD8','Trm_em_CD8_GZMK',
                   'Trm_CD8_ITGAE','Temra_CD8_GNLY','Trm_em_CD8_MT','T_gdT','MAIT','NK_CD16','NK_CD56bright','ILC3',
                   'B_Naive','B_Memory','B_GC','B_Plasma',
                   'Monocyte','Macrophage_IL1B','Macrophage_CLEC5A','Macrophage_ADM','Macrophage_LYVE1','Macrophage_TREM2','Macrophage_MHCII',
                   'pDC', 'cDC2','cDC1','Mast'
  ),
  rank_per_group = FALSE
)
prioritized_tbl_oi = 
  multinichenet_output2$prioritization_tables$group_prioritization_tbl %>%
  filter(id %in% prioritized_tbl_oi_all$id) %>%
  distinct(id, sender, receiver, ligand, receptor, group) %>% 
  left_join(prioritized_tbl_oi_all)
prioritized_tbl_oi$prioritization_score[is.na(prioritized_tbl_oi$prioritization_score)] = 0

circos_list = make_circos_group_comparison(prioritized_tbl_oi_all,colors_sender, colors_receiver)
pdf('OEvsEuE_immune_withendo_multinichenet_chord.pdf',width = 6,height = 6)
circos_list$OE
dev.off()
pdf('OEvsEuE_immune_withendo_multinichenet_chord_legend.pdf',width = 6,height = 6)
circos_list$legend

prioritized_tbl_oi_all = get_top_n_lr_pairs(
  multinichenet_output2$prioritization_tables, 
  groups_oi = 'EuE',
  top_n = 50, 
  senders_oi = c('EnS_eS','EnS_dS','Epithelial','Epi_Ciliated'),
  receivers_oi = c('Tnaive_cm_CD4','Tem_CD4','Trm_CD4_Th17','Treg_CD4','Trm_em_CD8','Trm_em_CD8_GZMK',
                   'Trm_CD8_ITGAE','Temra_CD8_GNLY','Trm_em_CD8_MT','T_gdT','MAIT','NK_CD16','NK_CD56bright','ILC3',
                   'B_Naive','B_Memory','B_GC','B_Plasma',
                   'Monocyte','Macrophage_IL1B','Macrophage_CLEC5A','Macrophage_ADM','Macrophage_LYVE1','Macrophage_TREM2','Macrophage_MHCII',
                   'pDC', 'cDC2','cDC1','Mast'
  ),
  rank_per_group = FALSE
)
circos_list = make_circos_group_comparison(prioritized_tbl_oi_all,colors_sender, colors_receiver)
pdf('EuEvsOE_immune_withendo_multinichenet_chord.pdf',width = 6,height = 6)
circos_list$EuE
dev.off()
pdf('EuEvsOE_immune_withendo_multinichenet_chord_legend.pdf',width = 6,height = 6)
circos_list$legend
dev.off()
