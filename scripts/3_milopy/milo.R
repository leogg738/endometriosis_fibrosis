library(ggbeeswarm)
library(dplyr)
milo <- read.csv("milo_withhor.csv",row.names = 1)
milo %>%
  filter(!is.na(level1_anno)) %>%
  group_by(level1_anno) %>%
  ## Fix organ naming and order 
  mutate(organ=factor(organ, levels=c("cEuE",'EuE','EcE','EcPA','OE'))) %>%
  mutate(mean_logFC = median(logFC)) %>%
  ungroup() %>%
  arrange(- mean_logFC) %>%
  ungroup()  %>%
  group_by(organ, level1_anno) %>%
  mutate(mean_logFC = median(logFC)) %>%
  ungroup() %>%
  mutate(anno_group=factor(level1_anno, levels=unique(level1_anno))) %>%
  ggplot(aes(anno_group, logFC,  fill=organ, color=organ)) +
  geom_quasirandom(size=0.8) +
  geom_point(data= . %>% distinct(organ, anno_group, mean_logFC), aes(x=anno_group, y=mean_logFC), color="black")  +
  facet_grid(.~organ, scales="free_x") +
  coord_flip() +
  #scale_color_manual(values=organ_palette) +
  #scale_fill_manual(values=organ_palette) +
  guides(color="none", fill="none") +
  geom_hline(yintercept=0, linetype=2) +
  theme_bw(base_size=18) +
  xlab("") + ylab("log-Fold with vs without") +
  scale_y_continuous(breaks=seq(-3,3, by=1)) 

anno_group_order <- c("Epithelial","Mesenchymal","T and NK cells","B and Plasma cells","Endothelial","Myeloid")

pl_df <- milo %>%
  ## Reorder annotation names by median FC
  group_by(nhood_anno) %>%
  mutate(mean_logFC = median(logFC)) %>%
  ungroup() %>%
  arrange(- mean_logFC) %>%
  mutate(nhood_anno=factor(nhood_anno, levels=unique(nhood_anno))) %>%
  ## Calculate median per organ, to plot
  group_by(organ, nhood_anno) %>%
  mutate(mean_logFC = median(logFC)) %>%
  ungroup() %>%
  mutate(anno_group=factor(level1_anno, levels=anno_group_order)) %>%
  filter(!is.na(anno_group)) 

alpha=0.1
set.seed(12345)
pl1 <- pl_df %>%
  mutate(organ=factor(organ, levels=c("cEuE",'EuE','EcE','EcPA','OE'))) %>%
  mutate(organ_color=ifelse(SpatialFDR < alpha, as.character(organ), NA)) %>%
  ggplot(aes(nhood_anno, logFC)) +
  geom_quasirandom(size=0.5, color="grey") +
  geom_quasirandom(data=. %>% filter(SpatialFDR < alpha), size=0.7, aes(color=organ_color)) +
  geom_point(data= . %>% distinct(organ, nhood_anno, anno_group, mean_logFC), aes(x=nhood_anno, y=mean_logFC), color="black")  +
  facet_grid(anno_group~organ, scales="free", space="free_y") +
  coord_flip() +
  #scale_color_manual(values=organ_palette) +
  #scale_fill_manual(values=organ_palette) +
  guides(color="none", fill="none") +
  geom_hline(yintercept=0, linetype=2) +
  theme_bw(base_size=18) +
  xlab("") + ylab("log-Fold with vs without") +
  scale_y_continuous(breaks=seq(-3,3, by=1)) +
  theme(strip.text.y=element_text(angle=0))

pl1 
