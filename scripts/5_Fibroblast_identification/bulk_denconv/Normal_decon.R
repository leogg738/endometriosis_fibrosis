suppressWarnings(library(BayesPrism))
library(tidyverse)
library(Seurat)

scdat <- schard::h5ad2seurat('HD/EMref_fordeconv_noHor_onlyEcEandOE_sampled2000.h5ad') 

expr <- t(as.matrix(scdat@assays$RNA@counts))

cell.type.labels <- as.vector(scdat@meta.data$level3_reordered)
cell.state.labels <- as.vector(scdat@meta.data$level3_reordered)
plot.cor.phi(input=expr,
             input.labels=cell.state.labels,
             title="cell state correlation",
             #specify pdf.prefix if need to output to pdf
             #pdf.prefix="gbm.cor.cs", 
             cexRow=0.2, cexCol=0.2,
             margins=c(2,2))

sc.stat <- plot.scRNA.outlier(
  input=expr, #make sure the colnames are gene symbol or ENSMEBL ID 
  cell.type.labels=cell.type.labels,
  species="hs", #currently only human(hs) and mouse(mm) annotations are supported
  return.raw=TRUE #return the data used for plotting. 
  #pdf.prefix="gbm.sc.stat" specify pdf.prefix if need to output to pdf
)

sc.dat.filtered <- cleanup.genes (input=expr,
                                  input.type="count.matrix",
                                  species="hs", 
                                  gene.group=c( "Rb","Mrp","other_Rb","chrM","MALAT1","chrX","chrY") ,
                                  exp.cells=5)
#dim(sc.dat.filtered)


sc.dat.filtered.pc <-  select.gene.type (sc.dat.filtered,
                                         gene.type = "protein_coding")

# Select marker genes (Optional)
# performing pair-wise t test for cell states from different cell types 
# seems to perform better

diff.exp.stat <- get.exp.stat(sc.dat=expr[,colSums(expr>0)>3],# filter genes to reduce memory use
                              cell.type.labels=cell.type.labels,
                              cell.state.labels=cell.state.labels,
                              #psuedo.count=0.1, #a numeric value used for log2 transformation. =0.1 for 10x data, =10 for smart-seq. Default=0.1.
                              cell.count.cutoff=50, # a numeric value to exclude cell state with number of cells fewer than this value for t test. Default=50.
                              n.cores=20 #number of threads
)

sc.dat.filtered.pc.sig <- select.marker (sc.dat=sc.dat.filtered.pc,
                                         stat=diff.exp.stat,
                                         pval.max=0.05,
                                         lfc.min=0.1)

saveRDS(sc.dat.filtered.pc.sig,'bulk-rna/sc_dat_filtered_pc_sig.rds')
