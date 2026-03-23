#package
{
  library(data.table)
  library(survival)
  library(survminer)
  library(dplyr)
  library(rlist)
  library(stringr)
  library(clusterProfiler)
  library(ggplot2)
  library(ggrepel)
  library(ggthemes) 
  library(scales) 
  library(patchwork) 
  library(openxlsx)  
  library(GSVA)
  library(fgsea)
  library(GSEABase)
  library(ComplexHeatmap)
  library(enrichplot)
  library(forestploter)
  library(metafor)
  library(Seurat)
  library(harmony)
  library(AUCell)
  library(SummarizedExperiment)
  library(CellChat)
  library(tidyr)
  library(effsize)
  library(ggsignif)
  library(org.Mm.eg.db)
  library(org.Hs.eg.db)
  library(msigdbr)
}

#function
{
  groupMeans <- function(mat, groups = NULL, na.rm = TRUE, sparse = FALSE){
    stopifnot(!is.null(groups))
    stopifnot(length(groups) == ncol(mat))
    gm <- lapply(unique(groups), function(x) {
      if (sparse) {
        Matrix::rowMeans(mat[, which(groups == x), drop = F], na.rm = na.rm) 
      }
      else {
        rowMeans(mat[, which(groups == x), drop = F], na.rm = na.rm) 
      }
    }) %>% Reduce("cbind", .)
    colnames(gm) <- unique(groups)
    return(gm)
  }
}

#color
{
  color_group <- c('C1'="#B25153",'C2'='#0E6EB8')
  color_SQLE <- c('SQLE_hi'='#F9C556','SQLE_low'='#376FB3')
  color_KI <- c('KI_sqle'='#F9C556','WT'='#376FB3')
  color_response <- c('CR'='#4882A7','PR'='#97BFD3','SD'='#6EAE73','PD'='#C14434')
  color_celltype <- c('T cells'='#1F77B4',
                      'NK cells'='#259D25',
                      'B cells'='#FF9896',
                      'Plasma'= '#984EA3',
                      'Myeloid'='#AFC8E8',
                      'MAST'='#FFBB77',
                      'Endothelial'='#DAD500',
                      'Fibroblasts'="#A65628",
                      'Prolif.'="#D62728",
                      'Epithelial'="#FF8314")
  color_mmu_celltype <- c('T cells'='#1F77B4',
                          'NK cells'='#259D25',
                          'B cells'='#FF9896',
                          'Monocyte'='#DC7B3E',
                          'Macrophage'='#aec7e8',
                          'DC'='#9668BC',
                          'Neutrophil'='#856F4B',
                          'Prolif.'="#D62728",
                          'Endothelial'='#DAD500',
                          'Fibroblast'="#A65628",
                          'Epithelial'="#FF8314",
                          'Smooth muscle cells'='#007175'
  )
}