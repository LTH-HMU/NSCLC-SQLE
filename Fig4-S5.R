
object_mmu <- readRDS('scobject_mmu.rds')

# Fig4B
DimPlot(object_mmu,raster = T,pt.size = 1.5,group.by = 'celltype_0',cols = color_mmu_celltype,label = T,label.size = 6)

# Fig4C
{
  diff <- FindMarkers(subset(object_mmu,subset=celltype_sub=='Epithelial'),group.by = 'sample',ident.1 = 'KI_Sqle',
                      test.use = "wilcox",logfc.threshold = 0,min.pct = 0.02)
  diff$gene <- rownames(diff)
  diff <- data.table(diff)
  
  bp1 <- enrichGO(diff[avg_log2FC>0.25&p_val<0.05,gene],keyType="SYMBOL",ont="BP",OrgDb="org.Mm.eg.db")
  bp2 <- enrichGO(diff[avg_log2FC<(-0.25)&p_val<0.05,gene],keyType="SYMBOL",ont="BP",OrgDb="org.Mm.eg.db")
  SQLE_hi_select <-c('response to oxidative stress',
                     'regulation of ATP-dependent activity',
                     'regulation of epithelial cell proliferation',
                     "positive regulation of wound healing",
                     'nicotinamide nucleotide metabolic process'
  )
  
  SQLE_low_select <-c('antigen processing and presentation',
                      'regulation of immune effector process',
                      'antigen processing and presentation of exogenous antigen',
                      'regulation of peptidase activity',
                      'myeloid leukocyte migration',
                      'positive regulation of leukocyte cell-cell adhesion',
                      'positive regulation of lymphocyte activation',
                      'leukocyte migration'
  )
  
  plot_data <- rbind(data.table(bp2[Description%in%SQLE_low_select,],label='WT'),
                     data.table(bp1[Description%in%SQLE_hi_select,],label='KI_Sqle'))
  plot_data$q <- -log10(plot_data$qvalue)
  plot_data$Description <- factor(plot_data$Description,levels = rev(plot_data$Description))
  plot_data[label=='KI_Sqle','q'] <- -(plot_data[label=='KI_Sqle',q])
  up <- plot_data[label=='KI_Sqle',]
  down <- plot_data[label=='WT',]
  
  ggplot(plot_data,aes(x =q, y = Description, fill = label)) + 
    geom_col(alpha=0.6) + 
    theme_bw()+
    scale_fill_manual(values = color_KI)+
    geom_text(data = up,aes(x = -0.2, y = Description, label = Description),size = 2,hjust = 1)+
    geom_text(data = down,aes(x = 0.2, y = Description, label = Description),size = 2,hjust = 0)+
    labs(x = '-log10(qvalue)', y = ' ', title = 'Epithelial cells KI vs WT') + 
    theme(axis.text.x=element_text(size = 6,colour = 'black'),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.border = element_blank(),
          axis.line.x = element_line(color = 'black',linewidth  = 0.235),
          axis.title.y = element_text(size = 6),
          axis.title.x = element_text(size = 6),
          plot.title = element_text(hjust=0.5,size = 8),
          legend.position = 'right',
          legend.text = element_text(size = 6),
          legend.title = element_blank(),
          legend.key.size = unit(0.1, "inches")
    )
}

# Fig4D
{
  use_ligand <- c('H2-D1','H2-K1','H2-Q7','H2-Aa','H2-Ab1','H2-Eb1')
  VlnPlot(subset(object_mmu,subset=celltype_sub=='Epithelial'),features = use_ligand,cols=color_KI,
          group.by="sample",fill.by="ident",
          stack = T,flip=T,adjust=1)+
    ylab("Expression")+xlab("")+ggtitle("Epithelial")+
    theme(title=element_text(size = 6),
          axis.text.x=element_text(size = 6,colour = 'black',angle = 45,hjust = 1),
          axis.title.y = element_text(size = 8),
          axis.title.x = element_text(size = 8),
          axis.text.y = element_text(size = 6,colour = 'black'),
          axis.line = element_line(linewidth  = 0.235),
          axis.ticks = element_line(linewidth  = 0.235),
          strip.text=element_text(size=6)
    )+NoLegend()+
    stat_signif(comparisons = list(c("KI_Sqle","WT")),
                textsize=2,y_position=0.5,map_signif_level=T,tip_length=0)
}

# Fig4E
{
  load(file = 'msigDB_Hallmark_mmu.rda')
  inflammatory_genes_mmu <- msigdb_Hallmark_mmu[gs_name=='HALLMARK_INFLAMMATORY_RESPONSE',gene_symbol]
  
  use_mat <- GetAssayData(object_mmu_epi,layer = 'data')
  use_cellrank <- AUCell_buildRankings(use_mat, nCores=8, plotStats=TRUE)
  use_score <- AUCell_calcAUC(inflammatory_genes_mmu, use_cellrank,aucMaxRank=5000)
  plot_data <- object_mmu_epi_meta
  plot_data$score <- assay(use_score)[1,]
  
  ggplot(plot_data,aes(x=sample,y=score))+
    geom_boxplot(aes(fill=sample),width=0.5,outlier.shape = NA,linewidth  = 0.235)+
    geom_jitter(fill='white',color='black',shape=21,width =0.1,size=0.4,stroke = 0.1)+
    scale_fill_manual(values=color_KI)+
    ylab('')+xlab('')+ggtitle('KI&WT Epithelial cells')+
    theme_classic() +
    stat_compare_means(comparisons=list(c('KI','WT')),
                       method ="wilcox.test",size=2,bracket.size= 0.235)+ 
    theme(
      axis.text.x=element_text(size = 6,colour = 'black'),
      axis.title.y = element_text(size = 8),
      axis.title.x = element_text(size = 8),
      axis.text.y = element_text(size = 6,colour = 'black'),
      axis.line = element_line(linewidth  = 0.235),
      axis.ticks = element_line(linewidth  = 0.235),
      plot.title = element_text(hjust=0.5,size = 8),
      legend.position = 'none'
    )
  
}

# Fig4F
{
  use_obj <- subset(object_mmu,cells=object_mmu_meta[!celltype_sub%in%c('Endothelial','Fibroblast','Smooth muscle cells'),cellid])
  obj_KI <- subset(use_obj,subset=sample=='KI_Sqle')
  obj_WT <- subset(use_obj,subset=sample=='WT')
  
  cellchat_obj_KI <- createCellChat(object = obj_KI@assays$RNA@data,meta = obj_KI@meta.data,group.by = 'celltype_1')
  cellchat_obj_WT <- createCellChat(object = obj_WT@assays$RNA@data,meta = obj_WT@meta.data,group.by = 'celltype_1')
  cellchat_step1 <- function(cellchat){
    cellchat@DB <- CellChatDB.mouse
    cellchat <- subsetData(cellchat)
    cellchat <- identifyOverExpressedGenes(cellchat)
    cellchat <- identifyOverExpressedInteractions(cellchat)
    cellchat <- computeCommunProb(cellchat)
    cellchat <- filterCommunication(cellchat, min.cells = 10)
    cellchat <- computeCommunProbPathway(cellchat)
    cellchat <- aggregateNet(cellchat)
    return(cellchat)
  }
  
  cellchat_obj_KI <- cellchat_step1(cellchat_obj_KI)
  cellchat_obj_WT <- cellchat_step1(cellchat_obj_WT)
  
  cellchat_obj_KI_res <- subsetCommunication(cellchat_obj_KI) %>% data.table()
  cellchat_obj_WT_res <- subsetCommunication(cellchat_obj_WT) %>% data.table()
  
  #WT
  mat <- cellchat_obj_WT@net$weight
  mat2_WT <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2_WT['Epithelial', ] <- mat['Epithelial', ]
  mat2_WT['Epithelial', 'Epithelial'] <- 0
  
  #KI
  mat <- cellchat_obj_KI@net$weight
  mat2_KI <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2_KI['Epithelial', ] <- mat['Epithelial', ]
  mat2_KI['Epithelial', 'Epithelial'] <- 0
  
  color_cellchat <- c(
    "cDC1"='#f7ce9c',
    "cDC2"='#3478b3',
    'tDC'='#b83570',
    'Monocyte'='#E3BE00',
    'Macrophage'='#aec7e8',
    'Neutrophil'='#856F4B',
    'Epithelial'="#FF8314",
    'CD4_naive'='#c8e6c9',
    'CD4_memory'='#9EBEE2',
    'CD4_Th'='#9E76C1',
    'Treg'='#F781BF',
    'CD8_naive'="#0a7b37",
    'CD8_CTL'='#cc101c',
    'GDT'='#C8969A',
    'Prolif.T'='#547689',
    'NK'='#5976ba',
    'B cell'='#FF9896'
  )
  
  mat2_KI_new <- mat2_KI[names(color_cellchat),names(color_cellchat)]
  mat2_WT_new <- mat2_WT[names(color_cellchat),names(color_cellchat)]
  
  netVisual_circle(mat2_WT_new, 
                   color.use=color_cellchat,
                   weight.scale = F,
                   edge.width.max = 12,
                   edge.weight.max = max(c(mat2_WT_new,mat2_KI_new)), title.name = 'WT')
  
  netVisual_circle(mat2_KI_new, 
                   color.use=color_cellchat,
                   weight.scale = F,
                   edge.width.max = 12,
                   edge.weight.max = max(c(mat2_WT_new,mat2_KI_new)), title.name = 'KI_sqle')
}

# Fig4G
{
  plot_data <- object_mmu_T_meta[celltype_1!='NK',]
  plot_data$Cd8a <- GetAssayData(object_mmu_T)['Cd8a',plot_data$cellid]
  plot_data$Gzma <- GetAssayData(object_mmu_T)['Gzma',plot_data$cellid]
  plot_data$Prf1 <- GetAssayData(object_mmu_T)['Prf1',plot_data$cellid]
  plot_data[, MeanValue := rowMeans(.SD), .SDcols = c("Gzma", "Prf1")]
  
  #KI
  ggplot(plot_data[sample=='KI'],aes(x=Cd8a,y=MeanValue))+
    geom_point(color='#F9C556',size=0.5)+
    geom_hline(yintercept = 0.15, linetype = "dashed", color = "#999999",linewidth  = 0.235)+  
    geom_vline(xintercept = 0.15, linetype = "dashed", color = "#999999",linewidth  = 0.235)+  
    theme_classic()+
    xlim(0,3.6)+ylim(0,3.6)+
    ggtitle('KI97 CD8 T cells')+ylab(paste0('Gzma+ Prf1+'))+xlab('Cd8a+')+
    theme(axis.text.x=element_text(size = 6,colour = 'black'),
          axis.title.y = element_text(size = 8),
          axis.title.x = element_text(size = 8),
          axis.text.y = element_text(size = 6,colour = 'black'),
          axis.line = element_line(linewidth  = 0.235),
          axis.ticks = element_line(linewidth  = 0.235),
          plot.title = element_text(hjust=0.5,size = 8),
          legend.text = element_text(size = 6),
          legend.title = element_text(size = 6),
          legend.key.size = unit(0.1, "inches"),
          strip.text=element_text(size=8),
          strip.background=element_blank()
    )
  
  #WT
  ggplot(plot_data[sample=='WT'],aes(x=Cd8a,y=MeanValue))+
    geom_point(color='#376FB3',size=0.5)+
    geom_hline(yintercept = 0.15, linetype = "dashed", color = "#999999",linewidth  = 0.235)+  
    geom_vline(xintercept = 0.15, linetype = "dashed", color = "#999999",linewidth  = 0.235)+  
    theme_classic()+
    xlim(0,3.6)+ylim(0,3.6)+
    ggtitle('WT95 CD8 T cells')+ylab(paste0('Gzma+ Prf1+'))+xlab('Cd8a+')+
    theme(axis.text.x=element_text(size = 6,colour = 'black'),
          axis.title.y = element_text(size = 8),
          axis.title.x = element_text(size = 8),
          axis.text.y = element_text(size = 6,colour = 'black'),
          axis.line = element_line(linewidth  = 0.235),
          axis.ticks = element_line(linewidth  = 0.235),
          plot.title = element_text(hjust=0.5,size = 8),
          legend.text = element_text(size = 6),
          legend.title = element_text(size = 6),
          legend.key.size = unit(0.1, "inches"),
          strip.text=element_text(size=8),
          strip.background=element_blank()
    )
}

# Figs5E
{
  markers <- c("Cd3d", "Cd4", "Cd8a", "Klrd1", "Cd79a", "Ebf1", "Csf1r", "Itgam",
               "Cd68", "Clec9a", "Xcr1", "Mgl2", "S100a8", "S100a9", "Csf3r",
               "Mki67", "Top2a", "Tyms", "Pecam1", "Cldn5", "Dcn", "Epcam", "Krt18", "Acta2", "Tagln")
  DotPlot(object_mmu, features = markers,group.by = "celltype_0",dot.scale=3)+
    scale_y_discrete(limits=rev(names(color_mmu_celltype)))+
    theme_bw()+
    theme(axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5,size=6,face = "italic",colour = 'black'),
          axis.text.y=element_text(angle=0,hjust = 1,vjust=0.5,size=6,colour = 'black'),
          legend.title=element_text(size = 6),
          legend.text=element_text(size = 6),
          legend.key.size = unit(0.1, "inches"),
          panel.border=element_rect(size=0.5),
          strip.text=element_text(size=6),
          strip.background=element_blank())+
    scale_color_gradientn(colours = c("#2166ac",'#abd1e5',"#f0f3f4",'#f9bfa3',"#b31b2c"))+
    labs(x=NULL,y=NULL)+
    guides(size=guide_legend(order=3))
}

# Figs5F-G
{
  cell1 <- object_mmu_meta[sample=='WT'&celltype_sub!='Epithelial',cellid]
  cell2 <- object_mmu_meta[sample=='KI_Sqle'&celltype_sub!='Epithelial',cellid]
  
  VlnPlot(subset(object_mmu,cells=cell1),features = 'Sqle',group.by = 'celltype_0',
          pt.size = 0,cols = color_mmu_celltype)+NoLegend()+ylab('Expression')+xlab('')+
    scale_x_discrete(limits=names(color_mmu_celltype)[-(11)] )+
    theme(axis.text.x=element_text(angle = 45,vjust = 1,hjust = 1,size = 6,colour = 'black'),
          axis.title = element_text(size = 6),
          axis.text.y = element_text(size = 6,colour = 'black'),
          axis.line = element_line(linewidth  = 0.235), 
          axis.ticks = element_line(linewidth  = 0.235),
          plot.title = element_text(hjust=0.5,size = 8)
    )
  
  VlnPlot(subset(object_mmu,cells=cell2),features = 'Sqle',group.by = 'celltype_0',
          pt.size = 0,cols = color_mmu_celltype)+NoLegend()+ylab('Expression')+xlab('')+
    scale_x_discrete(limits=names(color_mmu_celltype)[-(11)] )+
    theme(axis.text.x=element_text(angle = 45,vjust = 1,hjust = 1,size = 6,colour = 'black'),
          axis.title = element_text(size = 6),
          axis.text.y = element_text(size = 6,colour = 'black'),
          axis.line = element_line(linewidth  = 0.235), 
          axis.ticks = element_line(linewidth  = 0.235),
          plot.title = element_text(hjust=0.5,size = 8)
    )
  
  VlnPlot(subset(object_mmu,subset=celltype_0=='Epithelial'),features = 'Sqle',group.by = 'sample',pt.size = 0,
          cols = c('KI97'='#F9C556','WT95'='#376FB3'))+NoLegend()+xlab('')+
    theme(axis.text.x=element_text(angle = 0,hjust = 0.5,size = 6,colour = 'black'),
          axis.title = element_text(size = 6),
          axis.text.y = element_text(size = 6,colour = 'black'),
          axis.line = element_line(linewidth  = 0.235), 
          axis.ticks = element_line(linewidth  = 0.235),
          plot.title = element_text(hjust=0.5,size = 8)
    )
}

# Figs5K
{
  #ligand
  {
    ligand_gene <- c('H2-D1','H2-K1','H2-Q7','H2-Aa','H2-Ab1','H2-Eb1',"Ccl5","Ccl6")
    
    mat_KI <- GetAssayData(object_mmu)[ligand_gene,object_mmu_meta[sample=='KI',cellid]]
    mat_WT <- GetAssayData(object_mmu)[ligand_gene,object_mmu_meta[sample=='WT',cellid]]
    mat_KI <- groupMeans(mat_KI,groups=object_mmu_meta[sample=='KI',celltype_1],na.rm = TRUE, sparse = T)
    colnames(mat_KI) <- paste0('KI_sqle ',colnames(mat_KI))
    mat_WT <- groupMeans(mat_WT,groups=object_mmu_meta[sample=='WT',celltype_1],na.rm = TRUE, sparse = T)
    colnames(mat_WT) <- paste0('WT ',colnames(mat_WT))
    t1 <- data.table(ligand=rownames(mat_WT),mat_KI[,'KI_sqle Epithelial'],'KI_sqle Epithelial')
    t2 <- data.table(ligand=rownames(mat_WT),mat_WT[,'WT Epithelial'],'WT Epithelial')
    plot_data <- rbind(t1,t2)
    colnames(plot_data) <- c('ligand','exp','label')
    
    mat_KI <- GetAssayData(object_mmu)[ligand_gene,object_mmu_meta[sample=='KI',cellid]]
    mat_WT <- GetAssayData(object_mmu)[ligand_gene,object_mmu_meta[sample=='WT',cellid]]
    mat_KI <- mat_KI>0
    mat_WT <- mat_WT>0
    mat_KI <- groupMeans(mat_KI,groups=object_mmu_meta[sample=='KI',celltype_1],na.rm = TRUE, sparse = T)
    colnames(mat_KI) <- paste0('KI_sqle ',colnames(mat_KI))
    mat_WT <- groupMeans(mat_WT,groups=object_mmu_meta[sample=='WT',celltype_1],na.rm = TRUE, sparse = T)
    colnames(mat_WT) <- paste0('WT ',colnames(mat_WT))
    t1 <- data.table(ligand=rownames(mat_WT),mat_KI[,'KI_sqle Epithelial'],'KI_sqle Epithelial')
    t2 <- data.table(ligand=rownames(mat_WT),mat_WT[,'WT Epithelial'],'WT Epithelial')
    plot_data_ratio <- rbind(t1,t2)
    colnames(plot_data_ratio) <- c('ligand','ratio','label')
    
    plot_data_ligand <- left_join(plot_data,plot_data_ratio)
    ggplot(plot_data_ligand,aes(x=label,y=ligand))+
      geom_point(aes(fill=exp,size=ratio),color='#adb5bd',shape=21)+
      scale_size_continuous(range  = c(0.5, 4),breaks = c(0,0.25,0.5,0.75),limits=c(0,1),name = "Percent of expression")+
      scale_fill_gradientn(colours = c('#B5D6E3','#EFEBA9','#ffc078','#E17352','#DF6B4E','#CE2F2E'),
                           limits = c(0, 2.5),name = "Expression")+
      scale_y_discrete(limits=rev(ligand_gene),position = "right")+
      theme_classic()+xlab('')+ylab('')+
      scale_x_discrete(labels = c('Sqle lungTg\nepithelial','ROSA26-Sqle\nepithelial'))+
      theme(axis.text.x=element_text(angle=90,vjust=0.5,hjust=1,size = 5,colour = 'black'),
            axis.title.y = element_text(size = 8),
            axis.title.x = element_text(size = 8),
            axis.text.y = element_text(size = 5,colour = 'black'),
            axis.line = element_line(linewidth  = 0.235),
            axis.ticks = element_line(linewidth  = 0.235),
            panel.border = element_rect(color = "black", fill = NA, size = 0.235),
            plot.title = element_text(hjust=0.5,size = 8)
      )
  }
  #receptor
  {
    index1 <- c('WT CD4_memory','WT CD4_Th',"WT CD8_CTL",'WT GDT','WT Prolif.T','WT B cell',
                'WT NK','WT cDC1','WT cDC2' ,'WT Macrophage')
    index2 <- c('KI_sqle CD4_memory','KI_sqle CD4_Th',"KI_sqle CD8_CTL",'KI_sqle GDT','KI_sqle Prolif.T','KI_sqle B cell',
                'KI_sqle NK','KI_sqle cDC1','KI_sqle cDC2' ,'KI_sqle Macrophage')
    recept_gene <- c("Cd8a","Cd8b1","Cd4","Ccr2","Ccr5")
    
    mat_KI <- GetAssayData(object_mmu)[recept_gene,object_mmu_meta[sample=='KI',cellid]]
    mat_WT <- GetAssayData(object_mmu)[recept_gene,object_mmu_meta[sample=='WT',cellid]]
    mat_KI <- groupMeans(mat_KI,groups=object_mmu_meta[sample=='KI',celltype_1],na.rm = TRUE, sparse = T)
    colnames(mat_KI) <- paste0('KI_sqle ',colnames(mat_KI))
    mat_WT <- groupMeans(mat_WT,groups=object_mmu_meta[sample=='WT',celltype_1],na.rm = TRUE, sparse = T)
    colnames(mat_WT) <- paste0('WT ',colnames(mat_WT))
    t1 <- reshape2::melt(mat_WT,measure.vars=1:dim(mat_WT)[2],value.name = 'exp') %>% data.table()
    t2 <- reshape2::melt(mat_KI,measure.vars=1:dim(mat_KI)[2],value.name = 'exp') %>% data.table()
    colnames(t1) <- c('ligand','label','exp')
    colnames(t2) <- c('ligand','label','exp')
    plot_data <- rbind(t1[label%in%index1,],t2[label%in%index2,])
    
    mat_KI <- GetAssayData(object_mmu)[recept_gene,object_mmu_meta[sample=='KI',cellid]]
    mat_WT <- GetAssayData(object_mmu)[recept_gene,object_mmu_meta[sample=='WT',cellid]]
    mat_KI <- mat_KI>0
    mat_WT <- mat_WT>0
    mat_KI <- groupMeans(mat_KI,groups=object_mmu_meta[sample=='KI',celltype_1],na.rm = TRUE, sparse = T)
    colnames(mat_KI) <- paste0('KI_sqle ',colnames(mat_KI))
    mat_WT <- groupMeans(mat_WT,groups=object_mmu_meta[sample=='WT',celltype_1],na.rm = TRUE, sparse = T)
    colnames(mat_WT) <- paste0('WT ',colnames(mat_WT))
    
    t1 <- reshape2::melt(mat_WT,measure.vars=1:dim(mat_WT)[2],value.name = 'exp') %>% data.table()
    t2 <- reshape2::melt(mat_KI,measure.vars=1:dim(mat_KI)[2],value.name = 'exp') %>% data.table()
    colnames(t1) <- c('ligand','label','ratio')
    colnames(t2) <- c('ligand','label','ratio')
    plot_data_ratio <- rbind(t1[label%in%index1,],t2[label%in%index2,])
    
    plot_data_recept <- left_join(plot_data,plot_data_ratio)
    ggplot(plot_data_recept,aes(x=label,y=ligand))+
      geom_point(aes(fill=exp,size=ratio),color='#adb5bd',shape=21)+
      scale_size_continuous(range  = c(0.5, 4),breaks = c(0,0.25,0.5,0.75),limits=c(0,1),name = "Percent of expression")+
      scale_fill_gradientn(colours = c('#B5D6E3','#EFEBA9','#ffc078','#E17352','#DF6B4E','#CE2F2E'),
                           limits=c(0,2.5),oob = scales::squish,name = "Expression")+ #limits=c(0,1.7)
      scale_y_discrete(limits=rev(recept_gene),position = "left")+
      scale_x_discrete(limits=c(index1,index2),labels = c('CD4_memory','CD4_Th',"CD8_CTL",'GDT','Prolif.T','B cell',
                                                          'NK','cDC1','cDC2' ,'Macrophage',
                                                          'CD4_memory','CD4_Th',"CD8_CTL",'GDT','Prolif.T','B cell',
                                                          'NK','cDC1','cDC2' ,'Macrophage'))+
      theme_classic()+xlab('')+ylab('')+
      theme(axis.text.x=element_text(angle=45,vjust=1,hjust=1,size = 5,colour = 'black'),
            axis.title.y = element_text(size = 8),
            axis.title.x = element_text(size = 8),
            axis.text.y = element_text(size = 5,colour = 'black'),
            axis.line = element_line(linewidth  = 0.235),
            axis.ticks = element_line(linewidth  = 0.235),
            panel.border = element_rect(color = "black", fill = NA, size = 0.235), 
            plot.title = element_text(hjust=0.5,size = 8)
      )
  }
}

# Figs5L
{
  obj_ref_cd8T <- readRDS(file = 'object_cancer_sample_CD8.rds')
  se_obj <- obj_ref_cd8T
  n = 200;h = 0.2;quench = 0.015 
  rdbu <- c("#2166AC","#67A9CF","#D1E5F0","#F7F7F7","#FEFFE6","#FCEEA2","#F9C556")
  
  myfeatures <- c("harmonyumap1", "harmonyumap2","sample_label2")
  se_obj$harmonyumap1 = se_obj@reductions$umap@cell.embeddings[,1]
  se_obj$harmonyumap2 = se_obj@reductions$umap@cell.embeddings[,2]
  
  plot_data <- as_tibble(FetchData(se_obj, c(myfeatures)))%>%
    mutate(umapscaled_1 = scales::rescale(harmonyumap1),
           umapscaled_2 = scales::rescale(harmonyumap2))
  
  kernel_tbl <- kde2d_contrast(
    data_tbl = plot_data,
    x = harmonyumap1, y = harmonyumap2, kernel_group = sample_label2,
    kernel_subsets_a = c("SQLE_hi"), kernel_subsets_b = c("SQLE_low"),
    n = n, h = h, quench = quench
  ) %>%
    filter(value.x > 0.00001 & value.y > 0.00001)
  
  kernel_umap <-
    ggplot() +
    ggrastr::geom_point_rast(aes(x, y, color = value_scaled), data = kernel_tbl, size = 0.1,raster.dpi = 300) +
    scale_color_gradientn(colours = rdbu,values = scales::rescale(c(min(kernel_tbl$value_scaled), 0,
                                                                    max(kernel_tbl$value_scaled)))) +
    guides(color = guide_colorbar(label.position = "right",
                                  title.position = "top",
                                  title.hjust = 0,
                                  title.vjust = 1,
                                  direction = "vertical")) +
    theme_classic()+
    theme(axis.line = element_blank(),
          axis.ticks = element_blank(),
          axis.title = element_blank(),
          axis.text = element_blank(),
          plot.title = element_blank()
    ) +
    labs(color = "Enrichment\nin (SQLEhigh) over (SQLElow)")
  kernel_umap
  
  use_mat <- GetAssayData(obj_ref_cd8T,layer = 'data')
  use_cellrank <- AUCell_buildRankings(use_mat, nCores=8, plotStats=TRUE)
  use_score <- AUCell_calcAUC(sig_science_NeoTCR_cd8, use_cellrank,aucMaxRank=5000)
  plot_data <- obj_ref_cd8T_meta
  plot_data$score <- assay(use_score)[1,]
  
  obj_ref_cd8T$Neoantigen_reactivity1 <- tmp$i
  FeaturePlot(obj_ref_cd8T,features = 'Neoantigen_reactivity',reduction ='umap',raster = F,pt.size = 1,order = T)+
    scale_color_gradientn(colours = c(colorRampPalette(c("#363d99","#a0cae1"))(10),
                                      colorRampPalette(c("#a0cae1","#d1dcbf"))(3),
                                      colorRampPalette(c("#d1dcbf","#fedf90"))(3),
                                      colorRampPalette(c("#fedf90","#a8092a"))(15))
    )+ggtitle('Laughney et al. Neoantigen reactivity')
  
  ggplot(plot_data,aes(x=sample_label2,y=score))+
    geom_boxplot(aes(fill=sample_label2),width=0.5,outlier.shape = NA,linewidth  = 0.235)+
    geom_jitter(fill='white',color='black',shape=21,width =0.1,size=0.4,stroke = 0.1)+
    scale_fill_manual(values=color_SQLE)+
    ylab('Neoantigen reactivity')+
    xlab('')+ggtitle('Laughney et al. CD8+ T cells')+
    theme_classic() +
    stat_compare_means(comparisons=list(c('SQLE_hi','SQLE_low')),
                       method ="wilcox.test",size=2,bracket.size= 0.235)+ 
    theme(
      axis.text.x=element_text(size = 6,colour = 'black'),
      axis.title.y = element_text(size = 8),
      axis.title.x = element_text(size = 8),
      axis.text.y = element_text(size = 6,colour = 'black'),
      axis.line = element_line(linewidth  = 0.235),
      axis.ticks = element_line(linewidth  = 0.235),
      plot.title = element_text(hjust=0.5,size = 8),
      legend.position = 'none'
    )
}


