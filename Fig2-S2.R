
# Fig2A
{
  cox_res <- data.table()
  for (i in intersect(c(cholesterol_synthesis,imm_gene),rownames(EGA_mat))) {
    use_obj_meta$gene <- EGA_mat[i,use_obj_meta$sampleid]
    coxmodel <- coxph(Surv(OS_MONTHS,OS_CENSOR==1) ~ gene, data = use_obj_meta)
    z_score <- summary(coxmodel)$coefficients[,4]
    tmp_dat <- data.table(gene=i,z_score=signif(z_score,3))
    cox_res <- rbind(cox_res,tmp_dat)
  }
  setorder(cox_res,-z_score)
  
  plot_data <- left_join(cox_res,diff_datatable[,c('gene','logFC')])
  plot_data$gene_label <- 'cholesterol_synthesis'
  plot_data[gene%in%select_imm_gene,]$gene_label <- 'immune'
  
  label <- ifelse(plot_data$gene %in% c('SQLE'),plot_data$gene,"")
  
  ggplot(plot_data,aes(x=logFC,y=z_score))+
    geom_point(aes(color=gene_label),size=0.5)+
    scale_color_manual(values = color_group_new)+
    geom_hline(yintercept = 0, linetype = "dashed", color = "#999999",linewidth  = 0.235)+
    geom_vline(xintercept = 0, linetype = "dashed", color = "#999999",linewidth  = 0.235)+
    ggrepel::geom_text_repel(aes(label = label),data = plot_data,color="black",
                             size=2,segment.size=0.25,
                             min.segment.length = 0,
                             segment.color='black',max.overlaps = Inf)+
    theme_classic()+
    ggtitle('OAK and POPLAR (n = 891)')+xlab('Fold change (log2)')+ylab('Prognostic value (Cox PH Z score)')+labs(fill = "")+
    theme(axis.text.x=element_text(size = 6,colour = 'black'),
          axis.title.y = element_text(size = 8),
          axis.title.x = element_text(size = 8),
          axis.text.y = element_text(size = 6,colour = 'black'),
          plot.title = element_text(hjust=0.5,size = 8),
          legend.text = element_text(size = 6),
          legend.title = element_text(size = 6),
          legend.key.size = unit(0.1, "inches"),
          legend.position=c(0.3,0.8),
          axis.line = element_line(linewidth  = 0.235), #保证坐标轴描边为0.5
          axis.ticks = element_line(linewidth  = 0.235)
    )
  
}

# Fig2B
{
  EGA_cli$SQLE <- EGA_mat['SQLE',EGA_cli$UNI_TRNC]
  cutoff_ICI <- surv_cutpoint(EGA_cli[ACTARM=='MPDL3280A'],time = 'OS_MONTHS',event = 'OS_CENSOR' ,variables =c('SQLE'))$cutpoint$cutpoint
  EGA_cli$plot_label <- ''
  EGA_cli[ACTARM=='MPDL3280A'&SQLE>=cutoff_ICI,]$plot_label <- 'SQLE_hi_ICB'
  EGA_cli[ACTARM=='MPDL3280A'&SQLE<cutoff_ICI,]$plot_label <- 'SQLE_low_ICB'
  EGA_cli[ACTARM=='Docetaxel'&SQLE>=cutoff_ICI,]$plot_label <- 'SQLE_hi_chom'
  EGA_cli[ACTARM=='Docetaxel'&SQLE<cutoff_ICI,]$plot_label <- 'SQLE_low_chom'
  EGA_cli$plot_label <- factor(EGA_cli$plot_label,levels = c('SQLE_hi_ICB','SQLE_low_ICB','SQLE_hi_chom','SQLE_low_chom'))
  myfit <- survfit(Surv(OS_MONTHS/12,OS_CENSOR==1)~plot_label,data=EGA_cli)
  survdiff(Surv(OS_MONTHS/12,OS_CENSOR==1)~plot_label,data=EGA_cli)$pvalue
  ggsurvplot(fit=myfit,data=EGA_cli,pval=T,risk.table=F,
             ylab="Probability of OS", xlab="Survival time (years)",
             palette = c("#F9C556","#0E6EB8",'#B25153','#a3c6e6'),
             linetype=c(1,1,2,2),
             legend=c(0.8,0.8),
             legend.labs = c(  paste0('SQLEhigh Atezo (n=', EGA_cli[plot_label=='SQLE_hi_ICB',.N], ')'),
                               paste0('SQLElow Atezo (n=', EGA_cli[plot_label=='SQLE_low_ICB',.N], ')'),
                               paste0('SQLEhigh Doce (n=', EGA_cli[plot_label=='SQLE_hi_chom',.N], ')'),
                               paste0('SQLElow Doce (n=', EGA_cli[plot_label=='SQLE_low_chom',.N], ')')),
             surv.median.line = "hv" 
  )+ggtitle('OAK & POPLAR (n = 891)')
}

# Fig2C
{
  get_reaction_consistencies <- function(compass_reaction_penalties, min_range = 1e-3) {
    df <- -log(compass_reaction_penalties + 1)
    df <- df[apply(df, 1, function(x) max(x) - min(x)) >= min_range, ]
    df <- df - min(df)
    return(df)
  }
  compass_res <- fread(file = file.path('reactions.tsv'))
  compass_res <- dt_2_df(compass_res) %>% as.matrix()
  
  compass_res_new <- compass_res
  compass_res_new[compass_res_new < 1e-4] <- 0
  compass_res_new <- compass_res_new[rowSums(compass_res_new)>0,]
  compass_res_new <- compass_res_new[apply(compass_res_new, 1, function(row) max(row) - min(row) > 0), ]
  
  # meta-reaction table
  {
    t.mat <- cor(t(compass_res_new))
    dist_matrix <- as.dist(1 - t.mat)
    clustering_result <- hclust(dist_matrix, method="complete")
    metareactions <- cutree(clustering_result, h=0.02)
    meta_table <- data.table(reaction_id=rownames(compass_res_new),meta=metareactions,
                             meta_id=paste0('meta_',metareactions))
    meta_table$reaction_id_new <- str_split_fixed(meta_table$reaction_id,'_',n=3)[,2]
    meta_table <- left_join(meta_table,compass_path,by=c('reaction_id_new'='rxn_code_nodirection'))
    meta_table <- meta_table[!is.na(rxn_name_long),]
    setorder(meta_table,meta)
    write.xlsx(meta_table,file = file.path(fig2_path,'meta_table.xlsx'))
  }
  
  #meta_reaction compass score
  {
    compass_meta <- matrix(NA,length(unique(meta_table$meta_id)),dim(compass_res_new)[2])
    colnames(compass_meta) <- colnames(compass_res_new)
    rownames(compass_meta) <- unique(meta_table$meta_id)
    for (i in unique(meta_table$meta_id)) {
      print(i)
      tmp_data <- compass_res_new[meta_table[meta_id==i,reaction_id],]
      if (dim(meta_table[meta_id==i,])[1]==1) {
        compass_meta[i,] <- tmp_data
      }else{
        compass_meta[i,] <- colMeans(tmp_data)
      }
    }
    compass_meta <- get_reaction_consistencies(compass_meta)
    compass_meta[1:5,1:5]
    save(compass_meta,file = file.path('meta_reaction_all_compassScore.rda'))
  }
  
  compass_path <- fread(file = 'rxn_md.csv')
  compass_path[rxn_confidence=='N/A',]$rxn_confidence <- NA
  compass_path$rxn_confidence <- as.numeric(compass_path$rxn_confidence)
  
  #meta table
  load(file = file.path('meta_reaction_all.rda'))
  setorder(meta_reaction_all,meta_id)
  
  #meta_reaction compass score
  load(file = file.path('meta_reaction_all_compassScore.rda'))
  compass_meta[1:5,1:5]

  diff_result <- apply(compass_meta,1,function(x){
    index1 <- use_cli[use_label=='SQLE_hi_ICB',UNI_TRNC]
    index2 <- use_cli[use_label=='SQLE_low_ICB',UNI_TRNC]
    
    cohen_d <- cohen.d(x[index1], x[index2])
    
    p <- wilcox.test(x[index1], x[index2])$p.value
    logfc <- mean(x[index1])-mean(x[index2])
    mean1 <- mean(x[index1])
    mean2 <- mean(x[index2])
    return(c('p'=p,'logFC'=logfc,'mean1'=mean1,'mean2'=mean2,'Cohen D'=cohen_d$estimate))
  })
  
  diff_result <- t(diff_result)
  diff_datatable <- data.frame(diff_result)
  diff_datatable$meta_id <- rownames(diff_result)
  diff_datatable <- data.table(diff_datatable)
  diff_datatable$fdr <- p.adjust(diff_datatable$p,method = 'BH')
  
  plot_data <- left_join(diff_datatable,meta_reaction_all[,-c('p','r.rho')])
  plot_data <- plot_data[!grepl('Transport|Unassigned',subsystem_re,ignore.case = T),]
  plot_data$color_label <- 'pos'
  plot_data[fdr<0.05&logFC<0,]$color_label <- 'neg'
  plot_data[fdr>0.05,]$color_label <- 'nor'
  
  ggplot(plot_data_new,aes(Cohen.D,subsystem_re,fill=color_label))+
    geom_point(shape = 21,size = 1,color = "black",stroke=0.1,
               alpha = ifelse(plot_data_new$fdr < 0.05, 1, 0.2))+
    scale_fill_manual(values = c('pos'='red','neg'='blue'))+
    ggrepel::geom_text_repel(aes(label = label),data = plot_data_new,color="black",
                             size=2,segment.size=0.25,
                             min.segment.length = 0, 
                             segment.color='black',max.overlaps = Inf)+
    geom_vline(xintercept = 0, linetype = "dashed", color = "#999999")+
    #                             )) +
    xlim(c(-0.6,1))+
    theme_classic()+ylab('')+ggtitle('Meta_reactions')+xlab('Cohen\'s D')+
    theme(axis.text.x=element_text(size = 6,colour = 'black'),
          axis.title.y = element_text(size = 8),
          axis.title.x = element_text(size = 8),
          axis.text.y = element_text(size = 6,colour = 'black'),
          axis.line = element_line(linewidth  = 0.235), 
          axis.ticks = element_line(linewidth  = 0.235),
          plot.title = element_text(hjust=0.5,size = 8),
          panel.grid.major.y = element_line(color = "#E9E9E9"),
          panel.grid.major.x = element_line(color = "#E9E9E9")
    )+NoLegend()
}

# Fig2D
{
  diff_result <- apply(EGA_mat,1,function(x){
    index1 <- use_obj_meta[ACTARM=='MPDL3280A'&plot_label=='SQLE_hi_ICB',UNI_TRNC]
    index2 <- use_obj_meta[ACTARM=='MPDL3280A'&plot_label=='SQLE_low_ICB',UNI_TRNC]
    
    p <- wilcox.test(x[index1], x[index2])$p.value
    logfc <- mean(x[index1])-mean(x[index2])
    mean1 <- mean(x[index1])
    mean2 <- mean(x[index2])
    return(c('p'=p,'logFC'=logfc,'mean_hi'=mean1,'mean_low'=mean2))
  })
  diff_result <- t(diff_result)
  colnames(diff_result) <- c('p','logFC','mean1','mean2')
  diff_datatable <- data.frame(diff_result)
  diff_datatable$gene <- rownames(diff_result)
  diff_datatable <- data.table(diff_datatable)
  diff_datatable$fdr <- p.adjust(diff_datatable$p,method = 'BH')
  setorder(diff_datatable,-logFC)
  
  bp1 <- enrichGO(diff_datatable[logFC>0.25&fdr<0.05,gene],keyType="SYMBOL",ont="BP",OrgDb="org.Hs.eg.db")
  bp2 <- enrichGO(diff_datatable[logFC< -0.25&fdr<0.05,gene],keyType="SYMBOL",ont="BP",OrgDb="org.Hs.eg.db")
  
  pre_select <- c('cholesterol biosynthetic process',
                  'cholesterol metabolic process',
                  'mRNA transport',
                  'DNA biosynthetic process',
                  'sterol biosynthetic process'
  )
  post_select <- c('antigen processing and presentation',
                   'positive regulation of T cell proliferation',
                   'type II interferon production',
                   'regulation of B cell activation',
                   'lymphocyte migration',
                   'natural killer cell mediated cytotoxicity'
  )
  plot_data <- rbind(
    data.table(data.table(bp2@result)[Description%in%post_select,],label='low'),
    data.table(data.table(bp1@result)[Description%in%pre_select,],label='hi')
  )
  plot_data$q <- -log10(plot_data$qvalue)
  
  #指定因子；调整顺序：
  plot_data$Description <- factor(plot_data$Description,levels = rev(plot_data$Description))
  plot_data[label=='hi','q'] <- -(plot_data[label=='hi',q])
  
  up <- plot_data[label=='low',]
  down <- plot_data[label=='hi',]
  
  ggplot(plot_data,aes(x =q, y = Description, fill = label)) + 
    geom_col(alpha=1) +
    theme_bw()+
    scale_fill_manual(values = c('hi'='#F9C556','low'='#376FB3'))+
    geom_text(data = up,aes(x = -0.2, y = Description, label = Description),size = 2,hjust = 1)+ 
    geom_text(data = down,aes(x = 0.2, y = Description, label = Description),size = 2,hjust = 0)+ 
    scale_x_continuous(
      breaks = c( -10, 0, 10),             
      labels = c( "-10", "0", "10")     
    ) +
    labs(x = '-log10(qvalue)', y = ' ', title = 'SQLEhigh vs SQLElow\nOAK & POPLAR Atezo (n = 439)') + 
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

# Fig2E-F, Figs2H
{
  obj_Laughney <- readRDS(file = file.path('Data/sc_data/Nature_medican_lung','object_cancer.rds'))
  obj_Laughney_meta <- data.table(cellid=colnames(obj_Laughney),obj_Laughney@meta.data)
  
  DimPlot(obj_Laughney,raster = T,pt.size = 1.5,group.by = 'celltype_new1',cols = color_celltype,
          label = T,label.size = 6)+ggtitle('Laughney et al.\n(n=21,795 cells)')
  
  FeaturePlot(obj_Laughney,features = 'SQLE',reduction ='umap',raster = F,pt.size = 0.5)+NoAxes()
  
  HLA_gene <- c("HLA-A","HLA-B","HLA-C","HLA-DPB1","HLA-DMA","HLA-DQB1","HLA-DRA","HLA-DRB1")
  VlnPlot(subset(obj_Laughney,subset=celltype_new2=='Epithelial'),features = HLA_gene,cols=color_SQLE,
          group.by="sample_label2",fill.by="ident",stack = T,flip=T,adjust=1)+
    ylab("Expression")+xlab("")+ggtitle("")+
    theme(title=element_text(size = 5),
          axis.text.x=element_text(size = 5,colour = 'black',angle = 30,hjust = 1),
          axis.title = element_text(size = 7),
          axis.text.y = element_text(size = 5,colour = 'black'),
          axis.line = element_line(linewidth  = 0.235), 
          axis.ticks = element_line(linewidth  = 0.235),
          strip.text=element_text(size=5,hjust = 0,face = "italic")
    )+NoLegend()+
    stat_signif(comparisons = list(c("SQLE_hi","SQLE_low")),
                textsize=2,y_position=0.5,map_signif_level=T,tip_length=0)
  
  VlnPlot(obj_Laughney,features = 'SQLE',group.by = 'celltype_new1',pt.size = 0,
          cols = color_celltype,adjust = 2)+
    scale_x_discrete(limits=c("Epithelial", names(color_celltype) ),
                     label=c("Tumor cells", names(color_celltype)))+
    NoLegend()+ylab('SQLE expression')+ggtitle('Laughney et al.')+
    theme(axis.text.x=element_text(angle = 30,vjust = 1,hjust = 1,size = 6,colour = 'black'),
          axis.title = element_text(size = 6),
          axis.text.y = element_text(size = 6,colour = 'black'),
          axis.line = element_line(linewidth  = 0.235),
          axis.ticks = element_line(linewidth  = 0.235),
          plot.title = element_text(hjust=0.5,size = 8)
    )
  
  obj_ref_epi <- subset(obj_Laughney,subset=celltype_new1=='Epithelial')
  obj_ref_epic_meta <- data.table(cellid=colnames(obj_ref_epi),obj_ref_epi@meta.data)
  obj_ref_epic_meta$sqle <- GetAssayData(obj_ref_epi)['SQLE',obj_ref_epic_meta$cellid]
  tmp_order <- obj_ref_epic_meta[,.(exp=quantile(sqle,3/4)),by=.(Sample)]
  setorder(tmp_order,-exp)
  VlnPlot(obj_ref_epi,features = 'SQLE',group.by = 'Sample',pt.size = 0,cols = my_colors(obj_ref_epi$Sample))+
    scale_x_discrete(limits=tmp_order$Sample,label=c(paste0('P',1:8)))+NoLegend()+
    xlab('Patients')+ylab('SQLE expression')+ggtitle('Tumor cells')+
    theme(axis.text.x=element_text(angle = 0,vjust = 1,hjust = 0.5,size = 6,colour = 'black'),
          axis.title = element_text(size = 6),
          axis.text.y = element_text(size = 6,colour = 'black'),
          axis.line = element_line(linewidth  = 0.235), 
          axis.ticks = element_line(linewidth  = 0.235),
          plot.title = element_text(hjust=0.5,size = 8)
    )
}

# Fig2G
{
  obj_immnotherpy_cancer_new <- readRDS(file = file.path('Data/sc_data/Immunotherpy_scdata',
                                                         'obj_immnotherpy_cancer_3dataset_filter.rds'))
  obj_immnotherpy_cancer_new_meta <- data.table(cell_id=colnames(obj_immnotherpy_cancer_new),obj_immnotherpy_cancer_new@meta.data)
  DimPlot(obj_immnotherpy_cancer_new,group.by = 'RECIST',cols = color_response,raster = F,pt.size = 0.1)+NoAxes()
  t1 <- unique(obj_immnotherpy_cancer_new_meta[,c('RECIST','patient_id')])
  table(t1$RECIST)
  
  load('Data/sc_data/Immunotherpy_scdata/AUCell_immnotherpy_cancer_cellrank.rda')
  use_score <- AUCell_calcAUC(msigdb_go_bp_antigen, cells_rankings_immnotherpy_cancer,aucMaxRank=5000)
  obj_immnotherpy_cancer_new_meta$anti <- assay(use_score)[1,]
  
  use_score <- AUCell_calcAUC(cholesterol_synthesis_new, cells_rankings_immnotherpy_cancer,aucMaxRank=5000)
  obj_immnotherpy_cancer_new_meta$cholesterol_synthesis <- assay(use_score)[1,]
  
  ## 抗原提呈
  {
    obj_immnotherpy_cancer_new$antigen_presentation <- obj_immnotherpy_cancer_new_meta$anti
    FeaturePlot(obj_immnotherpy_cancer_new,features = 'antigen_presentation',order = F,raster = F,pt.size = 0.2)+NoAxes()
    FeaturePlot(obj_immnotherpy_cancer_new,features = c('antigen_presentation'),pt.size = 0.5,raster = F,order = F)+
      scale_color_gradientn(colours = c(colorRampPalette(c("#363d99","#a0cae1"))(5),
                                        colorRampPalette(c("#a0cae1","#d1dcbf"))(3),
                                        colorRampPalette(c("#d1dcbf","#fedf90"))(3),
                                        colorRampPalette(c("#fedf90","#a8092a"))(10)))+NoAxes()
    ggsave(filename = file.path(use_path,'ICB_Sc_antigen_score.pdf'),width = 6,height=5)
    
    plot_data <- obj_immnotherpy_cancer_new_meta
    
    obj_immnotherpy_cancer_new_meta$RECIST <- factor(obj_immnotherpy_cancer_new_meta$RECIST,levels = names(color_response))
    #SQLE gene
    ggplot(plot_data,aes(RECIST, anti))+
      geom_boxplot(aes(fill=RECIST),width=0.5,outlier.shape = NA,linewidth  = 0.235)+
      scale_fill_manual(values=color_response)+
      # scale_color_manual(values=color_pdsd)+
      geom_jitter(fill='white',color='black',shape=21,width =0.1,size=0.2,stroke = 0.1)+
      ylab('Antigen presentation')+xlab('')+ggtitle('Tumor cells')+
      stat_compare_means(comparisons=list(c('CR','PR'),c('CR','SD'),c('CR','PD')),method ="wilcox.test",size=2)+
      theme_classic()+
      # scale_y_continuous(labels = scales::percent)+
      theme(
        axis.text.x=element_text(size = 6,colour = 'black'),
        axis.title.y = element_text(size = 8),
        axis.title.x = element_text(size = 8),
        axis.text.y = element_text(size = 6,colour = 'black'),
        axis.line = element_line(linewidth  = 0.235), #保证坐标轴描边为0.5
        axis.ticks = element_line(linewidth  = 0.235),
        plot.title = element_text(hjust=0.5,size = 8),
        legend.position = 'none'
      )
    ggsave(file.path(fig2_path,'Immunotherpy_sc_Cholesterol.pdf'),width = 3.5,height=4.5,units = 'cm')
  }
  
  ## cholesterol_synthesis_new
  {
    obj_immnotherpy_cancer_new$cholesterol_synthesis <- obj_immnotherpy_cancer_new_meta$cholesterol_synthesis
    FeaturePlot(obj_immnotherpy_cancer_new,features = 'cholesterol_synthesis',order = F,raster = F,pt.size = 0.2)+NoAxes()
    FeaturePlot(obj_immnotherpy_cancer_new,features = c('cholesterol_synthesis'),pt.size = 0.5,raster = F,order = F)+
      scale_color_gradientn(colours = c(colorRampPalette(c("#363d99","#a0cae1"))(4),
                                        colorRampPalette(c("#a0cae1","#d1dcbf"))(3),
                                        colorRampPalette(c("#d1dcbf","#fedf90"))(3),
                                        colorRampPalette(c("#fedf90","#a8092a"))(8)))+NoAxes()
    ggsave(filename = file.path(use_path,'ICB_Sc_antigen_score.pdf'),width = 6,height=5)
    
    plot_data <- obj_immnotherpy_cancer_new_meta
    
    obj_immnotherpy_cancer_new_meta$RECIST <- factor(obj_immnotherpy_cancer_new_meta$RECIST,levels = names(color_response))
    #SQLE gene
    ggplot(plot_data,aes(RECIST, anti))+
      geom_boxplot(aes(fill=RECIST),width=0.5,outlier.shape = NA,linewidth  = 0.235)+
      scale_fill_manual(values=color_response)+
      # scale_color_manual(values=color_pdsd)+
      geom_jitter(fill='white',color='black',shape=21,width =0.1,size=0.2,stroke = 0.1)+
      ylab('Antigen presentation')+xlab('')+ggtitle('Tumor cells')+
      stat_compare_means(comparisons=list(c('CR','PR'),c('CR','SD'),c('CR','PD')),method ="wilcox.test",size=2)+
      theme_classic()+
      # scale_y_continuous(labels = scales::percent)+
      theme(
        axis.text.x=element_text(size = 6,colour = 'black'),
        axis.title.y = element_text(size = 8),
        axis.title.x = element_text(size = 8),
        axis.text.y = element_text(size = 6,colour = 'black'),
        axis.line = element_line(linewidth  = 0.235), #保证坐标轴描边为0.5
        axis.ticks = element_line(linewidth  = 0.235),
        plot.title = element_text(hjust=0.5,size = 8),
        legend.position = 'none'
      )
    ggsave(file.path(fig2_path,'Immunotherpy_sc_Cholesterol.pdf'),width = 3.5,height=4.5,units = 'cm')
  }
  
  #HLA
  {
    use_ligand_hsa <- c("HLA-A","HLA-B","HLA-C",
                        "HLA-DPB1","HLA-DMA","HLA-DQB1","HLA-DRA","HLA-DRB1")
    
    #基因 小提琴图
    # 修改小提琴图底层的默认边框粗细 (默认通常是 0.5，设为 0.2 或 0.1 会变得很细)
    update_geom_defaults("violin", list(linewidth = 0.235))
    
    VlnPlot(obj_immnotherpy_cancer_new,features = use_ligand_hsa,cols=color_response,
            group.by="RECIST",fill.by="ident",
            stack = T,flip=T,adjust=1)+
      ylab("Expression")+xlab("")+ggtitle("")+
      theme(title=element_text(size = 5),
            axis.text.x=element_text(size = 5,colour = 'black',angle = 30,hjust = 1),
            axis.title = element_text(size = 7),
            axis.text.y = element_text(size = 5,colour = 'black'),
            axis.line = element_line(linewidth  = 0.235), #保证坐标轴描边为0.5
            axis.ticks = element_line(linewidth  = 0.235),
            strip.text=element_text(size=5,hjust = 0,face = "italic")
      )+NoLegend()
      # stat_signif(comparisons = list(c("SQLE_hi","SQLE_low")),
                  # textsize=2,y_position=0.5,map_signif_level=T,tip_length=0)
    ggsave(filename = file.path(fig3_path,'HLA vlnplot in Epi Laughney .pdf'),width = 3.5,height = 6,units = 'cm')
  }
  
}

# Figs2C
{
  antigen_presentation <- unique(AnnotationDbi::select(x = org.Hs.eg.db,keys = "GO:0019882",keytype = "GOALL",columns = "SYMBOL")$SYMBOL)
  T_proliferation <- unique(AnnotationDbi::select(x = org.Hs.eg.db,keys = "GO:0042102",keytype = "GOALL",columns = "SYMBOL")$SYMBOL)
  II_interferon <- unique(AnnotationDbi::select(x = org.Hs.eg.db,keys = "GO:0032609",keytype = "GOALL",columns = "SYMBOL")$SYMBOL)
  B_activation <- unique(AnnotationDbi::select(x = org.Hs.eg.db,keys = "GO:0050864",keytype = "GOALL",columns = "SYMBOL")$SYMBOL)
  lymphocyte_migration <- unique(AnnotationDbi::select(x = org.Hs.eg.db,keys = "GO:0072676",keytype = "GOALL",columns = "SYMBOL")$SYMBOL)
  NK_cytotoxicity <- unique(AnnotationDbi::select(x = org.Hs.eg.db,keys = "GO:0042267",keytype = "GOALL",columns = "SYMBOL")$SYMBOL)
  
  plot_data <- EGA_cli[ACTARM=='MPDL3280A']
  plot_data$SQLE <- EGA_mat['SQLE',plot_data$UNI_TRNC]
  use_gsva <- gsva(EGA_mat[,plot_data$UNI_TRNC],list(antigen_presentation=antigen_presentation,
                                                     T_proliferation=T_proliferation,
                                                     II_interferon=II_interferon,
                                                     B_activation=B_activation,
                                                     lymphocyte_migration=lymphocyte_migration,
                                                     NK_cytotoxicity=NK_cytotoxicity
  ),method='ssgsea',kcdf='Gaussian',parallel.sz=8)
  use_gsva <- data.table(sampleID=colnames(use_gsva),t(use_gsva))
  plot_data <- left_join(plot_data,use_gsva,by=c('UNI_TRNC'='sampleID'))
  
  use_data <- plot_data[,14:20]
  colnames(use_data) <- c('SQLE','Antigen presentation',
                          'Positive regulation of T cell proliferation',
                          'Type II interferon production',
                          'Regulation of B cell activation',
                          'Lymphocyte migration',
                          'NK cell mediated cytotoxicity')
  cor_r <-cor(use_data)[,1]
  cor_p <- corrplot::cor.mtest(use_data, conf.level = .95)$p[,1]
  
  plot_data <- data.table(type=names(cor_r),cor=cor_r,p=cor_p)
  plot_data$plotp <- -log10(plot_data$p)
  plot_data <- plot_data[-1,]
  setorder(plot_data,cor)
  
  ggplot(plot_data, aes(x = type, y= cor,color=plotp)) +
    geom_point(aes(size = plotp)) +
    scale_size_continuous(range = c(0.5, 3),limits = c(0, NA)) +
    geom_segment(aes(x=type,xend=type,y=0,yend=cor))+
    scale_color_gradient2(low = "#2166ac",mid = "#d1e5f0",high = "#b31b2c",midpoint = 1.3,limits = c(0, NA)) +
    scale_x_discrete(limits=plot_data$type)+
    labs(x = '', y = 'Spearman coefficient', title = '',
         color = "-log10(p)")+theme_classic()+
    theme(axis.text.x=element_text(angle = 30,hjust = 1,vjust = 1,size = 6,colour = 'black'),
          axis.text.y=element_text(size = 6,colour = 'black'),
          axis.line = element_line(color = 'black',linewidth  = 0.235),
          axis.title = element_text(size = 7),
          plot.title = element_text(hjust=0.5,size = 8),
          legend.title = element_text(size = 7),
          legend.text = element_text(size = 6),
          legend.key.size = unit(3, "mm"),
          legend.key.width = unit(0.3, "cm"),
          legend.key.height = unit(0.3, "cm")
    )
}

# Figs2D
{
  hpa_obj <- readRDS(file = 'Science_Tabula Sapiens_Epithelial.rds')
  hpa_obj_meta <- data.table(cellid=colnames(hpa_obj),hpa_obj@meta.data)
  hpa_obj_meta$sqle <- GetAssayData(hpa_obj)['ENSG00000104549',]
  ggplot(hpa_obj_meta,aes(tissue_in_publication,sqle,fill=tissue_in_publication))+
    geom_boxplot(width=0.5,outlier.shape = NA)+
    scale_fill_manual(values = my_colors(hpa_obj_meta$tissue_in_publication))+
    scale_x_discrete(limits=x_ord)+
    xlab('')+ggtitle('SQLE in Epithelial\nTabula Sapiens Consortium et al. (n = 92,060)')+
    theme_classic()+ylab('Expression Level')+
    theme(axis.text.x=element_text(angle = 90,vjust = 0.5,hjust = 1,size = 6,colour = 'black'),
          axis.title.y = element_text(size = 8),
          axis.text.y = element_text(size = 6,colour = 'black'),
          axis.line = element_line(linewidth  = 0.235), 
          axis.ticks = element_line(linewidth  = 0.235),
          plot.title = element_text(hjust=0.5,size = 8)
    )+NoLegend()
}

# Figs2E
{
  load(file = 'Data/TCGA-NSCLC_GTEx.rda')
  
  use_gene <- 'SQLE'
  plot_data <- TCGA_NSCLC_GTEX_cli
  plot_data$gene <- TCGA_NSCLC_GTEX_tpm[use_gene,plot_data$barcode]
  plot_data$sample_label2 <- 'Tumor'
  plot_data[sample_label%in%c('LUAD_normal','LUSC_normal','GTEX_normal')]$sample_label2 <- 'Normal'
  
  ggplot(plot_data,aes(x=sample_label2,y=gene))+
    geom_boxplot(aes(fill=sample_label2),width=0.5,outlier.shape = NA,linewidth  = 0.235)+
    geom_jitter(fill='white',color='black',shape=21,width =0.1,size=0.4,stroke = 0.1)+
    scale_fill_manual(values=c('Normal'='#a3c6e6','Tumor'='#ffd3d3'))+
    ylab('SQLE Exp.')+xlab('')+ggtitle(paste0('TCGA NSCLC & GTEx'))+
    stat_compare_means(comparisons=list(c('Tumor','Normal')),method ="wilcox.test",size=2)+
    theme_classic()+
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

# Figs2I
{
  use_diff <- FindMarkers(obj_Laughney_epi,ident.1 = 'SQLE_hi',ident.2 = 'SQLE_low',group.by = 'sample_label2',
                          test.use = "wilcox",min.pct = 0.2,logfc.threshold = 0.25)
  use_diff$gene <- rownames(use_diff)
  use_diff <- data.table(use_diff)
  
  bp1 <- enrichGO(use_diff[avg_log2FC>0.25&p_val_adj<0.05,gene],keyType="SYMBOL",ont="BP",OrgDb="org.Hs.eg.db")
  bp2 <- enrichGO(use_diff[avg_log2FC<(-0.25)&p_val_adj<0.05,gene],keyType="SYMBOL",ont="BP",OrgDb="org.Hs.eg.db")
  
  SQLE_hi_select <-c('oxidative phosphorylation',
                     'cellular respiration',
                     'proton transmembrane transport',
                     'cytoplasmic translation',
                     "response to oxidative stress")
  SQLE_low_select <-c('antigen processing and presentation',
                      'leukocyte cell-cell adhesion',
                      'regulation of T cell activation',
                      'regulation of leukocyte cell-cell adhesion',
                      'response to interferon-beta',
                      'regulation of apoptotic signaling pathway',
                      'regulation of immune effector process',
                      'response to interferon-alpha')
  
  plot_data <- rbind(data.table(bp2[Description%in%SQLE_low_select,],label='SQLE_low'),
                     data.table(bp1[Description%in%SQLE_hi_select,],label='SQLE_hi'))
  plot_data$q <- -log10(plot_data$qvalue)
  plot_data$Description <- capitalize_first(plot_data$Description)
  plot_data$Description <- factor(plot_data$Description,levels = rev(plot_data$Description))
  plot_data[label=='SQLE_hi','q'] <- -(plot_data[label=='SQLE_hi',q])
  up <- plot_data[label=='SQLE_hi',]
  down <- plot_data[label=='SQLE_low',]
  
  ggplot(plot_data,aes(x =q, y = Description, fill = label)) +
    geom_col(alpha=0.6) +theme_bw()+
    scale_fill_manual(values = color_SQLE)+
    geom_text(data = up,aes(x = -0.2, y = Description, label = Description),size = 2,hjust = 1)+ 
    geom_text(data = down,aes(x = 0.2, y = Description, label = Description),size = 2,hjust = 0)+
    labs(x = '-log10(qvalue)', y = ' ', title = 'Epithelial cells SQLE_hi vs SQLE_low in Laughney et al.') + 
    theme(axis.text.x=element_text(size = 6,colour = 'black'),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.border = element_blank(),
          axis.line.x = element_line(color = 'black',linewidth  = 0.235),
          axis.title.y = element_text(size = 6),
          axis.title.x = element_text(size = 6),
          plot.title = element_text(hjust=0.5,size = 8)
    )
}

# Figs2J
{
  load(file = 'msigDB_Hallmark.rda')
  inflammatory_genes <- msigdb_Hallmark[gs_name=='HALLMARK_INFLAMMATORY_RESPONSE',gene_symbol]
  
  use_mat <- GetAssayData(obj_Laughney_epi,layer = 'data')
  cells_rankings_Laughney_epi <- AUCell_buildRankings(use_mat, nCores=8, plotStats=TRUE)
  use_score <- AUCell_calcAUC(inflammatory_genes, cells_rankings_Laughney_epi,aucMaxRank=5000)
  plot_data <- obj_Laughney_epi_meta
  plot_data$score <- assay(use_score)[1,]
  
  ggplot(plot_data,aes(x=sample_label2,y=score))+
    geom_boxplot(aes(fill=sample_label2),width=0.5,outlier.shape = NA,linewidth  = 0.235)+
    geom_jitter(fill='white',color='black',shape=21,width =0.1,size=0.4,stroke = 0.1)+
    scale_fill_manual(values=color_SQLE)+
    ylab('')+
    xlab('')+ggtitle('Laughney et al. Epithelial cells')+
    theme_classic() +
    stat_compare_means(comparisons=list(c('SQLE_hi','SQLE_low')),
                       method ="wilcox.test",size=2,bracket.size= 0.235)+ 
    theme(
      axis.text.x=element_text(size = 6,colour = 'black'),
      axis.title.y = element_text(size = 8),
      axis.title.x = element_text(size = 8),
      axis.text.y = element_text(size = 6,colour = 'black'),
      axis.line = element_line(linewidth  = 0.235), #保证坐标轴描边为0.5
      axis.ticks = element_line(linewidth  = 0.235),
      plot.title = element_text(hjust=0.5,size = 8),
      legend.position = 'none'
    )
}


