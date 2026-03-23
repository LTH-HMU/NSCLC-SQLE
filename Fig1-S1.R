
# Fig1B 
{
  EGA_cli$plot_label <- factor(EGA_cli$plot_label,levels = c('C1_ICB','C2_ICB','C1_chom','C2_chom'))
  myfit <- survfit(Surv(OS_MONTHS/12,OS_CENSOR==1)~plot_label,data=EGA_cli)
  survdiff(Surv(OS_MONTHS/12,OS_CENSOR==1)~plot_label,data=EGA_cli)$pvalue
  ggsurvplot(fit=myfit,data=EGA_cli,pval=T,risk.table=F,
             ylab="Overall survival(%)", xlab="Survival time (years)",
             palette = c("#F9C556","#0E6EB8",'#B25153','#a3c6e6'),
             linetype=c(1,2,1,2),
             legend=c(0.8,0.8),
             legend.labs = c("Cluster1 Atezo (n=174)","Cluster2 Atezo (n=265)",
                             "Cluster1 Doce (n=192)","Cluster2 Doce (n=260)"),
             surv.median.line = "hv" 
  )+ggtitle('OAK and POPLAR (n = 891)')
}

# Fig1C
{
  plot_data <- EGA_mat[c(cholesterol_synthesis,imm_gene),EGA_cli$sampleid]
  plot_data1 <- t(scale(t(plot_data)))
  col_bar = HeatmapAnnotation(sample_label = use_obj_meta[match(index,sampleid)]$group_label_new,
                              col = list('sample_label'=color_group_new))
  
  bk <- c(seq(-2,-0.1,by=0.02),seq(0,2,by=0.02))
  colour_bk <- c(colorRampPalette(c("#2166ac","#d1e5f0"))(83),
                 colorRampPalette(c("#d1e5f0","#f7f7f7"))(15),
                 colorRampPalette(c("#f7f7f7","#fddbc7"))(15),
                 colorRampPalette(c("#fddbc7","#b2182b"))(84))
  Heatmap(plot_data1,
                cluster_rows=F,
                cluster_columns = F,
                clustering_method_columns='complete',
                show_column_names = F,
                show_row_names = T,
                row_split = row_label$index,
                col = circlize::colorRamp2(bk, colour_bk),
                top_annotation = col_bar,
                row_gap = unit(1, 'mm'),
                row_names_gp = gpar(fontsize = 5),
                row_title_gp = gpar(fontsize = 6),
                border = T,
                border_gp = gpar(col = 'black', lwd = 0.5),
                width = unit(3, "cm"), height = unit(4.5, "cm"))
}

# Fig1D 
{
  plot_cox_res <- cox_res
  plot_cox_res <- rbind(plot_cox_res,cox_res_PFS[5,])
  plot_cox_res <- plot_cox_res[,c('ICB datasets','Cancer type','# Sample','95% CI','p_value','HR','low','upper')]
  plot_cox_res$HR <- log2(plot_cox_res$HR %>% as.numeric())
  plot_cox_res$low <- log2(plot_cox_res$low %>% as.numeric())
  plot_cox_res$upper <- log2(plot_cox_res$upper %>% as.numeric())
  plot_cox_res$` ` <- paste(rep(" ", dim(plot_cox_res)[1]+1), collapse = " ")
  setorder(plot_cox_res,p_value)
  
  p <- forestploter::forest(data = as.matrix(plot_cox_res[,c(1:3,9,4,5)]),   
                            est = plot_cox_res[, HR] %>% as.numeric(),          
                            lower = plot_cox_res[, low] %>% as.numeric(),  
                            upper = plot_cox_res[, upper] %>% as.numeric(),  
                            sizes = 0.4,ci_column = 4,ref_line = 0,              
                            xlab = 'log2(HR)',theme = tm) 
  pp <- edit_plot(p, row = c(1,2), gp = gpar(col = "red"))
  pp <- add_border(pp, part = "header", where = 'bottom')
  pp <- add_border(pp, part = "header", where = 'top')
  
}

# FigS1A
{
  diff_result <- apply(EGA_mat,1,function(x){
    index1 <- use_obj_meta[group_label_new=='cholesterol_synthesis',sampleid]
    index2 <- use_obj_meta[group_label_new=='immune',sampleid]
    
    p <- wilcox.test(x[index1], x[index2])$p.value
    logfc <- mean(x[index1])-mean(x[index2])
    mean1 <- mean(x[index1])
    mean2 <- mean(x[index2])
    return(c('p'=p,'logFC'=logfc,'mean_cholesterol_hi'=mean1,'mean_immune_hi'=mean2))
  })
  
  diff_result <- t(diff_result)
  diff_datatable <- data.frame(diff_result)
  diff_datatable$gene <- rownames(diff_result)
  diff_datatable <- data.table(diff_datatable)
  diff_datatable$fdr <- p.adjust(diff_datatable$p,method = 'BH')
  setorder(diff_datatable,fdr)
  
  load(file = file.path(step1_path,'EGAall_diff_cholesterol_synthesis_vs_cholesterol_efflux.rda'))
  diff_datatable
  diff_datatable[gene%in%cholesterol_synthesis_new,]
  diff_datatable[gene%in%cholesterol_efflux_new,]
  
  bp1 <- enrichGO(diff_datatable[logFC>0.25&fdr<0.05,gene],keyType="SYMBOL",ont="BP",OrgDb="org.Hs.eg.db")
  bp2 <- enrichGO(diff_datatable[logFC< -0.25&fdr<0.05,gene],keyType="SYMBOL",ont="BP",OrgDb="org.Hs.eg.db")
  
  func_res <- list(BP_C1=bp1@result[bp1@result$p.adjust < 0.05,],
                   BP_C2=bp2@result[bp2@result$p.adjust < 0.05,])
  
  pre_select <- c('cholesterol biosynthetic process',
                  'steroid metabolic process',
                  'steroid biosynthetic process',
                  'bile acid and bile salt transport',
                  'lipid oxidation'
  )
  post_select <- c('lymphocyte costimulation',
                   'positive regulation of lymphocyte migration',
                   'antigen processing and presentation of peptide antigen via MHC class I',
                   'leukocyte activation involved in inflammatory response'
  )
  plot_data <- rbind(data.table(data.table(func_res[[1]])[Description%in%pre_select,],label='c1'),
                     data.table(data.table(func_res[[2]])[Description%in%post_select,],label='c2'))
  plot_data$q <- -log10(plot_data$qvalue)
  
  plot_data$Description <- factor(plot_data$Description,levels = rev(plot_data$Description))
  plot_data[label=='c2','q'] <- -(plot_data[label=='c2',q])
  
  up <- plot_data[label=='c1',]
  down <- plot_data[label=='c2',]
  
  ggplot(plot_data,aes(x =q, y = Description, fill = label)) + 
    geom_col(alpha=1) + 
    theme_bw()+
    scale_fill_manual(values = c('c1'="#B25153",'c2'='#0E6EB8'))+
    geom_text(data = up,aes(x = -0.2, y = Description, label = Description),size = 2,hjust = 1)+ 
    geom_text(data = down,aes(x = 0.2, y = Description, label = Description),size = 2,hjust = 0)+ 
    labs(x = '-log10(qvalue)', y = ' ', title = 'C1 vs. C2') + 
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

# FigS1B
{
  use_path <- c("cholesterol metabolic process","cholesterol efflux",
                "cholesterol binding","cholesterol homeostasis","cholesterol transfer activity",
                "cholesterol transport",'cholesterol esterification',"cholesterol storage")
  cholesterol_fun <- data.table(sampleid=EGA_cli$UNI_TRNC)
  for (i in all_path) {
    tmp_gene <- DB_GO_all[Term==i,gene]
    tmp_gsva <- gsva(as.matrix(EGA_mat[,EGA_cli$UNI_TRNC]),list(tmp_gene),method='ssgsea',kcdf='Gaussian',parallel.sz=8)
    tmp <- data.table(tmp_gsva[1,])
    colnames(tmp) <- i
    cholesterol_fun <- cbind(cholesterol_fun,tmp)
  }
  
  radar_data <- t(cholesterol_fun[,-1])
  colnames(radar_data) <- cholesterol_fun$sampleid
  radar_data_scale <- t(scale(t(radar_data)))
  
  plot_data2 <- t(groupMeans(radar_data_scale,groups = use_obj_meta$group_label_new))
  plot_data2 <- plot_data2[,c('cholesterol biosynthetic process',
                              'intracellular cholesterol transport',
                              'cholesterol import',
                              'regulation of cholesterol biosynthetic process',
                              'cholesterol transport',
                              'positive regulation of cholesterol efflux',
                              'cholesterol esterification',
                              'cholesterol catabolic process')]
  
  use_data <- data.table(group=rownames(plot_data2),plot_data2)
  use_data$group <- factor(use_data$group, levels = names(color_group_new))
  
  ggradar(use_data,
          base.size = 100,
          grid.min = -0.5, 
          grid.mid = 0, 
          grid.max = 0.5,
          values.radar = NA, 
          gridline.mid.colour = 'grey',
          axis.label.size = 3, 
          group.colours = color_group_new,
          group.point.size = 3,
          group.line.width = 1, 
          background.circle.colour = '#D7D6D1', 
          background.circle.transparency = 0.2, 
          legend.position = 'none',
          legend.text.size = 3)
  
}

# FigS1C
{
  plot_cor <- dt_2_df(plot_data_cor[-1,])
  plot_p <- dt_2_df(plot_data_p[-1,])
  
  plot_cor <- plot_cor[,type_order]
  
  bk <- c(seq(-0.49,0.2,by=0.01))
  colour_bk <- c(colorRampPalette(c("#2166ac","#74c0fc"))(20),
                 colorRampPalette(c("#74c0fc","#d1e5f0"))(20),
                 colorRampPalette(c("#d1e5f0","#f7f7f7"))(30))

  Heatmap(plot_cor_new,
          show_row_names = T,
          show_column_names = T,
          cluster_columns = F,
          cluster_rows = F,
          cluster_row_slices = FALSE, 
          clustering_method_rows='ward.D',
          clustering_method_columns='ward.D',
          col = circlize::colorRamp2(bk, colour_bk),
          column_names_gp = gpar(fontsize = 5),
          row_names_gp = gpar(fontsize = 5,fontface = "italic"),
          border = T,
          border_gp = gpar(col = 'grey80', lwd = 0.5), 
          use_raster = F,
          width = unit(5, "cm"), height = unit(6, "cm"),
  )
  
}

# FigS1D
{
  plot_data <- cor_TCGA_res
  plot_data$plotp <- -log10(plot_data$cor_p)
  ggplot(plot_data, aes(x = Dataset, y= cor_r,color=plotp)) +
    geom_point(size=2) +
    geom_segment(aes(x=Dataset,xend=Dataset,y=0,yend=cor_r))+
    scale_color_gradient2(low = "#2166ac",mid = "#d1e5f0",high = "#b31b2c",midpoint = 1.3) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#999999")+
    scale_x_discrete(limits=plot_data$Dataset)+
    labs(x = 'TCGA cancer type', y = 'Spearman\'s corrlation', title = '',
         color = "-log10(p)")+theme_classic()+
    theme(axis.text.x=element_text(angle = 90,hjust = 1,vjust = 0.5,size = 6,colour = 'black'),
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




