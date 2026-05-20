# Title     : 基因差异分析作图
# Objective : 传参：gdata和基因列表
# Created by: Leon
# Created on: 2025/9/5

library(ggrepel)
library(RColorBrewer)
library(dplyr)
library(MAGeCKFlute)
library(RColorBrewer)
library(readr)

RankView_drugz <- function(gdata, rank, genes_to_plot = NULL, outdir) {
  gdata <- read.delim(gdata)
  gdata$RandomIndex = sample(1:nrow(gdata), nrow(gdata))
  color_palette <- brewer.pal(10, "Set3")
  
  if (rank == "positive") {
    # RRA Score正筛
    data <- data.frame(gene = gdata$GENE, normZ = gdata$normZ)
    data <- data[data$normZ > 0, ]
    data$Rank <- rank(-data$normZ, ties.method = "first")
    data_sorted <- data[order(data$Rank),]
    p3 <- ScatterView(gdata[gdata$normZ > 0, ], x = "RandomIndex", y = "normZ",
                      label = "GENE", auto_cut_y = TRUE,groups = "top", top = 5, , max.overlaps=500)
    ggsave(file.path(outdir, "temp/ScatterView_positive.png"),
           p3, width = 5, height = 4)
    
  } else {
    # RRA Score负筛
    data <- data.frame(gene = gdata$GENE, normZ = gdata$normZ)
    data <- data[data$normZ < 0, ]
    data$Rank <- rank(data$normZ, ties.method = "first")
    data_sorted <- data[order(data$Rank),]
    p4 <- ScatterView(gdata[gdata$normZ < 0, ], x = "RandomIndex", y = "normZ",
                      label = "GENE", auto_cut_y = TRUE, groups = "bottom" ,top = 5 , max.overlaps=500)
    ggsave(file.path(outdir, "temp/ScatterView_negative.png"),
           p4, width = 5, height = 4)
  }
  
  # --- 基因高亮逻辑 ---
  if (!is.null(genes_to_plot)) {
    # 如果提供了基因列表，则使用该列表进行高亮显示
    gene_list <- strsplit(genes_to_plot, ",")[[1]]
    highlight_data <- data_sorted %>% filter(gene %in% gene_list)
    
    p3 <- ScatterView(gdata[gdata$normZ > 0, ], x = "RandomIndex", y = "normZ",
                      label = "GENE", auto_cut_y = TRUE, groups = "top", toplabels = gene_list, max.overlaps=500)
    ggsave(file.path(outdir, "temp/ScatterView_positive.png"),
           p3, width = 5, height = 4)
    
    p4 <- ScatterView(gdata[gdata$normZ < 0, ], x = "RandomIndex", y = "normZ",
                      label = "GENE", auto_cut_y = TRUE, groups = "bottom", toplabels = gene_list, , max.overlaps=500)
    ggsave(file.path(outdir, "temp/ScatterView_negative.png"),
           p4, width = 5, height = 4)
    
  } else {
    # 否则，默认高亮显示排名前10的基因
    highlight_data <- data_sorted[1:10,]
  }
  
  if (rank == "positive") {

    p <- ggplot() +
      # 绘制所有普通点（灰色）
      geom_point(
        data = data_sorted[!data_sorted$gene %in% highlight_data$gene,],
        aes(x = Rank, y = log10(normZ)),
        color = "grey80",
        size = 1,
        alpha = 0.6
      ) +
      # 绘制高亮点
      geom_point(
        data = highlight_data,
        aes(x = Rank, y = log10(normZ), color = gene),
        size = 3
      ) +
      # 自定义颜色和图例
      scale_color_manual(
        values = color_palette,
        breaks = highlight_data$gene
      ) +
      # 主题和标签调整
      labs(
        x = "Genes",
        y = "log10(normZ)"
      ) +
      theme_classic() +
      theme(
        plot.title = element_text(hjust = 0.5),
        legend.position.inside = c(0.85, 0.55),
        legend.background = element_rect(fill = "white", color = "black")
      )
    
    if (rank == "positive") {
      ggsave(file.path(outdir, "temp/RankView_positive.png"), p, units = "in", width = 6, height = 4)
    } else{
      ggsave(file.path(outdir, "temp/RankView_negative.png"), p, units = "in", width = 6, height = 4)
    }
    return(TRUE)
  } else {
    
    p <- ggplot() +
      # 绘制所有普通点（灰色）
      geom_point(
        data = data_sorted[!data_sorted$gene %in% highlight_data$gene,],
        aes(x = Rank, y = log10(-normZ)),
        color = "grey80",
        size = 1,
        alpha = 0.6
      ) +
      # 绘制高亮点
      geom_point(
        data = highlight_data,
        aes(x = Rank, y = log10(-normZ), color = gene),
        size = 3
      ) +
      # 自定义颜色和图例
      scale_color_manual(
        values = color_palette,
        breaks = highlight_data$gene
      ) +
      # 主题和标签调整
      labs(
        x = "Genes",
        y = "log10(-normZ)"
      ) +
      theme_classic() +
      theme(
        plot.title = element_text(hjust = 0.5),
        legend.position.inside = c(0.85, 0.55),
        legend.background = element_rect(fill = "white", color = "black")
      )
    
    if (rank == "positive") {
      ggsave(file.path(outdir, "temp/RankView_positive.png"), p, units = "in", width = 6, height = 4)
    } else{
      ggsave(file.path(outdir, "temp/RankView_negative.png"), p, units = "in", width = 6, height = 4)
    }
    return(TRUE)
  }
}

sgRNAView_drugz <- function(rank,
                      gdata,
                      genes_to_plot = NULL,
                      outdir="",
                      filepath="",
                      binwidth = 0.8,
                      interval = 0.2) {

  if (!is.null(genes_to_plot) || length(genes_to_plot) != 0) {
    gene_list <- strsplit(genes_to_plot, ",")[[1]]}else{
      gene_list <- NULL
    }
  df <- read_csv(filepath)
  gdata <- read.delim(gdata)
  # --- 绘图基因选择逻辑 ---
  if (is.null(gene_list) || length(gene_list) == 0) {
    
    if (rank == "positive") {
      # RRA Score正筛
      data <- data.frame(gene = gdata$GENE, normZ = gdata$normZ)
      data<- data[data$normZ > 0, ]
      data$Rank <- rank(-data$normZ, ties.method = "first")
      data_sorted <- data[order(data$Rank),]
    } else {
      # RRA Score负筛
      data <- data.frame(gene = gdata$GENE, normZ = gdata$normZ)
      data<- data[data$normZ < 0, ]
      data$Rank <- rank(data$normZ, ties.method = "first")
      data_sorted <- data[order(data$Rank),]
    }
    highlight_data <- data_sorted[1:10,]
    selected_genes <- highlight_data$gene
  } else {
    genes_exist <- gene_list[gene_list %in% df$Gene]
    genes_missing <- gene_list[!gene_list %in% df$Gene]
    if(length(genes_missing) > 0) {
      warning("以下指定的基因在数据中未找到，将被忽略: ", paste(genes_missing, collapse=", "))
    }
    if(length(genes_exist) == 0) {
      stop("所有指定的基因在数据中都未找到，无法绘图。")
    }
    selected_genes <- genes_exist
  }
  
  gene_order <- rev(selected_genes)
  
  ## ========== 修改结束 ============ ##
  
  plot_data <- df %>%
    dplyr::filter(GENE %in% selected_genes) %>%
    mutate(
      GENE = factor(GENE, levels = gene_order),
      color_group = ifelse(LFC > 0, "pos", "neg"),
      gene_index = as.numeric(GENE),
      y_start = (gene_index - 1) * (binwidth + interval),
      y_end = y_start + binwidth
    )
  
  if(nrow(plot_data) == 0) {
    message("没有找到符合条件的基因数据，返回一个空图表。")
    return(ggplot() + theme_void())
  }
  
  x_max <- max(plot_data$LFC, na.rm = TRUE)
  x_min <- min(plot_data$LFC, na.rm = TRUE)
  x_padding <- (x_max - x_min) * 0.05
  plot_xlim <- c(x_min - x_padding, x_max + x_padding)
  
  background_rects <- data.frame(
    ymin = (1:length(gene_order) - 1) * (binwidth + interval),
    ymax = ((1:length(gene_order) - 1) * (binwidth + interval)) + binwidth
  )
  
  p <- ggplot() +
    geom_rect(
      data = background_rects,
      aes(xmin = plot_xlim[1], xmax = plot_xlim[2], ymin = ymin, ymax = ymax),
      fill = "gray90", color = "black", size = 0.5
    ) +
    geom_segment(
      data = background_rects,
      aes(x = plot_xlim[1], xend = plot_xlim[1], y = ymin, yend = ymax),
      color = "black", size = 0.5
    ) +
    geom_segment(
      data = plot_data,
      aes(x = LFC, xend = LFC, y = y_start, yend = y_end, color = color_group)
    ) +
    scale_color_manual(values = c("pos" = "#e41a1c", "neg" = "#377eb8")) +
    scale_y_continuous(
      breaks = (1:length(gene_order) - 1) * (binwidth + interval) + (binwidth / 2),
      labels = gene_order,
      expand = c(0, 0)
    ) +
    coord_cartesian(xlim = plot_xlim, expand = FALSE) +
    labs(x = "Log2(Fold change)", y = NULL) +
    theme_classic() +
    theme(
      legend.position = "none",
      axis.ticks.y = element_blank(),
      axis.line = element_blank()
    )
  ggsave(file.path(outdir, "temp/RankView_sgRNA.png"), p, units = "in", width = 6.5, height = 5)
  return(TRUE)
}

sgRNAView_drugz('positive',
                            gdata = "CRK24-026_drugz.results.txt",
                            genes_to_plot = NULL,
                            outdir="./",
                            filepath="CRK24-026-lfc.txt") 
  

