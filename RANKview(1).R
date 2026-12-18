# Title     : 基因差异分析作图
# Objective : 传参：gdata和基因列表
# Created by: Janfer
# Created on: 2025/7/8
library(ggrepel)
library(RColorBrewer)
library(dplyr)
library(MAGeCKFlute)
library(RColorBrewer)

RankView_rra <- function(gdata, rank, genes_to_plot = "", outdir) {
  if (is.null(gdata) || nrow(gdata) == 0) {
    warning("RankView_rra(", rank, "): gdata 为空，跳过绘图")
    return(FALSE)
  }

  # 1. 预先处理数据，以便后续提取 Top 10 基因
  if (rank == "positive") {
    data <- data.frame(gene = gdata$id, rra_score = gdata$poscore, log2fc = gdata$logFC)
  } else {
    data <- data.frame(gene = gdata$id, rra_score = gdata$negscore, log2fc = gdata$logFC)
  }
  data$Rank <- rank(data$rra_score, ties.method = "first")
  data_sorted <- data[order(data$Rank),]
  
  # 2. 解析基因列表：如果留空，则自动获取排名前 10 的基因
  if (is.null(genes_to_plot) || genes_to_plot == "") {
    gene_list <- data_sorted$gene[seq_len(min(10L, nrow(data_sorted)))]
  } else {
    gene_list <- strsplit(genes_to_plot, ",")[[1]]
  }
  
  # 3. 绘制 ScatterView（单方向无数据时跳过，避免 0 行 data.frame 报错）
  if (rank == "positive") {
    scatter_data <- gdata[!is.na(gdata$logFC) & gdata$logFC > 0, , drop = FALSE]
    scatter_group <- "top"
    scatter_file <- file.path(outdir, "RRA/ScatterView_positive.svg")
  } else {
    scatter_data <- gdata[!is.na(gdata$logFC) & gdata$logFC < 0, , drop = FALSE]
    scatter_group <- "bottom"
    scatter_file <- file.path(outdir, "RRA/ScatterView_negative.svg")
  }

  if (nrow(scatter_data) == 0) {
    warning("RankView_rra(", rank, "): 该方向无基因数据，跳过 ", basename(scatter_file))
  } else {
    tryCatch({
      p_sc <- ScatterView(scatter_data, x = "RandomIndex", y = "logFC",
                          label = "Symbol", auto_cut_y = nrow(scatter_data) >= 2,
                          groups = scatter_group, toplabels = gene_list,
                          max.overlaps = Inf)
      ggsave(scatter_file, p_sc, width = 5, height = 4)
    }, error = function(e) {
      warning("RankView_rra(", rank, "): ScatterView 绘图失败，已跳过：", e$message)
    })
  }
  
  # 4. 准备 ggplot (RankView) 的高亮数据
  highlight_data <- data_sorted %>% dplyr::filter(gene %in% gene_list)
  color_palette <- colorRampPalette(brewer.pal(10, "Set3"))(max(10L, nrow(highlight_data)))
  
  # 5. 绘制 RankView
  p <- ggplot() +
    # 绘制所有普通点（灰色）
    geom_point(
      data = data_sorted[!data_sorted$gene %in% highlight_data$gene,],
      aes(x = Rank, y = -log10(rra_score)),
      color = "grey80",
      size = 1,
      alpha = 0.6
    ) +
    # <--- 这里删除了 geom_smooth 代码块 --->
    # 绘制高亮点（不同颜色）
    geom_point(
      data = highlight_data,
      aes(x = Rank, y = -log10(rra_score), color = gene),
      size = 3
    ) +
    # 自定义颜色和图例
    scale_color_manual(
      values = color_palette,      
      breaks = highlight_data$gene  
    ) +
    labs(
      x = "Genes",
      y = "-log10(rra_score)"
    ) +
    theme_classic() +
    theme(
      legend.position = c(0.85, 0.55),  
      legend.background = element_rect(fill = "white", color = "black")
    )
  
  if (rank == "positive") {
    ggsave(file.path(outdir, "RRA/RankView_positive.svg"), p, units = "in", width = 6, height = 4)
  } else{
    ggsave(file.path(outdir, "RRA/RankView_negative.svg"), p, units = "in", width = 6, height = 4)
  }
  
  return(TRUE)
}

sgRNAView <- function(gdata,
                      sdata,             # <--- 参数名改成了 sdata
                      rank,
                      genes_to_plot = "",
                      outdir = "",
                      binwidth = 0.8,
                      interval = 0.2) {
  if (is.null(gdata) || nrow(gdata) == 0 || is.null(sdata) || nrow(sdata) == 0) {
    warning("sgRNAView(", rank, "): 输入数据为空，跳过绘图")
    return(FALSE)
  }
  
  # 1. 基因列表处理
  if (!is.null(genes_to_plot) && genes_to_plot != "") {
    gene_list <- strsplit(genes_to_plot, ",")[[1]]
  } else {
    gene_list <- NULL
  }
  
  # 2. 直接使用传入的数据框，不再使用 read.table
  df <- sdata  
  
  # 3. 绘图基因选择逻辑（留空自动取 Top 10）
  if (is.null(gene_list) || length(gene_list) == 0) {
    if (rank == "positive") {
      data <- data.frame(gene = gdata$id, rra_score = gdata$poscore, log2fc = gdata$logFC)
    } else {
      data <- data.frame(gene = gdata$id, rra_score = gdata$negscore, log2fc = gdata$logFC)
    }
    data$Rank <- rank(data$rra_score, ties.method = "first")
    data_sorted <- data[order(data$Rank),]
    highlight_data <- data_sorted[seq_len(min(10L, nrow(data_sorted))), , drop = FALSE]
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
  
  # 4. 准备 ggplot 数据
  plot_data <- df %>%
    dplyr::filter(Gene %in% selected_genes) %>%
    dplyr::mutate(
      Gene = factor(Gene, levels = gene_order),
      color_group = ifelse(LFC > 0, "pos", "neg"),
      gene_index = as.numeric(Gene),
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
  if (!is.finite(x_padding) || x_padding == 0) {
    x_padding <- 0.5
  }
  plot_xlim <- c(x_min - x_padding, x_max + x_padding)
  
  background_rects <- data.frame(
    ymin = (1:length(gene_order) - 1) * (binwidth + interval),
    ymax = ((1:length(gene_order) - 1) * (binwidth + interval)) + binwidth
  )
  
  # 5. 开始画图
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
  
  # 保存图片
  if (rank == "positive") {
    ggsave(file.path(outdir, "RRA/sgRNAView_positive.svg"), p, units = "in", width = 6.5, height = 5)
  } else {
    ggsave(file.path(outdir, "RRA/sgRNAView_negative.svg"), p, units = "in", width = 6.5, height = 5)
  }
  
  return(TRUE)
}
