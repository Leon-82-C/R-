library(ggplot2)
library(dplyr)

#' @title 创建 sgRNA 条形视图
#' @description 根据 sgRNA 的 LFC 值，生成条形图，用于可视化展示特定基因或自动筛选出的基因的表现。
#'
#' @param df 一个数据框，必须包含 'Gene' (基因名称) 和 'LFC' (对数倍数变化) 这两列。
#' @param genes_to_plot 一个包含基因名称的向量。如果提供此参数，函数将只绘制这些基因 (指定模式)。默认为 `NULL`，即进入自动筛选模式。
#' @param top_n 在自动模式下，选择排名最靠前的基因数量。默认为 `5`。
#' @param bottom_n 在自动模式下，选择排名最靠后的基因数量。默认为 `5`。
#' @param rank_method 字符串，指定在自动模式下对基因进行排序的算法。可用选项包括:
#'   - `"median"` (默认): 根据每个基因对应的所有 sgRNA LFC值的 **中位数**进行排序。
#'   - `"mean"`: 根据每个基因对应的所有 sgRNA LFC值的 **均值**进行排序。
#'   - `"secondbest"`: 使用 **第二高的 LFC值** 排序；对于负向筛选（Bottom N），使用 **第二低的 LFC值** 排序。
#' @param binwGeneth 每个基因区域的高度。默认为 `0.8`。
#' @param interval 基因区域之间的垂直间距。默认为 `0.2`。
#'
#' @return 一个 ggplot 图表对象
#'
#' @examples
#' # my_data <- read.csv("sdata.csv")
#' # sgRNAView(my_data, rank_method = "median")
#' # sgRNAView(my_data, rank_method = "mean")
#' # sgRNAView(my_data, rank_method = "secondbest")
#' # sgRNAView(my_data, genes_to_plot = c("GPI", "KRAS"))

sgRNAView <- function(df, 
                      genes_to_plot = NULL, 
                      top_n = 5, 
                      bottom_n = 5,
                      rank_method = "median",
                      binwGeneth = 0.8, 
                      interval = 0.2) {
  
  # --- 参数 ---
  required_cols <- c("Gene", "LFC")
  
  # --- 绘图基因选择逻辑 ---
  if (is.null(genes_to_plot) || length(genes_to_plot) == 0) {
    
    # 根据选择的算法计算
    if (rank_method == "mean") {
      gene_rank_metric <- df %>%
        group_by(Gene) %>%
        summarise(metric = mean(LFC, na.rm = TRUE)) %>%
        arrange(metric)
      
      bottom_genes <- head(gene_rank_metric$Gene, bottom_n)
      top_genes <- tail(gene_rank_metric$Gene, top_n)
      
    } else if (rank_method == "secondbest") {
      get_nth_lfc <- function(lfc_values, n = 2, decreasing = TRUE) {
        if (length(lfc_values) < n) {
          return(sort(lfc_values, decreasing = decreasing)[1])
        }
        return(sort(lfc_values, decreasing = decreasing)[n])
      }
      
      gene_scores <- df %>%
        group_by(Gene) %>%
        summarise(
          pos_score = get_nth_lfc(LFC, n = 2, decreasing = TRUE), 
          neg_score = get_nth_lfc(LFC, n = 2, decreasing = FALSE) 
        )
      
      top_genes <- gene_scores %>% arrange(desc(pos_score)) %>% head(top_n) %>% pull(Gene)
      bottom_genes <- gene_scores %>% arrange(neg_score) %>% head(bottom_n) %>% pull(Gene)
      
    } else { # 默认为 "median" 算法
      if (rank_method != "median") {
        warning("未知的 'rank_method' 参数: '", rank_method, "'。将使用默认的 'median' 算法。")
      }
      gene_rank_metric <- df %>%
        group_by(Gene) %>%
        summarise(metric = median(LFC, na.rm = TRUE)) %>%
        arrange(metric)
      
      bottom_genes <- head(gene_rank_metric$Gene, bottom_n)
      top_genes <- tail(gene_rank_metric$Gene, top_n)
    }
    
    selected_genes <- unique(c(bottom_genes, top_genes))
    
  } else { # 指定基因模式
    selected_genes <- genes_to_plot[genes_to_plot %in% df$Gene]
    
  }
  
  gene_order <- df %>%
    filter(Gene %in% selected_genes) %>%
    group_by(Gene) %>%
    summarise(median_lfc = median(LFC, na.rm = TRUE)) %>%
    arrange(median_lfc) %>%
    pull(Gene)
  
  plot_data <- df %>%
    filter(Gene %in% selected_genes) %>%
    mutate(
      Gene = factor(Gene, levels = gene_order),
      color_group = ifelse(LFC > 0, "pos", "neg"),
      gene_index = as.numeric(Gene),
      y_start = (gene_index - 1) * (binwGeneth + interval),
      y_end = y_start + binwGeneth
    )
  if(nrow(plot_data) == 0) {
    message("没有找到符合条件的基因数据，返回一个空图表。")
    return(ggplot() + theme_voGene())
  }
  x_max <- max(plot_data$LFC, na.rm = TRUE); x_min <- min(plot_data$LFC, na.rm = TRUE)
  x_padding <- (x_max - x_min) * 0.05 
  plot_xlim <- c(x_min - x_padding, x_max + x_padding)
  background_rects <- data.frame(
    ymin = (1:length(gene_order) - 1) * (binwGeneth + interval),
    ymax = ((1:length(gene_order) - 1) * (binwGeneth + interval)) + binwGeneth
  )
  
  p <- ggplot() +
    geom_rect(data = background_rects, aes(xmin = plot_xlim[1], xmax = plot_xlim[2], ymin = ymin, ymax = ymax), fill = "gray90", color = "black", size = 0.5) +
    geom_segment(data = background_rects, aes(x = plot_xlim[1], xend = plot_xlim[1], y = ymin, yend = ymax), color = "black", size = 0.5) +
    geom_segment(data = plot_data, aes(x = LFC, xend = LFC, y = y_start, yend = y_end, color = color_group)) +
    scale_color_manual(values = c("pos" = "#e41a1c", "neg" = "#377eb8")) +
    scale_y_continuous(breaks = (1:length(gene_order) - 1) * (binwGeneth + interval) + (binwGeneth / 2), labels = gene_order, expand = c(0, 0)) +
    coord_cartesian(xlim = plot_xlim, expand = FALSE) +
    labs(x = "Log2(Fold change)", y = NULL) +
    theme_classic() +
    theme(legend.position = "none", axis.ticks.y = element_blank(), axis.line = element_blank())
  
  return(p)
}



