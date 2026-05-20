library(ggrepel)
library(ggplot2)
library(dplyr)

#' @title 创建灵活的基因筛选散点图 (Bug 修复版)
#' @description 根据 logFC 值生成一个散点图，能够灵活展示正向、负向或双向的筛选结果，并高亮标记重要的基因。
#'
#' @param gdata 一个数据框，必须包含 'id' (基因名称) 和 'logFC' (对数倍数变化) 这两列。
#' @param genes_to_label 一个包含基因名称的向量。用于高亮标记您指定的基因。默认为 `NULL`。
#' @param auto_label_top_n 在自动模式下，根据 `view_mode` 标记排名最靠前（或最靠后）的基因数量。默认为 `5`。
#' @param view_mode 字符串，控制图表的显示模式。可用选项包括:
#'   - `"positive"` (默认): 只显示 logFC > 0 的数据点。
#'   - `"negative"`: 只显示 logFC < 0 的数据点。
#'   - `"both"`: 显示所有数据点。
#' @param pos_threshold 正向筛选的 logFC 阈值，高于此值的点会被高亮。默认为 `0.1`。
#' @param neg_threshold 负向筛选的 logFC 阈值，低于此值的点会被高亮。默认为 `-0.1`。
#' @param pos_color 正向高亮点的颜色。默认为 `"#e78ac3"`。
#' @param neg_color 负向高亮点的颜色。默认为 `"#1f78b4"`。
#' @param other_color 其他数据点的颜色。默认为 `"#d9d9d9"`。
#'
#' @return 一个 ggplot 图表对象。
#' @example 
#'neg_plot <- ScatterView(gdata = my_data, view_mode = "negative", auto_label_top_n = 20)
#'pos_plot <- ScatterView(gdata = my_data, view_mode = "positive",auto_label_top_n = 15)

ScatterView <- function(gdata, 
                        genes_to_label = NULL, 
                        auto_label_top_n = 5,
                        view_mode = "positive",
                        pos_threshold = 0.1,
                        neg_threshold = -0.1,
                        pos_color = "#e78ac3",
                        neg_color = "#1f78b4",
                        other_color = "#d9d9d9") {
  
  # --- 参数检查 ---
  required_cols <- c("id", "logFC")
  
  if (view_mode == "positive") {
    plot_data <- gdata %>% filter(logFC > 0)
  }
  else if(view_mode == "negative") {
    plot_data <- gdata %>% filter(logFC < 0)
  }
  
  if (nrow(plot_data) > 0) {
    if (view_mode == "negative") {
      plot_data$Rank <- rank(plot_data$logFC) # 负向模式：logFC越小，排名越高
    } else {
      plot_data$Rank <- rank(-plot_data$logFC) # 正向模式：logFC越大，排名越高
    }
  }
  
  
  # 准备标签
  label_data <- plot_data[0, ] 
  if (auto_label_top_n > 0) {
    n_to_label <- min(auto_label_top_n, nrow(plot_data))
    label_data <- bind_rows(label_data, plot_data %>% filter(Rank <= n_to_label))
  }
  if (!is.null(genes_to_label)) {
    # 添加指定基因
    label_data <- bind_rows(label_data, plot_data %>% filter(id %in% genes_to_label))
  }
  label_data <- label_data %>% distinct(id, .keep_all = TRUE)
  
  plot_data <- plot_data %>%
    mutate(
      color_group = case_when(
        logFC >= pos_threshold  ~ "pos",
        logFC <= neg_threshold  ~ "neg",
        TRUE                    ~ "other"
      )
    )
  
  p <- ggplot(plot_data, aes(x = RandomIndex, y = logFC)) +
    geom_point(aes(color = color_group), alpha = 0.7, size = 1.5) +
    scale_color_manual(
      values = c("pos" = pos_color, "neg" = neg_color, "other" = other_color),
      name = "Group"
    ) +
    geom_text_repel(
      data = label_data,
      aes(label = id),
      size = 5,
      box.padding = unit(0.4, "lines"),
      point.padding = unit(0.4, "lines"),
      max.overlaps = Inf
    ) +
    labs(x = "Random Index", y = "log2FC") +
    theme_bw() +
    theme(
      axis.title = element_text(size = 16),
      axis.text = element_text(size = 14, color = "black"),
      panel.grid.minor = element_blank(),
      axis.line = element_line(color = "black"),
      legend.position = 'none'
    )
  
  return(p)
}




