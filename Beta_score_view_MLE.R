library(ggplot2)
library(ggrepel)
library(dplyr)

#' 生成 Beta Score 对角线散点图的函数
#'
#' @param input_file 输入 CSV 文件的路径
#' @param x_col X轴对应的数据列名 (原脚本中的 Treat1.beta)
#' @param y_col Y轴对应的数据列名 (原脚本中的 Treat2.beta)
#' @param output_filename 输出图片的文件名 (e.g., "Beta_score_view.png")
#' @param x_label X轴显示的标签文字 (默认为 "Control")
#' @param y_label Y轴显示的标签文字 (默认为 "Treatment")
#' @param diagonal_threshold 判定显著性的阈值 (默认为 0.2)
#' @param top_n 需要标记的 Top 基因数量 (默认为 5)
#'
#' @return 返回 ggplot 对象，以便在 RStudio 中查看
plot_beta_score_view <- function(input_file, 
                                 x_col, 
                                 y_col, 
                                 output_filename = "Beta_score_view.png",
                                 x_label = "Control", 
                                 y_label = "Treatment", 
                                 diagonal_threshold = 0.2, 
                                 top_n = 5) {
  
  # 1. 读取数据
  if (!file.exists(input_file)) {
    stop(paste("找不到文件:", input_file))
  }
  gene_data <- read.csv(input_file)
  
  # 检查列是否存在
  if (!all(c(x_col, y_col) %in% names(gene_data))) {
    stop(paste("输入文件中找不到列:", x_col, "或", y_col))
  }
  
  message("正在处理数据并计算差异...")
  
  # 2. 计算差异并分类
  # 注意：原脚本逻辑是 diff = Treat1 - Treat2 (即 X - Y)
  gene_data <- gene_data %>%
    mutate(
      diff = .data[[x_col]] - .data[[y_col]],
      significance = case_when(
        diff > diagonal_threshold   ~ "UP",
        diff < -diagonal_threshold  ~ "DOWN",   
        TRUE                        ~ "Not Significant"
      ),
      significance = factor(significance, levels = c("UP", "DOWN", "Not Significant"))
    )
  
  # 3. 生成标签 (Top N UP and DOWN)
  
  # UP: 差值最大的 Top N
  treatment_labels <- gene_data %>%
    filter(significance == "UP") %>%
    arrange(desc(diff)) %>%
    head(top_n) %>%
    pull(Gene)
  
  # DOWN: 差值最小的 Top N
  control_labels <- gene_data %>%
    filter(significance == "DOWN") %>%
    arrange(diff) %>%
    head(top_n) %>%
    pull(Gene)
  
  # 合并标签
  genes_to_label <- c(as.character(treatment_labels), as.character(control_labels))
  
  # 添加 label 列
  gene_data <- gene_data %>%
    mutate(
      label = ifelse(Gene %in% genes_to_label, as.character(Gene), "")
    )
  
  # 4. 使用 ggplot2 绘图
  p <- ggplot(gene_data, aes(x = .data[[x_col]], y = .data[[y_col]])) +
    geom_point(aes(color = significance), alpha = 0.8, size = 2) +
    
    scale_color_manual(
      values = c(
        "UP" = "#e78ac3",
        "DOWN" = "#8da0cb",
        "Not Significant" = "#d9d9d9"
      )
    ) +
    
    # 添加对角线阈值虚线
    geom_abline(intercept = diagonal_threshold, slope = 1, linetype = "dashed", color = "grey40") +
    geom_abline(intercept = -diagonal_threshold, slope = 1, linetype = "dashed", color = "grey40") +
    
    # 添加标签
    geom_text_repel(
      aes(label = label, color = significance),
      max.overlaps = Inf,
      box.padding = 0.5,
      segment.color = 'grey50',
      size = 3.5,
      show.legend = FALSE
    ) +
    
    labs(
      x = x_label,
      y = y_label
    ) +
    
    theme_bw() +
    theme(
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10),
      legend.position = "none",
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    )
  # coord_cartesian 可以根据需要手动添加，例如: + coord_cartesian(xlim = c(-10, 55))
  
  # 5. 保存并打印
  ggsave(output_filename, p, units = "in", width = 6.5, height = 5)
  message(paste("图表已保存至:", output_filename))
  
  return(p)
}


plot_beta_score_view("diff_result.csv","I7.beta","N7.beta")
