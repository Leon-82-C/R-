#' @title 绘制sgRNA分布均匀性（Gini指数）图
#' @description 根据MAGEcK的countsummary文件，为每个样本生成一个带有颜色渐变的条形图，
#'              以可视化Gini指数。
#' @param input_file chr. `countsummary.csv` 文件的完整路径。
#' @param output_file chr. 输出PNG图片的完整路径和文件名。
#' @param plot_width num. 输出图片的宽度（单位：英寸）。
#' @param plot_height num. 输出图片的高度（单位：英寸）。
#' @return 返回一个 ggplot 对象。
#' @export
plot_gini_index <- function(input_file, output_file, plot_width = 5, plot_height = 4) {
  
  # 1. 读取数据
  # 确保必要的库已加载: dplyr, tidyr, ggplot2
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  
  df <- read.csv(input_file)
  
  # 2. 创建用于颜色渐变的数据
  n_segments <- 100 # 定义颜色渐变的平滑度
  gradient_data <- df %>%
    rowwise() %>%
    mutate(
      y_segment = list(seq(0, GiniIndex, length.out = n_segments + 1)),
      color_weight = list(seq(0, 1, length.out = n_segments + 1))
    ) %>%
    ungroup() %>%
    unnest(cols = c(y_segment, color_weight)) %>%
    mutate(
      y_min = y_segment,
      y_max = lead(y_segment),
      gradient_value = y_min / GiniIndex
    ) %>%
    filter(!is.na(y_max) & GiniIndex > 0)
  
  # 3. 创建ggplot图表
  p <- ggplot(gradient_data, aes(x = Label)) +
    geom_rect(aes(
      xmin = as.numeric(factor(Label)) - 0.4,
      xmax = as.numeric(factor(Label)) + 0.4,
      ymin = y_min,
      ymax = y_max,
      fill = gradient_value),
      color = NA
    ) +
    labs(title = "Evenness of sgRNA reads", x = "Sample Label", y = "GINI Index") +
    scale_fill_gradient(low = "#D01027", high = "#D0102725", guide = "colorbar") +
    scale_y_continuous(expand = c(0, 0)) + 
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, color = "black"), 
      axis.text.y = element_text(color = "black"), 
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "none",
      
      
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
    )
  
  # 4. 保存图表到文件
  ggsave(output_file, p, width = plot_width, height = plot_height)
  
  # 5. 返回图表对象
  return(p)
}