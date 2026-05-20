#' @title 绘制Reads映射比例图
#' @description 根据MAGEcK的countsummary文件，为每个样本生成一个堆叠条形图，
#'              显示已映射和未映射Reads的比例。
#' @param input_file chr. `countsummary.csv` 文件的完整路径。
#' @param output_file chr. 输出PNG图片的完整路径和文件名。
#' @param plot_width num. 输出图片的宽度（单位：英寸）。
#' @param plot_height num. 输出图片的高度（单位：英寸）。
#' @return 返回一个 ggplot 对象。
#' @export
plot_mapping_ratio <- function(input_file, output_file, plot_width = 5, plot_height = 4) {
  
  library(dplyr)
  library(tidyr)
  library(reshape2)
  library(ggplot2)
  library(scales)
  
  df <- read.csv(input_file)
  df$unMapped <- df$Reads - df$Mapped
  
  # 准备用于绘图的数据
  df_plot_data <- df %>%
    select(Label, Mapped, unMapped) %>%
    melt(id.vars = "Label",
         measure.vars = c("unMapped", "Mapped"),
         variable.name = "ReadType",
         value.name = "Count")
  
  df_plot_data$ReadType <- factor(df_plot_data$ReadType, levels = c("unMapped", "Mapped"))
  
  # 准备用于在图上显示百分比标签的数据
  df_labels_pos <- df %>%
    select(Label, Reads, Mapped, unMapped) %>%
    mutate(prop_Mapped = Mapped / Reads,
           prop_unMapped = unMapped / Reads) %>%
    melt(id.vars = c("Label", "Reads"),
         measure.vars = c("unMapped", "Mapped"),
         variable.name = "ReadType",
         value.name = "Count") %>%
    mutate(Proportion = Count / Reads) %>%
    arrange(Label, ReadType) %>%
    group_by(Label) %>%
    mutate(y_pos = cumsum(Count) - (0.5 * Count)) %>%
    ungroup()
  
  df_labels_pos$y_pos  <-  df_labels_pos$Reads - df_labels_pos$y_pos
  
  # 2. 创建ggplot图表
  p <- ggplot(df_plot_data, aes(x = Label, y = Count, fill = ReadType)) +
    geom_bar(stat = "identity", position = "stack", width = 0.7) +
    labs(title = "Mapping Ratio", x = "Sample", y = "Reads") +
    scale_fill_manual(
      values = c("Mapped" = "#D01027", "unMapped" = "#666666"),
      name = "Reads Type",
      labels = c("Mapped" = "Mapped Reads", "unMapped" = "unMapped Reads")
    ) +
    geom_text(
      data = df_labels_pos,
      aes(y = y_pos, label = scales::percent(Proportion, accuracy = 0.1)),
      color = "white",
      size = 2.5
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, color = "black"), 
      axis.text.y = element_text(color = "black"), 
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.title = element_text(face = "bold"),
      legend.text = element_text(size = 10),
      
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      plot.margin = unit(c(0, 0, 0, 0), "pt"),
      panel.grid.major.y = element_line(color = "white"), 
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
    )+
    scale_y_continuous(expand = c(0, 0)) +  
    coord_cartesian(ylim = c(0, max(df$Reads)))  

  
  # 3. 保存图表到文件
  ggsave(output_file, p, width = plot_width, height = plot_height)
  
  # 4. 返回图表对象
  return(p)
}