library(ggplot2)
library(reshape2)

# ==============================================================================
# 1. sgRNA匹配率图 (Mapped sgRNA Ratio)
# ==============================================================================
plot_mapped_sgRNA <- function(df, output_file = "mapped_sgRNA.png", width = 10, height = 6) {
  # 转换为长格式以便堆叠绘图
  df_melted <- melt(df, id.vars = "Sample", variable.name = "Type", value.name = "Count")
  
  # 【核心修改点：将 Type 设为 factor，并指定层级】
  # ggplot2 会按照 levels 的顺序从底向上堆叠。Mapped 排第一（最底层），Unmapped 排第二（最上层）
  df_melted$Type <- factor(df_melted$Type, levels = c("Mapped", "Unmapped"))
  
  # 计算百分比
  df_melted$Percentage <- NA
  for (s in unique(df_melted$Sample)) {
    total <- sum(df_melted$Count[df_melted$Sample == s])
    if (total > 0) {
      df_melted$Percentage[df_melted$Sample == s] <- df_melted$Count[df_melted$Sample == s] / total * 100
    } else {
      df_melted$Percentage[df_melted$Sample == s] <- 0
    }
  }
  
  # 【修改点：更换为 Tableau 经典的高级蓝红配色】
  colors <- c("Mapped" = "#7D8083", "Unmapped" = "#D01726")
  
  # 注意：由于外部已经将 Sample 设置为 factor 并固定了 levels，这里直接使用 x = Sample
  p <- ggplot(df_melted, aes(x = Sample, y = Count, fill = Type)) +
    geom_bar(stat = "identity", position = "stack", width = 0.6) +
    scale_fill_manual(values = colors, labels = c("Mapped" = "Mapped reads", "Unmapped" = "Unmapped reads")) +
    labs(title = "sgRNA Matching Rate", x = "Sample", y = "Read Count", fill = "") +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold", color = "#333333"),
      axis.text.x = element_text(angle = 45, hjust = 1, color = "#555555"),
      axis.text.y = element_text(color = "#555555"),
      legend.position = "top"
    ) +
    geom_text(aes(label = paste0(round(Percentage, 1), "%")),
              position = position_stack(vjust = 0.5),
              size = 3, color = "white", fontface = "bold")
  
  ggsave(output_file, p, width = width, height = height, dpi = 300, units = "in")
  return(p)
}
# ==============================================================================
# 2. Gini系数图 (Gini Coefficient)
# ==============================================================================
plot_gini_ratio <- function(df, output_file = "gini_ratio.png", width = 8, height = 6) {
  p <- ggplot(df, aes(x = Sample, y = Gini, fill = Gini)) +
    geom_bar(stat = "identity", width = 0.6) +
    # 【修改点：改为浅蓝到深蓝的渐变，显得更专业客观】
    scale_fill_gradient(low = "#5B73C4", high = "#8FC676", guide = "none") +
    labs(title = "Gini Coefficient", x = "Sample", y = "Gini Index") +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold", color = "#333333"),
      axis.text.x = element_text(angle = 45, hjust = 1, color = "#555555"),
      axis.text.y = element_text(color = "#555555")
    ) +
    geom_text(aes(label = sprintf("%.3f", Gini)),
              vjust = -0.5, size = 3, color = "#333333", fontface = "bold") +
    ylim(0, max(df$Gini, na.rm = TRUE) * 1.15)
  
  ggsave(output_file, p, width = width, height = height, dpi = 300, units = "in")
  return(p)
}

# ==============================================================================
# 3. sgRNA丢失比例图 (Missed sgRNA Ratio)
# ==============================================================================
plot_missed_sgRNA <- function(df, output_file = "missed_sgRNA.png", width = 8, height = 6) {
  p <- ggplot(df, aes(x = Sample, y = Missed, fill = Missed)) +
    geom_bar(stat = "identity", width = 0.6) +
    # 【修改点：改为香槟橙到深暗红的渐变，作为警告色更优雅】
    scale_fill_gradient(low = "#5B73C4", high = "#8FC676", guide = "none") +
    labs(title = "sgRNA Dropout Rate (log10)", x = "Sample", y = "log10(Count of sgRNA with 0 reads)") +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold", color = "#333333"),
      axis.text.x = element_text(angle = 45, hjust = 1, color = "#555555"),
      axis.text.y = element_text(color = "#555555")
    ) +
    geom_text(aes(label = sprintf("%.2f", Missed)),
              vjust = -0.5, size = 3, color = "#333333", fontface = "bold") +
    ylim(0, max(df$Missed, na.rm = TRUE) * 1.15)
  
  ggsave(output_file, p, width = width, height = height, dpi = 300, units = "in")
  return(p)
}

# ==============================================================================
# 综合入口函数
# ==============================================================================
plot_all_sample_info_from_table <- function(countsummary_file, output_dir = ".") {
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # 自动读取csv，兼容以 tab 或 comma 分隔的格式
  summary_data <- read.csv(countsummary_file, stringsAsFactors = FALSE)
  if (ncol(summary_data) <= 1) {
    summary_data <- read.table(countsummary_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  }
  
  # 提取表格从上到下的原始样本顺序，并将 Sample 列设定为 Factor，以此锁死画图顺序
  original_sample_order <- summary_data$Label
  
  # 1. 准备匹配率数据
  mapped_df <- data.frame(
    Sample = factor(summary_data$Label, levels = original_sample_order),
    Mapped = summary_data$Mapped,
    Unmapped = summary_data$Reads - summary_data$Mapped
  )
  
  # 2. 准备 Gini 系数数据
  gini_df <- data.frame(
    Sample = factor(summary_data$Label, levels = original_sample_order),
    Gini = summary_data$GiniIndex
  )
  
  # 3. 准备 sgRNA 丢失比例数据
  missed_counts <- summary_data$Zerocounts
  log10_missed <- ifelse(missed_counts > 0, log10(missed_counts), 0)
  
  missed_df <- data.frame(
    Sample = factor(summary_data$Label, levels = original_sample_order),
    Missed = log10_missed
  )
  
  # 依次绘制并保存三张图
  cat("Plotting sgRNA matching rate...\n")
  plot_mapped_sgRNA(mapped_df, output_file = file.path(output_dir, "mapped_sgRNA.png"))
  
  cat("Plotting Gini coefficient...\n")
  plot_gini_ratio(gini_df, output_file = file.path(output_dir, "gini_ratio.png"))
  
  cat("Plotting sgRNA dropout rate...\n")
  plot_missed_sgRNA(missed_df, output_file = file.path(output_dir, "missed_sgRNA.png"))
  
  cat("All plots generated successfully in: ", output_dir, "\n")
}