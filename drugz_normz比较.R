# 1. 加载所需的库
library(ggplot2)
library(ggrepel)
library(dplyr)
library(readr)

# 2. 读取您的数据文件
file_path <- "merged_normZ.csv"
gene_data <- read_csv(file_path)

# 3. 数据预处理
processed_data <- gene_data %>%
  rename(
    normZ_Control = normZ_C,
    normZ_Treatment = normZ_T,
    Gene = GENE
  )

# 定义对角线分割的阈值
# 这个值决定了点需要离 y=x 对角线多远才被认为是显著的
diagonal_threshold <- 1.0

# 创建 'diff' 和 'significance' 列
processed_data <- processed_data %>%
  mutate(
    diff = normZ_Treatment - normZ_Control,
    significance = case_when(
      diff > diagonal_threshold   ~ "Treatment",
      diff < -diagonal_threshold  ~ "Control",   
      TRUE                        ~ "Not Significant"
    ),
    # 将其转换为因子类型，并设定顺序，以便图例正确显示
    significance = factor(significance, levels = c("Treatment", "Control", "Not Significant"))
  )

# ===================================================================
# 标注逻辑: "Treatment" 和 "Control" 分类各取5个
# ===================================================================
# 从 "Treatment" 分类中选取差值(diff)最大的5个基因
treatment_labels <- processed_data %>%
  filter(significance == "Treatment") %>%
  arrange(desc(diff)) %>%
  head(5) %>%
  pull(Gene)

# 从 "Control" 分类中选取差值(diff)最小的5个基因
control_labels <- processed_data %>%
  filter(significance == "Control") %>%
  arrange(diff) %>%
  head(5) %>%
  pull(Gene)

# 将两组基因合并为最终的标注列表
genes_to_label <- c(as.character(treatment_labels), as.character(control_labels))

# 在数据中创建 label 列
processed_data <- processed_data %>%
  mutate(
    label = ifelse(Gene %in% genes_to_label, as.character(Gene), "")
  )
# ===================================================================

# 4. 使用ggplot2绘图
normz_plot_diagonal <- ggplot(processed_data, aes(x = normZ_Control, y = normZ_Treatment)) +
  # 绘制散点图，并根据 'significance' 列着色
  geom_point(aes(color = significance), alpha = 0.7, size = 2.5) +
  
  # 自定义颜色
  scale_color_manual(
    name = "Significance", # 图例标题
    values = c(
      "Treatment" = "#e41a1c",      # 红色
      "Control" = "#377eb8",        # 蓝色
      "Not Significant" = "grey70" # 灰色
    )
  ) +
  
  # 添加代表阈值的对角虚线
  # y = x + diagonal_threshold  和 y = x - diagonal_threshold
  geom_abline(intercept = diagonal_threshold, slope = 1, linetype = "dashed", color = "grey40") +
  geom_abline(intercept = -diagonal_threshold, slope = 1, linetype = "dashed", color = "grey40") +
  
  # 使用 ggrepel 添加基因标签，防止重叠
  geom_text_repel(
    aes(label = label),
    max.overlaps = Inf,
    box.padding = 0.5,
    segment.color = 'grey50',
    min.segment.length = 0
  ) +
  
  # 主题和标签设置
  labs(
    x = "normZ Score (Control)",
    y = "normZ Score (Treatment)",
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold")
  ) 


# 打印图形
print(normz_plot_diagonal)

# (可选) 保存图形到文件
ggsave("normz_scatter_plot_diagonal.png", plot = normz_plot_diagonal, width = 8, height = 8, dpi = 300)
