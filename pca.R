library(dplyr)
library(ggplot2)

# ==========================================
# 1. 配置输入与输出路径
# ==========================================
input_file <- "CRK26-055-1.count.csv"  # 替换为你的目标文件名
output_image <- "pca.png"

# ==========================================
# 2. 读取数据与自动列识别
# ==========================================
df <- read.csv(input_file)

# 【核心改造】自动识别所有数值型列（自动排除文本类型的 sgRNA ID 或 Gene 名）
# 同时过滤掉在所有样本中 Count 全为 0 的行
count_data <- df %>% 
  dplyr::select(where(is.numeric)) %>% 
  filter(rowSums(.) > 0)

# 如果你的表格中包含类似“基因长度”等不需要计算 PCA 的非样本数值列，
# 可以取消注释下面这行代码，在里面填入要排除的列名：
# count_data <- count_data %>% dplyr::select(-c(Gene_Length, GC_content))

# ==========================================
# 3. PCA 计算
# ==========================================
log_counts <- log10(count_data + 1)
t_data <- t(log_counts)

# 找出方差不为 0 的列并过滤
non_zero_var_cols <- apply(t_data, 2, var) != 0
t_data_filtered <- t_data[, non_zero_var_cols]

# 执行 PCA
pca_result <- prcomp(t_data_filtered, scale. = TRUE)

# ==========================================
# 4. 构建绘图数据框与自动分组提取
# ==========================================
pca_df <- data.frame(
  PC1 = pca_result$x[, 1],
  PC2 = pca_result$x[, 2],
  Sample = rownames(t_data)
)

# 【进阶自动化】从样本名中自动提取分组（例如从 "IC20.ctrl1" 中提取出 "IC20.ctrl"）
# 去掉末尾的数字和可能存在的点/下划线，用于后续按组别上色（可选）
pca_df$Group <- gsub("[._]?\\d+$", "", pca_df$Sample)

# ==========================================
# 5. 动态可视化与保存
# ==========================================
# 【核心改造】根据自动识别出的样本数量，动态生成对应的调色盘，避免颜色不够报错
sample_count <- length(unique(pca_df$Sample))
base_colors <- c("#E69F00", "#56B4E9", "#D01027", "#011999", "#DAD895", "#FF68DD")
my_colors <- colorRampPalette(base_colors)(sample_count)

p2 <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Sample)) +
  geom_point(size = 5) +
  # 如果你想让同一组的样本显示相同颜色，可以把上面 aes 里的 color = Sample 改为 color = Group
  geom_text(aes(label = Sample), hjust = 0.5, vjust = -1, show.legend = FALSE) +
  labs(
    x = paste0('PC1'),
    y = paste0('PC2'),
    title = "PCA Analysis"
  ) +
  theme_bw() +
  scale_color_manual(values = my_colors) +  # 应用动态调色盘
  theme(
    plot.title = element_text(hjust = 0.5),
    panel.grid.minor = element_blank()
  )

# 打印查看图形
print(p2)

# 保存图片
ggsave(output_image, p2, width = 7, height = 6, dpi = 300)