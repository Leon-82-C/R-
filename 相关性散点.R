# 加载所需的R包
library(ggplot2)
library(dplyr)
library(stringr)

# --- 1. 设置文件路径 ---
# 您可以直接将文件名放在这里
file_to_process <- "CRK25-139-2.count.csv"

# --- 2. 读取数据 ---
message(paste("正在处理文件:", file_to_process))
data <- read.csv(file_to_process, check.names = FALSE) # check.names=FALSE 防止列名中的'-'被转换

# --- 3. 动态识别并处理复制样本 (核心改造部分) ---

# 识别身份信息列、对照组列和实验组列
id_cols <- c("sgRNA", "Gene", "Sequence")
control_cols <- str_subset(colnames(data), "^Ctrl")
treatment_cols <- setdiff(colnames(data), c(id_cols, control_cols))

message(paste("识别到的对照组列:", paste(control_cols, collapse=", ")))
message(paste("识别到的实验组列:", paste(treatment_cols, collapse=", ")))

# 计算对照组和实验组的行均值
data_processed <- data %>%
  mutate(
    # rowMeans 计算每一行的均值, na.rm = TRUE 忽略缺失值
    Ctrl_mean = rowMeans(select(., all_of(control_cols)), na.rm = TRUE),
    Treatment_mean = rowMeans(select(., all_of(treatment_cols)), na.rm = TRUE)
  )

# --- 4. 数据转换和美化 ---

# 进行log2(x+1)转换，并定义基因类型用于着色
data_final <- data_processed %>%
  mutate(
    Ctrl_log2 = log2(Ctrl_mean + 1),
    Treatment_log2 = log2(Treatment_mean + 1),
    GeneType = ifelse(grepl("NonTargeting", Gene, ignore.case = TRUE), "Nontargeting", "Other Genes"),
    # 将Nontargeting设置为第一层级，确保它在图例中排在前面
    GeneType = factor(GeneType, levels = c("Nontargeting", "Other Genes")) 
  )

# 为了让坐标轴对称，计算统一的最大值
max_limit <- max(c(data_final$Ctrl_log2, data_final$Treatment_log2), na.rm = TRUE)

# --- 5. 绘图 ---

p <- ggplot(data_final, aes(x = Ctrl_log2, y = Treatment_log2)) +
  # 核心散点图层，并根据基因类型着色
  geom_point(aes(color = GeneType), alpha = 0.6, size = 1.5) +
  
  # 添加一条 y=x 的虚线作为参考
  geom_abline(slope = 1, intercept = 0, color = "black", linetype = "dashed") +
  
  # 自定义颜色
  scale_color_manual(
    name = "Gene Type",
    values = c("Nontargeting" = "#E69F00", "Other Genes" = "#56B4E9") # 使用对色盲友好的颜色
  ) +
  
  # 统一并美化坐标轴
  scale_x_continuous(
    name = "Log2 (Mean Control Reads + 1)",
    limits = c(0, max_limit),
    expand = c(0.01, 0) # 让数据点不要紧贴坐标轴
  ) +
  scale_y_continuous(
    name = "Log2 (Mean Treatment Reads + 1)",
    limits = c(0, max_limit),
    expand = c(0.01, 0)
  ) +
  
  # 设置方形坐标轴，使y=x参考线为标准的45度角
  coord_fixed(ratio = 1) +
  
  # 设置主题和标题
  labs(
    title = "Scatter Plot of sgRNA Read Counts",
    subtitle = paste("Comparison between mean of Control and Treatment samples")
  ) +
  theme_bw() + # 使用更简洁的主题
  theme(
    legend.position = "top", # 将图例放在顶部
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5)
  )

# --- 6. 保存图像 ---
output_filename <- str_replace(file_to_process, ".csv", "_scatterplot.png")
ggsave(output_filename, plot = p, width = 7, height = 7, dpi = 300)

message(paste("处理完成！图像已保存为:", output_filename))