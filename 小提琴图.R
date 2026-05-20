# 步骤 1: 加载所需的包
# 如果是第一次使用，请取消下面两行的注释并运行来安装它们
# install.packages("tidyr")
# install.packages("ggplot2")

library(tidyr)
library(ggplot2)

# 步骤 2: 读取您的数据文件
# 请确保 "CRK25-139-2.count.csv" 文件与您的R脚本在同一个工作目录下
df <- read.csv("CRK25-139-2.count.csv")

# 步骤 3: 整理数据格式 (从宽格式转换为长格式)
# 这是使用 ggplot2 绘图的标准步骤
# 我们将所有样本列 (Ctrl1, FS2-1等) 转换为两列："Sample" 和 "Count"
sample_columns <- grep("Ctrl|FS2", colnames(df), value = TRUE)
df_long <- pivot_longer(df, 
                        cols = all_of(sample_columns), 
                        names_to = "Sample", 
                        values_to = "Count")

# 步骤 4: 对计数值进行 Log2 转换
# 加 1 是为了避免对0取对数。这是处理此类数据的标准方法，以便更好地可视化。
df_long$log2_Count <- log2(df_long$Count + 1)

# 步骤 5: 使用 ggplot2 绘制小提琴图
ggplot(df_long, aes(x = Sample, y = log2_Count, fill = Sample)) +
  geom_violin(trim = FALSE) +  # trim = FALSE 保留小提琴的完整尾部
  
  # 在小提琴内部添加一个箱线图，以显示更多统计细节
  geom_boxplot(width = 0.1, fill = "white") +
  
  # 设置标题和坐标轴标签
  labs(title = "Distribution of sgRNA Counts per Sample",
       x = "Sample",
       y = "log2(sgRNA Counts)") +
  
  # 应用一个简洁的主题
  theme_classic() +
  
  # 美化细节：旋转X轴标签以防重叠，并调整标题位置
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.title = element_text(hjust = 0.5),
        legend.position = "none") # 隐藏图例，因为X轴已经提供了样本信息


ggsave("sgrna_violin_distribution.png", width = 10, height = 6)
