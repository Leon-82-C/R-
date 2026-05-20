library(ggplot2)
library(tidyr)
library(dplyr)
library(scales)

# 1. 读取数据
df <- read.csv("CRK25-181.count - 副本.csv")

# 2. 宽数据转长数据并自动识别样本
# 排除掉 sgRNA, Gene, Sequence 等非样本列，剩下的所有列都会被当做样本处理
df_long <- df %>%
  pivot_longer(
    cols = -any_of(c("sgRNA", "Gene", "Sequence")), # any_of 可以完美兼容有时没有 Sequence 列的情况
    names_to = "group", 
    values_to = "count"
  ) %>%
  mutate(log_count = log10(count + 1))  

# 3. 绘图
# 不再手动指定颜色，ggplot2 会自动根据 group 中的样本名称和数量匹配颜色
p1 <- ggplot(df_long, aes(x = log_count, color = group)) +
  geom_density(aes(y = after_stat(count / sum(count)))) +
  scale_y_continuous(labels = function(x) x * 100) +
  labs(x = "log10(Read Count)", y = "Density", color = "Sample") +
  theme_minimal() +
  theme(
    legend.position = "right",
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8), 
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

# 查看绘图
print(p1)

# 如果你需要自动保存图片，可以将下面这行取消注释：
ggsave("density.png", p1, width = 8, height = 5, dpi = 300)
ggsave("density.pdf", p1, width = 8, height = 5, dpi = 300)
