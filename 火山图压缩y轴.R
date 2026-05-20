# 加载必要的包
library(ggplot2)
library(scales) # 我们需要这个包来创建自定义变换

# --- 定义我们的自定义变换 ---

# 设定参数
breakpoint <- 2  # 我们要在 y=2 的地方“断开”
compression_factor <- 0.2 # 将 0-2 区间的长度压缩为原来的 1/4

# 1. 正向变换函数 (将原始y值转换为绘图y值)
squish_trans_forward <- function(y) {
  # 对一个向量y中的每个元素进行判断和变换
  ifelse(y < breakpoint, 
         y * compression_factor,  # 如果y小于2，就将其乘以压缩因子
         (y - breakpoint) + (breakpoint * compression_factor)) # 如果y大于等于2，则将其平移
}

# 2. 逆向变换函数 (将绘图y值转回为原始y值，用于生成刻度)
squish_trans_inverse <- function(y) {
  # 对一个向量y中的每个元素进行判断和变换
  ifelse(y < (breakpoint * compression_factor), 
         y / compression_factor, # 如果变换后的y在压缩区域，就除以压缩因子还原
         (y - (breakpoint * compression_factor)) + breakpoint) # 否则，进行反向平移还原
}

# 3. 使用scales::trans_new()创建变换对象
squish_trans <- trans_new(
  name = "squish",
  transform = squish_trans_forward,
  inverse = squish_trans_inverse
)

p1_compressed <- p1 + 
  coord_trans(y = squish_trans, 
              ylim = c(0, 3), # 这里的ylim是作用于变换前的原始数据
              xlim = c(-25, 25)) +
  # 为了让刻度更清晰，最好手动指定一下
  scale_y_continuous(breaks = c(0, 1, 2, 3, 4, 5, 6)) 
ggsave('VolcanoView_RRA.png', p1_compressed)

highlight_data <- gdata %>% 
  filter(id == 'TFAP4')

# 3. 在原图上添加新的、更大的点图层
p_final <- p1_compressed + 
  geom_point(data = highlight_data, 
             aes(x = logFC, y = LogFDR,label = "Symbol"), 
             size = 2,       # 将标注点的尺寸调大
             color = "purple")  # 你可以设置为任何你想要的颜色

# 显示最终的图
print(p_final)
ggsave('VolcanoView_TFAP4.png', p_final)
