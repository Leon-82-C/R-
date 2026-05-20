# 如果您尚未安装ggplot2，请取消以下行的注释并运行
# install.packages("ggplot2")

library(ggplot2)

# 读取数据
sr1 <- read.table('FS1.sgrna_summary.txt', header = TRUE)
sr2 <- read.table('FS2.sgrna_summary.txt', header = TRUE)
sr3 <- read.table('FS3.sgrna_summary.txt', header = TRUE)
sr4 <- read.table('FS4.sgrna_summary.txt', header = TRUE)


# 定义颜色 (来自您的原始代码)
# 注意：如果高亮基因的总数超过10个，您可能需要向这个列表添加更多颜色
my_colors <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00",
               "#FFFF33", "#A65628", "#F781BF", "#999999", "#1B9E77",
               "#6A3D9A", "#FB9A99", "#A6CEE3") 

# 需要额外强制标注的基因
force_highlight_genes <- c('ANXA1', 'ANXA2', 'ANXA8')


# --- 为 sr1 绘图 ---

sr1$treatment_count <- as.numeric(as.character(sr1$treatment_count))
threshold1 <- 7511.1

p1 <- ggplot(sr1, aes(x = log2(treatment_count), y = LFC)) +
  geom_point(color = "black", alpha = 0.6, size = 1) +
  # --- 修改此处的筛选逻辑 ---
  # 现在标注的基因包括：(满足阈值条件的) 或 (属于强制标注列表的)
  geom_point(data = subset(sr1, (treatment_count >= threshold1) | (Gene %in% force_highlight_genes)),
             aes(color = Gene),
             size = 3,
             alpha = 0.8) +
  # --- 逻辑修改结束 ---
  labs(title = "FS1") +
  scale_color_manual(values = my_colors) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    legend.background = element_rect(fill = "transparent"),
    panel.border = element_rect(color = "black", fill = NA)
  )
print(p1)
ggsave('FS1.png', width = 25, height = 20, units = "cm", plot = p1)


# --- 为 sr2 绘图 ---

sr2$treatment_count <- as.numeric(as.character(sr2$treatment_count))
threshold2 <- 5828.2

p2 <- ggplot(sr2, aes(x = log2(treatment_count), y = LFC)) +
  geom_point(color = "black", alpha = 0.6, size = 1) +
  geom_point(data = subset(sr2, (treatment_count >= threshold2) | (Gene %in% force_highlight_genes)),
             aes(color = Gene),
             size = 3,
             alpha = 0.8) +
  labs(title = "FS2") +
  scale_color_manual(values = my_colors) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    legend.background = element_rect(fill = "transparent"),
    panel.border = element_rect(color = "black", fill = NA)
  )
print(p2)
ggsave('FS2.png', width = 25, height = 20, units = "cm", plot = p2)


# --- 为 sr3 绘图 ---

sr3$treatment_count <- as.numeric(as.character(sr3$treatment_count))
threshold3 <- 8535.3

p3 <- ggplot(sr3, aes(x = log2(treatment_count), y = LFC)) +
  geom_point(color = "black", alpha = 0.6, size = 1) +
  geom_point(data = subset(sr3, (treatment_count >= threshold3) | (Gene %in% force_highlight_genes)),
             aes(color = Gene),
             size = 3,
             alpha = 0.8) +
  labs(title = "FS3") +
  scale_color_manual(values = my_colors) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    legend.background = element_rect(fill = "transparent"),
    panel.border = element_rect(color = "black", fill = NA)
  )
print(p3)
ggsave('FS3.png', width = 25, height = 20, units = "cm", plot = p3)


# --- 为 sr4 绘图 ---

sr4$treatment_count <- as.numeric(as.character(sr4$treatment_count))
threshold4 <- 13766.0

p4 <- ggplot(sr4, aes(x = log2(treatment_count), y = LFC)) +
  geom_point(color = "black", alpha = 0.6, size = 1) +
  geom_point(data = subset(sr4, (treatment_count >= threshold4) | (Gene %in% force_highlight_genes)),
             aes(color = Gene),
             size = 3,
             alpha = 0.8) +
  labs(title = "FS4") +
  scale_color_manual(values = my_colors) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    legend.background = element_rect(fill = "transparent"),
    panel.border = element_rect(color = "black", fill = NA)
  )
print(p4)
ggsave('FS4.png', width = 25, height = 20, units = "cm", plot = p4)
