# 1. 加载所需的R包
library(ggplot2)
library(ggrepel)
library(dplyr)

# 2. 载入读取函数
ReadRRA2 <- function(gene_summary, score = c("lfc", "rra")[1]) {
  if (is.null(dim(gene_summary))) {
    gene_summary = read.table(file = gene_summary, sep = "\t",
                              header = TRUE, quote = "", comment.char = "", check.names = FALSE,
                              stringsAsFactors = FALSE)
  }
  if (all(c("id", "Score", "p-value") %in% colnames(gene_summary))) {
    dd = as.data.frame(gene_summary[, c("id", "Score", "p-value")],
                       stringsAsFactors = FALSE)
    dd$id = as.character(dd$id)
    return(dd)
  }
  gene_summary = gene_summary[, c(1, 3, 9, 8, 14, 4, 10)]
  colnames(gene_summary) = c("id", "negscore", "poscore", "neglfc",
                             "poslfc", "negfdr", "posfdr")
  dd = gene_summary
  if ("lfc" %in% tolower(score)) {
    dd$LFC = dd$poslfc
    dd$FDR = dd$posfdr
    dd$LFC[abs(dd$neglfc) > dd$poslfc] = dd$neglfc[abs(dd$neglfc) > dd$poslfc]
    dd$FDR[abs(dd$neglfc) > dd$poslfc] = dd$negfdr[abs(dd$neglfc) > dd$poslfc]
    dd = dd[, c("id", "LFC", "FDR", "negscore", "poscore")]
  } else if ("rra" %in% tolower(score)) {
    idx_neg = dd$negscore < dd$poscore
    dd$LFC = apply(-log10(dd[, 2:3]), 1, max)
    dd$LFC[idx_neg] = -dd$LFC[idx_neg]
    dd$FDR = dd$posfdr
    dd$FDR[idx_neg] = dd$negfdr[idx_neg]
    dd = dd[, c("id", "LFC", "FDR", "negscore", "poscore")]
  }
  colnames(dd) = c("id", "logFC", "FDR", "negscore", "poscore")
  dd$id = as.character(dd$id)
  return(dd)
}

# 3. 读取数据并预处理
df <- ReadRRA2("CRK25-025.gene_summary.txt", score = "lfc")

# 过滤掉以 "NonTargeting" 开头的基因
df <- df %>% filter(!grepl("^NonTargeting", id, ignore.case = TRUE))

lfc_threshold <- 2      # LogFC 阈值为 2 
fdr_threshold <- 0.05   # FDR 阈值为 0.05 

# 防止 FDR 为 0 导致取对数为Inf
df$FDR[df$FDR == 0] <- 1e-10 
df$logFDR <- -log10(df$FDR)

# 分组
df <- df %>%
  mutate(
    Group = case_when(
      logFC > lfc_threshold & FDR < fdr_threshold ~ "Enriched",
      logFC < -lfc_threshold & FDR < fdr_threshold ~ "Depleted",
      TRUE ~ "Not Significant"
    )
  )

# 4. 提取需要打标签的基因
# 正负各取 top 5
top_pos <- df %>% filter(Group == "Enriched") %>% slice_min(order_by = FDR, n = 5)
top_neg <- df %>% filter(Group == "Depleted") %>% slice_min(order_by = FDR, n = 5)
# 强制提取 IFNA13
target_gene <- df %>% filter(id == "IFNA13")

# 合并所有需要标注的基因并去重
labeled_genes_list <- bind_rows(top_pos, top_neg, target_gene) %>% distinct(id, .keep_all = TRUE)

# 5. 设置点的大小、字体大小和粗细
df <- df %>%
  mutate(
    is_labeled = id %in% labeled_genes_list$id,
    is_ifna13 = id == "IFNA13",
    # 动态分配点的大小
    point_size = case_when(
      is_ifna13 ~ 5,
      is_labeled ~ 3,
      TRUE ~ 1.5
    )
  )

# 专门生成用于文本标签的数据框，并设置字体样式
labeled_df <- df %>% filter(is_labeled) %>%
  mutate(
    # 字体大小：IFNA13加大(7)，普通标注加大(4.5)
    label_size = case_when(
      is_ifna13 ~ 7,
      TRUE ~ 4.5
    ),
    label_face = case_when(
      is_ifna13 ~ "bold",
      TRUE ~ "plain"
    )
  )

# 按照点的大小进行排序，确保大点画在最上方
df <- df %>% arrange(point_size)

# 6. 绘制火山图
p <- ggplot(df, aes(x = logFC, y = logFDR, color = Group)) +
  geom_point(aes(size = point_size), alpha = 0.8) +
  scale_size_identity() +
  
  scale_color_manual(values = c("Depleted" = "#2f5688", 
                                "Not Significant" = "#d3d3d3", 
                                "Enriched" = "#cc0000")) +
  
  # 参考线
  geom_vline(xintercept = c(-lfc_threshold, lfc_threshold), 
             linetype = "dashed", color = "gray30", alpha = 0.8) +
  geom_hline(yintercept = -log10(fdr_threshold), 
             linetype = "dashed", color = "gray30", alpha = 0.8) +
  
  # 添加文本标签
  geom_text_repel(data = labeled_df, 
                  aes(label = id, size = label_size, fontface = label_face),
                  box.padding = 0.8,
                  point.padding = 0.5,
                  segment.color = "grey50",
                  max.overlaps = Inf,
                  show.legend = FALSE) +
  
  # --- 新增：强制设置 Y 轴的显示范围为 0 到 4 ---
  coord_cartesian(ylim = c(0, 4)) +
  # ---------------------------------------------

# 主题和标签 (整体字号调大)
theme_classic(base_size = 15) +
  labs(
    x = bquote(~Log[2]~"Fold Change"),
    y = bquote(~-Log[10]~"(FDR)"),
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 18),   # 标题进一步放大
    axis.title = element_text(size = 16),                               # 坐标轴标题放大
    axis.text = element_text(size = 14, color = "black"),               # 坐标轴数字放大
    legend.position = "none", 
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1) 
  )

# 显示图表
print(p)

ggsave("VolcanoView.png", p, 
       units = "in", width =6, height =8)
