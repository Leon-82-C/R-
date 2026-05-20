setwd("E://work/CRISPR文库分析/MAGeCKFlute")
library(RColorBrewer)
library(MAGeCKFlute)
library(ggplot2)
library(dplyr)
library(reshape2)
library(pheatmap)
library(stringr) 
library(gridExtra)
library(cowplot)
library(grid)

# --- 2. 手动加载与准备数据 ---
gene_summary_file <- "CRK25-171-MLE.gene_summary.txt"
count_file <- "CRK25-171.count.csv"

# 步骤 2.1: 直接读取基因总结文件
mle_results <- read.delim(gene_summary_file, check.names = FALSE)

colnames(mle_results) <- gsub("\\|", ".", colnames(mle_results_raw))
message("已将所有列名中的'|'替换为'.'，以确保函数兼容性。")

# 步骤 2.2: 计算并合并平均丰度 (A值)
counts_df <- read.csv(count_file, check.names = FALSE)
sample_names <- c("P0", "DHL4_Ctrl", "DHL4_Tuc")
gene_mean_counts <- counts_df %>%
  mutate(sgRNA_avg_count = rowMeans(select(., all_of(sample_names)), na.rm = TRUE)) %>%
  group_by(Gene) %>%
  summarize(Mean = mean(sgRNA_avg_count, na.rm = TRUE))

mle_results <- left_join(mle_results_raw, gene_mean_counts, by = "Gene")
mle_results <- mle_results %>% rename(id = Gene)
message("数据已成功准备就绪。")


# ===================================================================
#                   PART I: 质量控制 (QC) 可视化
# ===================================================================
message("\nPART I: 正在生成QC图...")
# (QC部分代码无变化)
count_long <- reshape2::melt(counts_df, id.vars = c("sgRNA", "Gene"), variable.name = "Sample", value.name = "Count")
p_boxplot <- ggplot(count_long, aes(x = Sample, y = log2(Count + 1), fill = Sample)) +
  geom_boxplot() +
  labs(title = "Read Count Distribution per Sample")
ggsave("read_distribution_boxplot.png", plot = p_boxplot, width = 7, height = 5)

count_data <- read.csv("CRK24-059-MLE.count.csv", row.names = 1)
count_numeric <- count_data[, sapply(count_data, is.numeric)]
cor_matrix <- cor(count_numeric, method = "pearson")



palette <- colorRampPalette(c("#ffdec4", "#d01027"))(10)

color_palette <- palette

# 颜色断点为 0, 0.1, 0.2, ..., 1.0
color_breaks <- seq(0, 1, by = 0.1)


ph_temp <- pheatmap(cor_matrix, silent = TRUE)


row_tree <- ph_temp$tree_row
row_order <- ph_temp$tree_row$order


matrix_cols_ordered <- cor_matrix[, row_order]

heatmap_obj <- pheatmap(matrix_cols_ordered,
                        color = color_palette,
                        breaks = color_breaks,
                        cluster_rows = row_tree,
                        cluster_cols = FALSE,
                        legend = FALSE,
                        silent = TRUE,
                        display_numbers = TRUE,
                        fontsize_number = 8)



legend_data <- data.frame(x = seq(0, 1, length.out = 100), y = 1)

# 创建图例
legend_plot <- ggplot(legend_data, aes(x = x, y = y, fill = x)) +
  geom_tile() +
  scale_fill_gradientn(
    colors = color_palette,
    limits = c(0, 1),
    breaks = seq(0, 1, 0.1),
    labels = sprintf("%.1f", seq(0, 1, 0.1)),
    name = "Value"
  ) +
  ggtitle("Heatmap") +
  theme(
    legend.position = 'top',
    legend.direction = "horizontal",
    legend.key.width = unit(1, "cm"),
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 9)
  ) +
  theme_void()

legend_grob <- cowplot::get_legend(legend_plot)

grid.newpage()
p1 <- grid.arrange(heatmap_obj$gtable, legend_grob, ncol = 2,
                   heights = c(100, 1), widths = c(10, 1))

ggsave('cor1.png', p1)



# ===================================================================
#           PART II: β-Score 可视化 (使用清理后的列名)
# ===================================================================
CtrlGene = "Non-Targeting Control"
mle_results <- mle_results %>%
  dplyr::filter(!startsWith(Gene, CtrlGene))

head(mle_results)
cutoff = c(-2,2)
mle_results$DHL4_Ctrl.LogFDR = -log10(mle_results$DHL4_Ctrl.fdr)
color_map <- c("topright" = "#D01027",  
               "topleft" = "#154f7f",    
               "none" = "#202020")      

p1 <- ScatterView(mle_results, x = "DHL4_Ctrl.beta", y = "DHL4_Ctrl.LogFDR", label = "Gene",
                  x_cut = cutoff, y_cut = 2, model = "volcano", top = 5, max.overlaps = 50,
                  xlab = "DHL4_Ctrl.beta", ylab = "-lg(P)", display_cut = TRUE) +
  scale_color_manual(values = color_map)
ggsave("DHL4_Ctrl_volcano_plot.png", plot = p1, width = 7, height = 6)

mle_results$DHL4_Ctrl.Rank = rank(mle_results$DHL4_Ctrl.beta)

p2 = ScatterView(mle_results, x="DHL4_Ctrl.Rank", y="DHL4_Ctrl.beta", label = "id", top=5, max.overlaps=500,
                 auto_cut_y = TRUE, ylab = "LFC", groups = c("top", "bottom"),  group_col = c("#D01027","#011999")) +
  theme(panel.grid = element_blank())

ggsave("DHL4_Ctrl_rank_plot.png", plot = p2, width = 7, height = 6)



mle_results <- mle_results %>%
  mutate(
    label_col = ifelse(DHL4_Ctrl.fdr < 0.1, id, "")
  )


p_ma_DHL4_Ctrl_labeled <- ggplot(mle_results, aes(x = log2(Mean + 1), y = DHL4_Ctrl.beta)) +
  # 绘制数据点，并根据显著性着色
  geom_point(aes(color = ifelse(DHL4_Ctrl.fdr < 0.1, "FDR < 0.1", "FDR >= 0.1")), alpha = 0.7) +
  scale_color_manual(name = "", values = c("FDR < 0.1" = "#D01027", "FDR >= 0.1" = "#202020")) +
  
  # 关键步骤：添加不重叠的基因标签
  geom_text_repel(
    aes(label = label_col), # 使用我们新创建的标签列
    size = 3,              # 标签字体大小
    max.overlaps = 15      # 增加标签重叠的容忍度，尽量显示更多标签
  ) +
  
  # 其他绘图元素
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(title = "MA Plot for DHL4_Ctrl Condition", x = "Log2(Mean Counts)", y = "Beta-Score") +
  theme_bw() + 
  theme(
    plot.title = element_text(hjust = 0.5, face="bold"), 
    legend.position = "top"
  )
ggsave("DHL4_Ctrl_ma_plot.png", plot = p_ma_DHL4_Ctrl_labeled, width = 8, height = 7)



# 3.1 密度图
beta_long_manual <- mle_results %>%
  select(id, `DHL4_Ctrl.beta`, `DHL4_Tuc.beta`) %>%
  tidyr::pivot_longer(
    cols = -id,
    names_to = "Condition",
    values_to = "Beta",
    names_pattern = "(.*).beta" # 从列名中提取出条件名
  )

# 2. 对Beta分数进行对称对数转换
beta_long_manual <- beta_long_manual %>%
  mutate(
    # 创建一个新的列，存储对称对数转换后的值
    # sign(Beta)保留正负号, log1p(abs(Beta))对绝对值进行log(x+1)转换
    Symlog_Beta = sign(Beta) * log(abs(Beta))
  )

# 3. 使用ggplot2绘制新的密度图
p_density_log <- ggplot(beta_long_manual, aes(x = Symlog_Beta, color = Condition, fill = Condition)) +
  geom_density(alpha = 0.4) + # 使用半透明填充
  labs(
    title = "Density of Symmetric Log-Transformed Beta-Scores", 
    x = "Symmetric -Log(Beta-Score)", # 更新X轴标签
    y = "Density"
  ) +
  geom_vline(xintercept = 0, linetype = "dashed") + # 在0点添加一条垂直虚线
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "top"
  )


ggsave("density_plot_log.png", plot = p_density_log, width = 7, height = 5)


# 3.2 条件对比散点图
scatter_data <- mle_results %>%
  mutate(
    label = ifelse(DHL4_Ctrl.fdr < 0.1 | DHL4_Tuc.fdr < 0.1, Gene, ""),
    significance = case_when(
      DHL4_Ctrl.fdr < 0.1 & DHL4_Tuc.fdr < 0.1 ~ "Significant in Both",
      DHL4_Ctrl.fdr < 0.1 ~ "Significant in DHL4_Ctrl",
      DHL4_Tuc.fdr < 0.1 ~ "Significant in DHL4_Tuc",
      TRUE ~ "Not Significant"
    )
  )

p_scatter <- ggplot(scatter_data, aes(x = DHL4_Ctrl.beta, y = DHL4_Tuc.beta)) +
  geom_point(aes(color = significance), alpha = 0.7) + # 根据显著性着色
  scale_color_manual(name = "Significance (FDR < 0.1)",
                     values = c("Significant in Both" = "#D01027", 
                                "Significant in DHL4_Ctrl" = "orange",
                                "Significant in DHL4_Tuc" = "purple",
                                "Not Significant" = "#202020")) +
  geom_text_repel(aes(label = label), size = 3, max.overlaps = 15) + # 添加不重叠的标签
  geom_abline(slope=1, intercept=0, linetype="dashed", color="black") +
  geom_hline(yintercept=0, linetype="dotted") +
  geom_vline(xintercept=0, linetype="dotted") +
  labs(title = "DHL4_Ctrl Beta-Score vs. DHL4_Tuc Beta-Score",
       subtitle = "Significant genes are labeled",
       x = "Beta-Score (DHL4_Ctrl)", y = "Beta-Score (DHL4_Tuc)") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, face="bold"),
        plot.subtitle = element_text(hjust = 0.5),
        legend.position = "bottom")

ggsave("scatter_plot_labeled.png", plot = p_scatter, width = 8, height = 7)


# ===================================================================
#                      Z-Score 热图分析 R 脚本
# ===================================================================



# 筛选出我们需要的列：基因ID和所有Z-Score列
zscore_data <- mle_results %>%
  select(id = id, ends_with(".z")) %>%
  # 移除行名中可能存在的NA或空值
  filter(!is.na(id) & id != "")

# 将数据转换为pheatmap需要的矩阵格式（行名为基因ID）
zscore_matrix <- as.matrix(zscore_data[,-1])
rownames(zscore_matrix) <- zscore_data$id

significant_genes_mask <- apply(zscore_matrix, 1, function(row) any(abs(row) > 2))
significant_matrix <- zscore_matrix[significant_genes_mask, ]

message(paste("找到", nrow(significant_matrix), "个在任一条件下 |Z-Score| > 2 的基因。"))

# 定义颜色方案：蓝色代表负Z值，白色代表0，红色代表正Z值
color_palette <- colorRampPalette(rev(brewer.pal(n = 11, name = "RdBu")))(100)

# 绘制热图
p_heatmap_all <- pheatmap(
  significant_matrix,
  main = "Heatmap of Genes with Significant Z-Scores (|Z| > 2)",
  color = color_palette,
  cluster_rows = TRUE,    # 对基因进行聚类
  cluster_cols = TRUE,    # 对条件进行聚类
  show_rownames = FALSE,  # 基因太多，不显示行名
  fontsize = 10
)

# 保存图像
ggsave("zscore_heatmap.png",  plot = p_heatmap_all, width = 8, height = 7)
print(p_heatmap_all)
dev.off()



# ===================================================================
#                   绘制指定基因列表的热图 (带标注)
# ===================================================================
#         >>>>>> 用户可在此处修改您感兴趣的基因列表 <<<<<<

genes_to_label <- c(
  "POLR2A", "MARCH5", "CDK1", "RPL11", "RPL23A",  # 示例：一些常见的必需基因
  "TP53", "VHL", "EGLN1"                          # 示例：一些其他感兴趣的基因
)


# 从总矩阵中提取这些特定基因的数据
# `intersect`确保我们只选取数据中实际存在的基因
genes_subset <- intersect(genes_to_label, rownames(zscore_matrix))
subset_matrix <- zscore_matrix[genes_subset, ]

message(paste("\n正在为指定的", nrow(subset_matrix), "个基因生成带标签的热图..."))

if(nrow(subset_matrix) > 0){
  # 绘制带标签的热图
  p_heatmap_labeled <- pheatmap(
    subset_matrix,
    main = "Heatmap of Specified Genes of Interest",
    color = color_palette,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    show_rownames = TRUE, # 显示基因名作为标签
    fontsize_row = 8      # 调整行标签字体大小
  )
  print(p_heatmap_labeled)
  dev.off()
} else {
  message("警告：您指定的基因在数据中均未找到，跳过带标签热图的绘制。")
}



# ===================================================================
#                      九宫格图 (Nine-Square Plot) 分析 R 脚本
# ===================================================================

# 定义显著性阈值
FDR_CUTOFF <- 0.1


initial_plot <- SquareView_label(
  df = mle_results,
  ctrlname = "DHL4_Ctrl.beta",  # 使用正确的参数名
  treatname = "DHL4_Tuc.beta", # 使用正确的参数名
  label = "Gene",           
  main = "DHL4_Ctrl vs. DHL4_Tuc Nine-Square Plot",
  x_cut = 0.25, 
  y_cut = 0.25,
  auto_cut = FALSE,
  top = 5
)

final_plot <- initial_plot + 
  labs(
    x = "Ctrl_Beta-Score (DHL4_Ctrl)", # 设置新的X轴标签
    y = "Treat_Beta-Score (DHL4_Tuc)"  # 设置新的Y轴标签
  )
# ===================================================================

ggsave("nine_square_plot.png", plot = final_plot, width = 8, height = 7, dpi = 300)


# ===================================================================
#      KEGG 与 GO 功能富集分析 R 脚本 (使用 MAGeCKFlute)
# ===================================================================

# --- 1. 安装和加载必要的R包 ---
# 确保 MAGeCKFlute, dplyr, และ org.Hs.eg.db 已安装
# org.Hs.eg.db 是人类基因注释数据库，对于ID转换至关重要
packages_to_install <- c("MAGeCKFlute", "dplyr", "ggplot2")
for(pkg in packages_to_install){
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if(pkg == "MAGeCKFlute"){
      if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
      BiocManager::install("MAGeCKFlute")
    } else {
      install.packages(pkg)
    }
  }
}

# 单独安装物种注释包
if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)){
  BiocManager::install("org.Hs.eg.db")
}


# 加载 R 包
library(MAGeCKFlute)
library(dplyr)
library(ggplot2)

message("所有需要的R包已成功加载!")


# --- 2. 加载与准备数据 ---
gene_summary_file <- "CRK24-059-MLE.gene_summary.txt"

# 直接读取基因总结文件，并清理列名
mle_results_raw <- read.delim(gene_summary_file, check.names = FALSE)
colnames(mle_results_raw) <- gsub("\\|", ".", colnames(mle_results_raw))
mle_results <- mle_results_raw %>% rename(id = Gene)

message("数据已成功加载并准备就绪。")


# ===================================================================
#           PART I: 准备用于富集分析的基因列表
# ===================================================================

# ------> 用户可在此处修改您想分析的条件 <------
condition_to_analyze <- "DHL4_Ctrl" # 您可以将其修改为 "DHL4_Tuc"

# ----------------------------------------------

message(paste("\n正在为条件:", condition_to_analyze, "准备富集分析数据..."))

# 1. 筛选出对应条件的beta分数和基因ID
beta_col_name <- paste0(condition_to_analyze, ".beta")
gene_data <- mle_results %>%
  select(id, Beta = all_of(beta_col_name)) %>%
  filter(!is.na(Beta)) %>%
  distinct(id, .keep_all = TRUE) # 确保基因ID唯一

keytype = "symbol"
gene_data$EntrezID = TransGeneID(gene_data$id, keytype, "Entrez", organism = "hsa")
# 3. 创建一个排序的基因列表 (GSEA的输入)
# 向量的值是beta分数，向量的名字是Entrez ID
gene_list <- gene_data$Beta
names(gene_list) <- gene_data$id
# 移除没有成功转换的NA值，并按beta分数降序排列
gene_list <- gene_list[!is.na(names(gene_list))]
gene_list <- sort(gene_list, decreasing = TRUE)




# ===================================================================
#           PART II: 运行 GO 和 KEGG 富集分析
# ===================================================================
# 我们将使用GSEA方法，因为它能利用所有基因的排序信息

# 4. 运行 GO 富集分析 (以 Biological Process 为例)
# gmt.file 可以是 "GO_BP", "GO_CC", "GO_MF"
organism = "hsa"
# GOBP
enrichRes = EnrichAnalyzer(gene_list, organism = organism, method = "GSEA", type = "GOBP")
gobpRes = enrichRes@result
write.csv(gobpRes, "GO_bp.csv",row.names = FALSE)

# GOCC
enrichRes = EnrichAnalyzer(gene_list, organism = organism, method = "GSEA", type = "GOCC")
goccRes = enrichRes@result
write.csv(goccRes,"GO_cc.csv", row.names = FALSE)

# GOMF
enrichRes = EnrichAnalyzer(gene_list, organism = organism, method = "GSEA", type = "GOMF")
gomfRes = enrichRes@result
write.csv(gomfRes,"GO_mf.csv", row.names = FALSE)

GOview(gobpRes[which(gobpRes$Count!=0),], goccRes[which(goccRes$Count!=0),], gomfRes[which(gomfRes$Count!=0),], 'GO.png')

# 5. 运行 KEGG 富集分析

enrichRes = EnrichAnalyzer(gene_list, organism = organism, method = "GSEA", type = "KEGG")

for(i in 1:10){
  p5<-gseaplot(enrichRes, geneSetID = i, title = enrichRes$Description[i])
  ggsave((paste0(enrichRes$ID[i], ".png")), p5, 
         units = "in", width = 12, height = 8)
}

keggRes = enrichRes@result

write.csv(keggRes, "KEGG.csv", row.names = FALSE)

KEGGview(keggRes, "KEGG.png")

# ===================================================================
#           PART III: 可视化富集分析结果
# ===================================================================
message("\n正在生成富集分析结果图...")

# 6. 可视化 GO 分析结果
# EnrichmentView可以绘制气泡图，展示富集最显著的通路
p_go <- EnrichmentView(go_gsea_results,
                       top = 15, # 显示排名前15的通路
                       main = paste("Top 15 GO BP in", condition_to_analyze))
ggsave("6_go_enrichment_plot.png", plot = p_go, width = 9, height = 7)
message("已生成GO富集分析图: 6_go_enrichment_plot.png")

# 7. 可视化 KEGG 分析结果
p_kegg <- EnrichmentView(kegg_gsea_results,
                         top = 15,
                         main = paste("Top 15 KEGG Pathways in", condition_to_analyze))
ggsave("6_kegg_enrichment_plot.png", plot = p_kegg, width = 9, height = 7)
message("已生成KEGG富集分析图: 6_kegg_enrichment_plot.png")

# 8. (可选) 使用Pathview将结果叠加到KEGG通路上
# 这是一个非常强大的可视化，可以直观地看到通路中哪些基因上调/下调
# 首先，您需要从kegg_gsea_results表格中找到您感兴趣的通路ID（例如 "hsa04110" 代表细胞周期）
if (!requireNamespace("pathview", quietly = TRUE)){
  BiocManager::install("pathview")
}
library(pathview)

# 示例：可视化细胞周期通路 (Cell cycle, hsa04110)
# pathview会下载最新的通路图，并将您的数据（beta分数）用颜色标记在基因上
# 这会生成一个名为 "hsa04110.pathview.png" 的图像文件
message("\n正在生成Pathview通路图示例 (hsa04110)...")
pathview(gene.data = gene_list,
         pathway.id = "hsa04110",
         species = "hsa",
         limit = list(gene = 3, cpd = 1)) # 设置颜色范围
message("已生成Pathview通路图: hsa04110.pathview.png")

message("\n全部分析完成！")