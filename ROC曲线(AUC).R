
library(pROC)
library(dplyr)

#target_species <- "mouse" 
target_species <- "human" 
CtrlGene = "NonTargetingControlGuideFor"
file_path <- "CRK25-054.gene_summary.csv"
Local_Essential_File <- "AchillesCommonEssentialControls.csv " 

df <- read.csv(file_path, stringsAsFactors = FALSE)

neg_genes <- unique(df[grep(CtrlGene, df$id), "id"])

raw_genes <- read.table(Local_Essential_File, header = FALSE, stringsAsFactors = FALSE)[,1]

# 如果目标是小鼠，自动执行格式转换 (Human -> Mouse)
if (target_species == target_species) {
  essentials <- paste0(substr(raw_genes, 1, 1), tolower(substr(raw_genes, 2, nchar(raw_genes))))
} else {
  essentials <- raw_genes
}

url_ess <- "https://raw.githubusercontent.com/hart-lab/bagel/master/CEG_mouse.txt"
# 读取第一列作为基因名
hart_essentials <- tryCatch({
  read.table(url_ess, header = FALSE, stringsAsFactors = FALSE)[,1]
}, error = function(e) {
  stop("无法从 GitHub 下载必需基因列表，请检查网络连接。")
})

#pos_genes <- intersect(df$id, hart_essentials)
pos_genes <- intersect(df$id, hart_essentials)
pos_genes <- intersect(df$id, DEEPMAP_essentials)

# 检查样本数量
cat(sprintf("检测到负样本: %d 个\n", length(neg_genes)))
cat(sprintf("检测到正样本: %d 个\n", length(pos_genes)))


df$label <- NA
df$label[df$id %in% neg_genes] <- 0  # 0 代表非必需 (Negative)
df$label[df$id %in% pos_genes] <- 1  # 1 代表必需 (Positive)

plot_data <- df[!is.na(df$label), ]

# MAGeCK 的 neg|score 越小越显著。
# 为了计算 AUC (通常 score 越大表示概率越高)，需要取 -log10
plot_data$prediction_score <- -log10(plot_data$neg.score)

# 计算 ROC 曲线对象
roc_obj <- roc(response = plot_data$label, predictor = plot_data$prediction_score)
auc_value <- auc(roc_obj)

# 打印结果
print(paste("AUC Score:", round(auc_value, 4)))


png("CRISPR_ROC_Curve.png", width = 1800, height = 1800, res = 300)
# 重复画图命令
plot(roc_obj, 
     main = paste("CRISPR Screen QC: ROC Curve\nAUC =", round(auc_value, 4)),
     col = "#d95f02", lwd = 3, legacy.axes = TRUE,
     xlab = "False Positive Rate (1 - Specificity)", ylab = "True Positive Rate (Sensitivity)")
abline(a=0, b=1, lty=2, col="gray")
dev.off()
