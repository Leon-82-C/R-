setwd("E://work/CRISPR文库分析/MAGeCKFlute")
library("MAGeCKFlute")
library("clusterProfiler")
library("ggplot2")
library(dplyr)
library(tidyr)
# 添加PCA和热图所需的新库
library(pheatmap)
library(gridExtra)
library(grid)
library(cowplot)

source("GSEAview.R")


{
  organism = "hsa"
  #organism = "ssc"
  #organism = "mmu"
  #organism = "csab"
  CtrlGene = "NonTargetingControlGuideFor"
  keytype = "symbol"
  scale_cutoff = 1
  top = 5
  limit = c(2, 100)
  width = 12
  height = 6
  library = '人全基因组敲除文库-双质粒系统A.csv'     
  proj= "CRK25-139-2"
  dir = "CRK25-139-2"
  sample_prefixes <- c("Ctrl1","Ctrl2","Ctrl3","FS2.1","FS2.2","FS2.3")
  incorporateDepmap = FALSE
  omitEssential = TRUE
  lineages = "All"
  outdir = file.path("E://work/CRISPR文库分析/MAGeCKFlute", paste0("MAGeCKFlute_", dir))
  file1 = file.path(outdir, paste0(proj, '.gene_summary.txt'))
  file2 = file.path(outdir, paste0(proj, '.sgrna_summary.txt'))
  file3 = file.path(outdir, paste0(proj, '.count.csv'))
  file4 = file.path(outdir, paste0(proj, '.countsummary.csv'))
  file5 = file.path(outdir, library)
  dir.create(file.path(outdir), showWarnings = FALSE)
  dir.create(file.path(outdir, "RRA"), showWarnings = FALSE)
}
count <- read.csv(file3)

# 过滤对照基因
filtered_data <- count %>%
  dplyr::filter(!startsWith(Gene, CtrlGene))

#filtered_data <- filtered_data %>%
#dplyr::filter(!startsWith(Gene, 'safe'))

#count<-filtered_data
#write.csv(count,file.path(outdir, paste0(proj, '.count.csv')),row.names = FALSE)

#mean(data[,4]);max(data[,4]);median(data[,4]);nrow(data);nrow(data[which(data[,4]==0),])
#mean(data[,5]);max(data[,5]);median(data[,5]);nrow(data);nrow(data[which(data[,5]==0),])
#mean(data[,6]);max(data[,6]);median(data[,6]);nrow(data);nrow(data[which(data[,6]==0),])
# mean(data[,7]);max(data[,7]);median(data[,7]);nrow(data);nrow(data[which(data[,7]==0),])



print(paste0("基因数量：", nrow(filtered_data[!duplicated(filtered_data[,2]),])))

# 基因数据整合
new_data<-data.frame(gene=count[!duplicated(count$Gene),]$Gene)

genes <- unique(count$Gene)
new_data <- data.frame(gene = genes)

# 获取所有 Ctrl 和 FS 的列名
ctrl_cols <- grep("^Ctrl", colnames(count), value = TRUE)
#ctrl_cols <- grep("^neg", colnames(count), value = TRUE)
fs_cols <- grep("^FS", colnames(count), value = TRUE)
#fs_cols <- grep("^neg", colnames(count), value = TRUE)

# 对每个基因循环处理
for (i in seq_along(genes)) {
  gene_data <- count[count$Gene == genes[i], ]
  
  # 处理 Ctrl 列
  for (col in ctrl_cols) {
    total <- sum(gene_data[[col]], na.rm = TRUE)
    mean_val <- mean(gene_data[[col]], na.rm = TRUE)
    new_data[i, paste0(col, "_total")] <- total
    new_data[i, paste0(col, "_mean")] <- mean_val
  }
  
  # 处理 FS 列
  for (col in fs_cols) {
    total <- sum(gene_data[[col]], na.rm = TRUE)
    mean_val <- mean(gene_data[[col]], na.rm = TRUE)
    new_data[i, paste0(col, "_total")] <- total
    new_data[i, paste0(col, "_mean")] <- mean_val
  }
}

write.csv(new_data, file.path(outdir, paste0(proj, '.gene_statistics.csv')), row.names = FALSE)


# ==============================================================================
# [新增模块] PCA 主成分分析
# ==============================================================================
{
 # 准备PCA的输入数据，选择所有样本列
  sample_cols_for_pca <- c(ctrl_cols, fs_cols)
  pca_input_data <- count[, sample_cols_for_pca]
  
  # 过滤掉在所有样本中均为0的sgRNA
  pca_input_data <- pca_input_data[rowSums(pca_input_data) > 0, ]
  
  # 进行log10转换，使数据分布更均匀
  log_counts <- log10(pca_input_data + 1)
  t_data <- t(log_counts)
  
  # 移除方差为0的列（如果存在）
  non_zero_var_cols <- apply(t_data, 2, var) != 0
  t_data_filtered <- t_data[, non_zero_var_cols]
  
  # 执行PCA
  pca_result <- prcomp(t_data_filtered, scale. = TRUE)
  
  # 准备绘图数据
  pca_df <- data.frame(
    PC1 = pca_result$x[,1],
    PC2 = pca_result$x[,2],
    Sample = rownames(t_data)
  )
  
  # 绘制PCA图
  pca_plot <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Sample)) +
    geom_point(size = 5) +
    geom_text(aes(label = Sample), hjust = 0.5, vjust = -1.5, show.legend = FALSE) +
    labs(
      x = paste0("PC1 (", round(summary(pca_result)$importance[2,1] * 100, 1), "%)"),
      y = paste0("PC2 (", round(summary(pca_result)$importance[2,2] * 100, 1), "%)"),
      title = "PCA of Samples"
    ) +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5), legend.position = "bottom")
  
  # 保存PCA图到指定目录
  pca_output_path <- file.path(outdir, paste0(proj, '_PCA_analysis.png'))
  ggsave(pca_output_path, pca_plot, width = 8, height = 7)
  
  message(paste("PCA plot saved to:", pca_output_path))
}


# ==============================================================================
# [新增模块] 样本相关性聚类热图
# ==============================================================================
{

  # 准备热图的输入数据，选择所有样本列
  sample_cols_for_heatmap <- c(ctrl_cols, fs_cols)
  heatmap_input_data <- count[, sample_cols_for_heatmap]
  
  # 计算样本间的皮尔逊相关性矩阵
  cor_matrix <- cor(heatmap_input_data, method = "pearson")
  
  # 定义颜色和断点
  color_breaks <- seq(min(cor_matrix, 0.8), 1, length.out = 100)
  color_palette <- colorRampPalette(c("white", "lightblue", "darkblue"))(length(color_breaks))
  
  # 生成热图对象
  heatmap_obj <- pheatmap(cor_matrix,
                          color = color_palette,
                          breaks = color_breaks,
                          cluster_rows = TRUE,
                          cluster_cols = FALSE,
                          legend = TRUE,
                          display_numbers = TRUE,
                          fontsize_number = 8,
                          main = "Sample Correlation Heatmap")
  
  # 保存热图到指定目录
  heatmap_output_path <- file.path(outdir, paste0(proj, '_correlation_heatmap.png'))
  png(heatmap_output_path, width = 8, height = 7, units = "in", res = 300)
  grid::grid.draw(heatmap_obj$gtable)
  dev.off()
  
  message(paste("Correlation heatmap saved to:", heatmap_output_path))
}

countsum<-read.csv(file4,header = TRUE)
countsum <- countsum[, -1]

# output_pdf = paste0("FluteRRA_", proj, ".pdf")
# pdf(file.path(outdir, output_pdf), width = width, height = height)

gdata = ReadRRA2(file1)
# gdata = read.csv(file1, sep = "/t")
# for(i in 1:nrow(gdata)){
#   ii <- aa[which(aa$Symbol==gdata[i,1]),]
#   if(nrow(ii)>0){
#     gdata[i,5] <- ii[,2][1]
#   }
# }
# piginfo<-read.csv("C://Users/41518/Desktop/Sus_scrofa.gene_info.csv")
# gdata$EntrezID<-character()
# for(i in 1:nrow(gdata)){
#   if(gdata[i,]$EntrezID==""){
#     item <- piginfo[which(piginfo$Synonyms==gdata[i,1]),]
#     if(nrow(item)==1){
#       gdata[i,]$EntrezID<-item[1,2]
#     }
#   }
# }



gdata$LogFDR = -log10(gdata$FDR)
{
  if (tolower(keytype) != "entrez") {
    gdata$EntrezID = TransGeneID(gdata$id, keytype, "Entrez", organism = organism)
  }
  else {
    gdata$EntrezID = gdata$id
  }
  if (tolower(keytype) != "symbol") {
    gdata$Symbol = TransGeneID(gdata$id, keytype, "Symbol", organism = organism)
  }
  else {
    gdata$Symbol = gdata$id
  }
  if (organism != "hsa") {
    gdata$HumanGene = TransGeneID(gdata$id, keytype, "Symbol", 
                                  fromOrg = organism, toOrg = "hsa")
  }
  else {
    gdata$HumanGene = gdata$Symbol
  }
}
idx1 = is.na(gdata$EntrezID)
idx2 = !is.na(gdata$EntrezID) & duplicated(gdata$EntrezID)
idx = idx1 | idx2
if (sum(idx1) > 0){
  message(sum(idx1), " genes fail to convert into Entrez IDs: ", 
          paste0(gdata$id[idx1], collapse = ", "))
}

if (sum(idx2) > 0){
  message(sum(idx2), " genes have duplicate Entrez IDs: ", 
          paste0(gdata$id[idx2], collapse = ", "))
}

gdata = gdata[!idx, ]

{
  sdata = ReadsgRRA(file2)
  sdata = sdata[sdata$Gene %in% gdata$id, ]
  if (tolower(keytype) != "entrez") {
    sdata$EntrezID = TransGeneID(sdata$id, keytype, 
                                 "Entrez", organism = organism)
  }
  else {
    sdata$EntrezID = sdata$id
  }
  if (tolower(keytype) != "symbol") {
    sdata$Symbol = TransGeneID(sdata$id, keytype, 
                               "Symbol", organism = organism)
  }
  else {
    sdata$Symbol = sdata$id
  }
  if (organism != "hsa") {
    sdata$HumanGene = TransGeneID(sdata$Gene, keytype, 
                                  "Symbol", fromOrg = organism, toOrg = "hsa")
  }
  else {
    # sdata$HumanGene = sdata$Symbol
    sdata$HumanGene = sdata$Gene
  }
}

# cutoff = c(-CutoffCalling(gdata$logFC, scale_cutoff), CutoffCalling(gdata$logFC, 
#                                                                  scale_cutoff))
cutoff = c(-4,4)
# write.table(gdata, file.path(outdir, paste0("RRA/", proj, "_processed_data.txt")), 
#             sep = "/t", row.names = FALSE, quote = FALSE)

if (omitEssential) {
  gdata = OmitCommonEssential(gdata, symbol = "HumanGene")
  sdata = OmitCommonEssential(sdata, symbol = "HumanGene")
  # write.table(gdata, file.path(outdir, paste0("RRA/", proj, 
  #                                             "_omit_essential.txt")), sep = "/t", row.names = FALSE, 
  #             quote = FALSE)
}
# toplabels = NULL
gdata$RandomIndex = sample(1:nrow(gdata), nrow(gdata))
#p1 = ScatterView(gdata, x = "logFC", y = "LogFDR", label = "Symbol", 
# x_cut = cutoff, y_cut = 0.05, model = "volcano", top = top,
# xlab="LFC", ylab = "-lg(FDR)",display_cut = TRUE)+scale_color_manual(values = c("#154f7f","#D01027","#202020"))

color_map <- c("topright" = "#D01027",  
               "topleft" = "#154f7f",    
               "none" = "#202020")      

p1 <- ScatterView(gdata, x = "logFC", y = "LogFDR", label = "Symbol",
                  x_cut = cutoff, y_cut = 2, model = "volcano", top = top, max.overlaps = 50,
                  xlab = "LFC", ylab = "-lg(P)", display_cut = TRUE) +
  scale_color_manual(values = color_map)

#p1
# VolcanoView(gdata, x = "logFC", y = "FDR", Label = "Symbol", mycolour =c("#D01027","#202020","#154f7f"), force = 0, width = 1, height = 1, x_cut = 4, y_cutoff = 0.25)
ggsave(file.path(outdir, "RRA/VolcanoView_RRA.png"), p1, 
       units = "in", width = 6, height = 4)
# p1 = ScatterView(sdata, x = "LFC", y = "LogFDR", label = "Gene",
#                  x_cut = c(-4,4), y_cut = 2, model = "volcano", top = top,
#                  xlab="LFC", ylab = "-lg(FDR)",display_cut = TRUE)+
#   scale_color_manual(values = c("#D01027","#202020","#202020"))
# # p1
# ggsave(file.path(outdir, "RRA/VolcanoView_RRA2.png"), p1, 
#        units = "in", width = 6, height = 4)

gdata$Rank = rank(gdata$logFC)
# gdata$Rank = rank(gdata$negscore)

p2 = ScatterView(gdata, x="Rank", y="logFC", label = "Symbol", top=top, max.overlaps=500,
                 auto_cut_y = TRUE, ylab = "LFC", groups = c("top", "bottom"),  group_col = c("#D01027","#011999")) +
  theme(panel.grid = element_blank())

ggsave(file.path(outdir, "RRA/RankView_gene.png"), p2, units = "in", 
       width = 8, height = 6)


# idx_neg = gdata$neg.score < gdata$pos.score
# gdata$logScore = -log10(gdata$pos.score)
# gdata$Rank = rank(gdata$logScore)
# p2 = ScatterView(gdata, x="Rank", y="logScore", label = "id", top=10,max.overlaps=1000,
#                  auto_cut_y = TRUE, ylab = "-lg(Score)", groups = c("top", "bottom"))
# ggsave(file.path(outdir, "RRA/RankView_gene2.png"), p2, units = "in",
#        width = 4, height = 5)


p2 = sgRankView(sdata, top = top, bottom = top)
ggsave(file.path(outdir, "RRA/RankView_sgRNA.png"), p2, units = "in", 
       width = 6.5, height = 5)
p3 = ScatterView(gdata[gdata$logFC > 0, ], x = "RandomIndex", y = "logFC", 
                 label = "Symbol", auto_cut_y = TRUE, groups = "top", top = top)
ggsave(file.path(outdir, "RRA/ScatterView_Positive.png"), 
       p3, width = 5, height = 4)
p4 = ScatterView(gdata[gdata$logFC < 0, ], x = "RandomIndex", y = "logFC", 
                 label = "Symbol", auto_cut_y = TRUE, groups = "bottom", 
                 top = top)
ggsave(file.path(outdir, "RRA/ScatterView_Negative.png"), 
       p4, width = 5, height = 4)
# gridExtra::grid.arrange(p1, p2, p3, p4, ncol = 2)
universe = gdata$HumanGene
geneList = gdata$logFC

names(geneList) = gdata$Symbol
#names(geneList) = gdata$EntrezID         
#names(geneList) = gdata$HumanGene
# KEGG
enrichRes = EnrichAnalyzer(geneList, organism = organism, method = "GSEA", type = "KEGG")
#enrichRes = enrichKEGG(names(geneList), organism = "csab", keyType = "kegg",qvalueCutoff = 0.2)

for(i in 1:10){
  p5<-gseaplot(enrichRes, geneSetID = i, title = enrichRes$Description[i])
  # png(file.path(outdir, 'RRA', paste0(enrichRes$ID[i], ".png")), width = 2400, height = 1800, res =72*4)
  # print(p5)
  # dev.off()
  ggsave(file.path(outdir, 'RRA', paste0(enrichRes$ID[i], ".png")), p5, 
         units = "in", width = 12, height = 8)
}

keggRes = enrichRes@result

write.csv(keggRes, file.path(outdir, "RRA/KEGG.csv"), row.names = FALSE)

#keggRes<-read.csv('E://work/CRISPR文库分析/MAGeCKFlute/MAGeCKFlute_CRK25-047/RRA/KEGG.CSV')
KEGGview(keggRes, file.path(outdir, "RRA/KEGG.png"))

# GOBP
enrichRes = EnrichAnalyzer(geneList, organism = organism, method = "GSEA", type = "GOBP")
gobpRes = enrichRes@result
write.csv(gobpRes, file.path(outdir, "RRA/GO_bp.csv"),row.names = FALSE)

# GOCC
enrichRes = EnrichAnalyzer(geneList, organism = organism, method = "GSEA", type = "GOCC")
goccRes = enrichRes@result
write.csv(goccRes, file.path(outdir, "RRA/GO_cc.csv"), row.names = FALSE)

# GOMF
enrichRes = EnrichAnalyzer(geneList, organism = organism, method = "GSEA", type = "GOMF")
gomfRes = enrichRes@result
write.csv(gomfRes, file.path(outdir, "RRA/GO_mf.csv"), row.names = FALSE)

GOview(gobpRes[which(gobpRes$Count!=0),], goccRes[which(goccRes$Count!=0),], gomfRes[which(gomfRes$Count!=0),], file.path(outdir, "RRA/GO.png"))




gene_id_col <- "Gene"
#sample_prefixes <- c("B5N","B5P")

# 获取所有样本列名（支持 Ctrl1, Ctrl2, FS1, FS2...，也支持单个 Ctrl/FS）
sample_cols <- unlist(lapply(sample_prefixes, function(prefix) {
  grep(paste0("^", prefix), names(filtered_data), value = TRUE)
}))

# 构建用于聚合的数据框
df_to_aggregate <- filtered_data[, c(gene_id_col, sample_cols)]
names(df_to_aggregate)[1] <- "GeneID"  # 统一名称

# 聚合所有样本列（按 Gene 求和）
aggregated_data <- aggregate(. ~ GeneID, data = df_to_aggregate, FUN = sum)

# 构建总表达和零表达数据框
total_genes_df <- data.frame(
  Sample = sample_cols,
  Totalgenes = sapply(sample_cols, function(col) {
    nrow(aggregated_data)
  })
)

zero_genes_df <- data.frame(
  Sample = sample_cols,
  Zerogenes = sapply(sample_cols, function(col) {
    sum(aggregated_data[[col]] == 0)
  })
)

# 合并统计结果
summary_df <- merge(total_genes_df, zero_genes_df, by = "Sample")
summary_df <- summary_df[,-1]

# 显示结果
print(summary_df)

{
  countsum1 <- cbind(countsum[,1:6],summary_df,countsum[,7])
  colnames(countsum1)[ 9 ] <- 'GiniIndex'
  write.csv(countsum1, file.path(outdir, paste0(proj, '.countsummary.csv')), row.names = FALSE)
}

tryCatch({
  crk_data <- read.csv(file3)
  library_data <- read.csv(file5)
}, error = function(e) {
  stop("无法读取CSV文件，请确保文件存在于当前工作目录且文件名正确。错误信息: ", e$message)
})


#  执行数据匹配与处理
final_data <- crk_data %>%
  left_join(library_data, by = c("sgRNA" = "UID")) %>%
  rename(Sequence = seq) %>%
  relocate(Sequence, .after = Gene) %>%
  select(-gene_id)

write.csv(final_data,file.path(outdir, paste0(proj, '.count.csv')),row.names = FALSE)

# LFC分布图
# library(openxlsx)
# 
# WT_data = read.xlsx(file.path("D://work/CRISPR文库分析/MAGeCKFlute/MAGeCKFlute_CRK24-087-MLE/CRK24-087-MLE-Report", "CRK24-087.gene_summary.csv"),sheet = 1)
#WT_data = read.csv(file.path("D://work/CRISPR文库分析/MAGeCKFlute/MAGeCKFlute_CRK24-087-MLE/CRK24-087-MLE-Report", "CRK24-087.gene_summary.csv"))
# target_lfc_data = data.frame(value=WT_data$FS1.beta,,group="Targeted")
# WT_data2 = read.xlsx(file.path(outdir, "DMS24-004.gene_summary.xlsx"),sheet = 2)
# nontarget_lfc_data =  data.frame(value=WT_data2$`neg|lfc`,group="Nontargeted")
#nontarget_lfc_data =  data.frame(value=WT_data[which(grepl("Nontarget"), WT_data$Gene),]$FS1.beta,group="Nontargeted")
# 
#p5 = ggplot(nontarget_lfc_data,aes(value, colour = group)) +
#  geom_density(size=0.5,linetype=1) +
#  scale_color_manual(values = c("#154f7f","#D01027")) +
#  xlab("LFC")+theme_bw() + theme(panel.grid.major = element_blank(),
#                                 panel.grid.minor = element_blank())
# ggsave(file.path(outdir, "RRA/distribution.png"), 
#        p5, width = 5, height = 4)  
