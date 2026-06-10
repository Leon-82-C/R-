setwd("E://work/CRISPR文库分析/MAGeCKFlute")
library("MAGeCKFlute")
library("clusterProfiler")
library("ggplot2")
source("GSEAview.R")
source("RANKview(1).R")
source("sample_info_plots.R")
library(dplyr)
library(tidyr)
library(pheatmap)

{
#organism = "hsa"
#organism = "ssc" #PIG
#organism = "ssc"
organism = "mmu"
#organism = "csab"
CtrlGene = "NonTargetingControlGuideFor"
#CtrlGene = "NEGCTRL"
#CtrlGene = "INTERGENIC"
CtrlGene1 = "CTRL_gene"
keytype = "symbol"
scale_cutoff = 1
top = 5
limit = c(2, 100)
width = 12
height = 6
library = '小鼠全基因组敲除A库.csv'     
proj= "CRK26-166-1"
dir = "CRK26-166-1"
sample_prefixes <- c("control_1","control_2","control_3","rm_1","rm_2","rm_3")
#sample_prefixes <- c("CTRL1","CTRL2","CTRL3","CTRL4","CTRL5","FS6","FS7","FS8","FS9","FS10")
incorporateDepmap = FALSE
omitEssential = FALSE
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

# 获取所有 Ctrl 和 FS 的列名
ctrl_cols <- grep("^control", colnames(count), value = TRUE)
#ctrl_cols <- grep("^neg", colnames(count), value = TRUE)
fs_cols <- grep("^rm", colnames(count), value = TRUE)
#fs_cols <- grep("^neg", colnames(count), value = TRUE)

# 过滤对照基因
filtered_data <- count %>%
  dplyr::filter(!startsWith(Gene, CtrlGene))

filtered_data <- filtered_data %>%
  dplyr::filter(!startsWith(Gene, CtrlGene1))


print(paste0("基因数量：", nrow(filtered_data[!duplicated(filtered_data[,2]),])))

Count_density <- function(data) {
  
  df_long <- data %>%
    pivot_longer(cols = -c(sgRNA, Gene), names_to = "group", values_to = "count") %>%
    mutate(log_count = log10(count + 1))
  
  p<-ggplot(df_long, aes(x = log_count, color = group)) +
    geom_density(linewidth = 1 ) +
    labs(x = "log10(Read Count)", y = "density",color = "group") +
    theme_minimal() +
    theme(
      legend.position = "right",
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    )
  return(p)
}
density <- Count_density(count)
ggsave(file.path(outdir, "density.png"), density, 
       units = "in", width = 6, height = 4)

# 基因数据整合
new_data<-data.frame(gene=count[!duplicated(count$Gene),]$Gene)

genes <- unique(count$Gene)
new_data <- data.frame(gene = genes)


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



# output_pdf = paste0("FluteRRA_", proj, ".pdf")
# pdf(file.path(outdir, output_pdf), width = width, height = height)

gdata = ReadRRA2(file1)
#gdata = ReadRRA2("clean gene summary.txt")

gdata <- gdata %>%
  dplyr::filter(!startsWith(id, CtrlGene))

gdata <- gdata %>%
  dplyr::filter(!startsWith(id, CtrlGene1))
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
  if (tolower(keytype) == "entrez") {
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
#idx1 = is.na(gdata$EntrezID)
#idx2 = !is.na(gdata$EntrezID) & duplicated(gdata$EntrezID)
#idx = idx1 | idx2
#if (sum(idx1) > 0){
#  message(sum(idx1), " genes fail to convert into Entrez IDs: ", 
#          paste0(gdata$id[idx1], collapse = ", "))
#}
#  
#if (sum(idx2) > 0){
#  message(sum(idx2), " genes have duplicate Entrez IDs: ", 
#          paste0(gdata$id[idx2], collapse = ", "))
#}
#  
#gdata = gdata[!idx, ]

{
  sdata = ReadsgRRA(file2)
#  sdata = sdata[sdata$Gene %in% gdata$id, ]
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
sdata <- sdata %>%
  dplyr::filter(!startsWith(Gene, CtrlGene))
# cutoff = c(-CutoffCalling(gdata$logFC, scale_cutoff), CutoffCalling(gdata$logFC, 
#                                                                  scale_cutoff))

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
cutoff = c(-4,4)

p1 <- ScatterView(gdata, x = "logFC", y = "LogFDR", label = "Symbol",
                  x_cut = cutoff, y_cut = 2, model = "volcano", top = 5, max.overlaps = Inf,
                  xlab = "LFC", ylab = "-log10 (P)", display_cut = TRUE) +
  scale_color_manual(values = color_map)
  #coord_cartesian(xlim = c(-12, 12),ylim = c(0, 8))


p1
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


p2 <- RankView_rra(
  gdata = gdata, 
  rank = "positive", 
  genes_to_plot = "", 
  outdir = outdir
)
p3 <- RankView_rra(
  gdata = gdata, 
  rank = "negative", 
  genes_to_plot = "", 
  outdir = outdir
)

# idx_neg = gdata$neg.score < gdata$pos.score
# gdata$logScore = -log10(gdata$pos.score)
# gdata$Rank = rank(gdata$logScore)
# p2 = ScatterView(gdata, x="Rank", y="logScore", label = "id", top=10,max.overlaps=1000,
#                  auto_cut_y = TRUE, ylab = "-lg(Score)", groups = c("top", "bottom"))
# ggsave(file.path(outdir, "RRA/RankView_gene2.png"), p2, units = "in",
#        width = 4, height = 5)


p_4 <- sgRNAView(
  gdata = gdata,
  sdata = sdata,           
  rank = "positive",       
  genes_to_plot = "",      
  outdir = outdir
)

p_5 <- sgRNAView(
  gdata = gdata,
  sdata = sdata,           
  rank = "negative",       
  genes_to_plot = "",      
  outdir = outdir
)


universe = gdata$HumanGene
geneList = gdata$logFC

names(geneList) = gdata$Symbol
#names(geneList) = gdata$EntrezID         
#names(geneList) = gdata$HumanGene
# KEGG
enrichRes = EnrichAnalyzer(geneList, organism = organism, method = "GSEA", type = "KEGG")
#enrichRes = enrichKEGG(names(geneList), organism = "mmu", keyType = "kegg",qvalueCutoff = 0.2)
  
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

# 获取所有样本列名
sample_cols <- unlist(lapply(sample_prefixes, function(prefix) {
  grep(paste0("^", prefix), names(filtered_data), value = TRUE)
}))

# 构建用于聚合的数据框
df_to_aggregate <- filtered_data[, c(gene_id_col, sample_cols)]
names(df_to_aggregate)[1] <- "GeneID"  

# 聚合所有样本列（按 Gene 求和）
aggregated_data <- aggregate(. ~ GeneID, data = df_to_aggregate, FUN = sum)

# 构建数据框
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
summary_df <- merge(total_genes_df, zero_genes_df, by = "Sample",sort = FALSE)
summary_df <- summary_df[,-1]

# 显示结果
print(summary_df)

countsum<-read.csv(file4,header = TRUE)
countsum <- countsum[, -1]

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

lib_target <- library_data
colnames(lib_target)[1:3] <- c("UID", "seq", "gene_id")

final_data <- crk_data %>%
  left_join(lib_target, by = c("sgRNA" = "UID")) %>%
  dplyr::rename(Sequence = seq) %>%
  relocate(Sequence, .after = Gene) %>%
  dplyr::select(-gene_id)

# 保存文件
write.csv(final_data, file.path(outdir, paste0(proj, '.count.csv')), row.names = FALSE)

# 调用主函数，指定输入表格和图片输出文件夹

plot_all_sample_info_from_table(
  countsummary_file = file4, 
  output_dir = file.path(outdir, "RRA")
)

# ==============================================================================

count_data <- read.csv(file3) 
count_numeric <- count_data[, sapply(count_data, is.numeric)]
cor_matrix <- cor(count_numeric, method = "pearson")


user_colors <- c("#ffdec4", "#d01027") 
color_func <- colorRampPalette(user_colors)
color_palette <- color_func(100)

off_diagonal_values <- cor_matrix[lower.tri(cor_matrix)]
min_val <- min(off_diagonal_values, na.rm = TRUE)
max_val <- 1.0 

if (min_val >= max_val) {
  min_val <- max_val - 1e-9 
}

color_breaks <- seq(min_val, max_val, length.out = 101)

ph_temp <- pheatmap(cor_matrix, silent = TRUE)
row_tree <- ph_temp$tree_row
row_order <- ph_temp$tree_row$order
matrix_cols_ordered <- cor_matrix[, row_order]

p1<-pheatmap(matrix_cols_ordered,
             color = color_palette,
             breaks = color_breaks, 
             cluster_rows = row_tree,      
             cluster_cols = FALSE,         
             legend = TRUE,                
             display_numbers = TRUE,
             fontsize_number = 8)

write.csv(cor_matrix, file.path(outdir,('correlation.csv')))
ggsave(file.path(outdir, "correlation.png"),p1)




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
