# 1. 安装 multiMiR (如果未安装)
if (!requireNamespace("multiMiR", quietly = TRUE)) {
  BiocManager::install("multiMiR")
}
library(multiMiR)
library(dplyr)
library(clusterProfiler)
library(org.Hs.eg.db) # 既然是靶基因，那就是人类基因了
library(stringr)

# 假设你的 miRNA 名字大概长这样
# mirna_list <- c("hsa-miR-21-5p", "hsa-miR-155-5p", "hsa-let-7a-5p")
# 你的 geneList 的 names 就是 miRNA
geneList = gdata$logFC
names(geneList) =gdata$Symbol

mirna_list <- names(geneList)

# 2. 查询验证过的靶基因 (V# 2. 查询验证过的靶基因 (V# 2. 查询验证过的靶基因 (Validated Targets)
# 这一步需要联网查询数据库，可能需要一点时间
targets <- get_multimir(mirna = mirna_list, 
                        table = "validated", # 强烈建议只用验证过的，预测的假阳性太高
                        summary = TRUE)

t2g_map <- targets@data %>% 
  dplyr::select(mature_mirna_id, target_symbol, target_entrez) %>% 
  dplyr::distinct() # 去重

mirna_data <- data.frame(mirna_id = names(geneList), 
                         logFC = as.numeric(geneList))

t2g_map_clean <- t2g_map %>%
  dplyr::mutate(
    # 转小写
    temp_id = tolower(mature_mirna_id),
    # 使用 gsub 去掉后缀 (替换为空字符串)
    # 正则表达式含义：找到结尾($)的 -3p 或 -5p，替换为 ""
    join_key = gsub("-(3|5)p$", "", temp_id)
  )
mirna_data_clean <- mirna_data %>%
  dplyr::mutate(
    # 转小写
    temp_id = tolower(mirna_id),
    # 同样去掉后缀
    join_key = gsub("-(3|5)p$", "", temp_id)
  )


merged_df <- merge(t2g_map_clean, mirna_data_clean, by = "join_key")

head(merged_df)

# 1. 按基因分组，计算平均 logFC
gene_score_df <- merged_df %>%
  filter(!is.na(target_entrez)) %>%          # 去掉没 ID 的
  group_by(target_entrez) %>%                # 按基因分组
  summarise(avg_logFC = mean(logFC)) %>%     # 取平均值
  arrange(desc(avg_logFC))                   # 降序排列

# 2. 构建新的 geneList (用于 GSEA)
geneList_for_GSEA <- gene_score_df$avg_logFC
names(geneList_for_GSEA) <- gene_score_df$target_entrez

# 3. 再次确保 ID 是字符型 (防止之前的报错)
names(geneList_for_GSEA) <- as.character(names(geneList_for_GSEA))

# 检查一下构建好的新列表
head(geneList_for_GSEA)
# 此时名字应该是 Entrez ID (数字)，值是 logFC

# 使用我们之前准备好的 KEGG TERM2GENE (kegg_t2g)
# 如果你之前没存，重新运行一下 msigdbr 流程获取 kegg_t2g
# 确保 kegg_t2g 的第二列也是字符型

my_geneList <- geneList_for_GSEA 

# --- 2. 修复致命错误：清除空名字 ---
# 这一步去掉名字是空字符串 "" 的元素
my_geneList <- my_geneList[names(my_geneList) != ""]
# 为了保险，同时也去掉名字是 NA 的元素
my_geneList <- my_geneList[!is.na(names(my_geneList))]

print(paste("清洗后剩余基因数:", length(my_geneList)))

# --- 3. 修复警告信息：解决数值并列 (Ties) ---
# 给每个数值加上一个极小的随机数 (比如 0.0000001 级别)
# 这不会改变真实的 logFC 趋势，但能让排序更唯一，消除 fgsea 的警告
set.seed(123)
my_geneList <- my_geneList + runif(length(my_geneList), 0, 1e-5)

# 再次重新排序 (以防万一)
my_geneList <- sort(my_geneList, decreasing = TRUE)

gsea_result <- GSEA(my_geneList,
                    TERM2GENE = kegg_t2g, # 这里用你之前下载好的 KEGG 数据
                    pvalueCutoff = 1,
                    minGSSize = 10,
                    maxGSSize = 500,
                    verbose = TRUE)

# 结果转换 ID 为 Symbol 方便阅读
gsea_result <- setReadable(gsea_result, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
enrichRes <- gsea_result
# 绘图
dotplot(gsea_result, showCategory=10, split=".sign") + facet_grid(.~.sign)






library(dplyr)

# 1. 读取数据
kegg_df <- read.csv("KEGG.csv")

# 2. 使用 dplyr + Base R 函数进行清洗
kegg_clean <- kegg_df %>%
  mutate(Description = Description %>%
           # (1) 去掉开头的 "KEGG_"
           sub("^KEGG_", "", .) %>%
           
           # (2) 将下划线替换为空格
           gsub("_", " ", .) %>%
           
           # (3) 全部转为小写 (为了后续首字母大写做准备)
           tolower() %>%
           
           # (4) 单词首字母大写 (使用 R 自带的 tools 包函数)
           tools::toTitleCase() %>%
           
           # (5) 去掉冗余的 " Signaling Pathway"
           # 注意：因为前面已经转为了 Title Case，所以这里要匹配首字母大写的形式
           gsub(" Signaling Pathway", "", .)
  )

# 3. 查看结果
head(kegg_clean[, c("ID", "Description")])

# 4. (可选) 保存结果
# write.csv(kegg_clean, "KEGG_simplified_dplyr.csv", row.names = FALSE)











