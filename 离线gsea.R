geneList = merged_df$logFC
names(geneList) = merged_df$gene_entrez_ids
geneList <- sort(geneList, decreasing = TRUE)


geneList <- geneList[!duplicated(names(geneList))]


geneList <- sort(geneList, decreasing = TRUE)

gsea_kegg <- gseKEGG(geneList     = geneList,
                     organism     = "gga",    # KEGG 代码
                     pvalueCutoff = 1,      # P值阈值
                     pAdjustMethod = "none",
                     minGSSize    = 3,        # 最小基因集大小(如果没结果可调小为3)
                     maxGSSize    = 1000,       # 最大基因集大小
                     eps          = 0,         # 设置为0以获得更精确的P值
                     verbose      = FALSE)

# 查看结果
head(gsea_kegg)

enrichRes<-gsea_kegg
keggRes = enrichRes@result
colnames(keggRes)[3]<-'Count'

write.csv(keggRes, file.path(outdir, "RRA/KEGG.csv"), row.names = FALSE)
keggRes<-read.csv(paste0(outdir,'/RRA/KEGG.CSV'))


# 1. 加载必要的包
library(clusterProfiler)
library(org.hs.eg.db) # 人类注释库


gene_symbols = gdata$logFC
names(gene_symbols) = gdata$id
# 2. 使用 bitr 进行转换
# fromType: 输入格式 (SYMBOL)
# toType: 目标格式 (ENTREZID)
# OrgDb: 物种数据库
gene_converted <- bitr(names(gene_symbols), 
                       fromType = "SYMBOL", 
                       toType   = "ENTREZID", 
                       OrgDb    = csab_orgdb)

# 查看结果
head(gene_converted)
gene_entrez_ids <- na.omit(gene_converted)


library(AnnotationHub)

hub <- AnnotationHub()
query_results <- query(hub, pattern = c("Gallus gallus", "OrgDb"))

print(query_results)

GSA_orgdb_id <- "AH117062"
GSA_orgdb <- hub[[csab_orgdb_id]]

class(GSA_orgdb)
# [1] "OrgDb"
# attr(,"package")
# [1] "AnnotationDbi"

geneList = gdata$Symbol

# 强制转换为字符并去除首尾隐藏空格
geneList_clean <- trimws(as.character(geneList))

# 再次尝试转换
gene_entrez_ids <- mapIds(GSA_orgdb,
                          keys = geneList_clean,
                          keytype = "ENSEMBL",
                          column = "ENTREZID",
                          multiVals = 'first')


# 移除转换失败的NA值
gene_entrez_ids <- na.omit(gene_entrez_ids)
data<-data.frame(gene_entrez_ids)
data$gene<-names(gene_entrez_ids)

merged_df <- merge(gdata, data, 
                   by.x = "Symbol",  # res 中的列名
                   by.y = "gene")     # gene_map 中的列名



# BP
ego_bp <- gseGO   (gene          = geneList,
                   OrgDb         = GSA_orgdb, # OrgDb
                   keyType       = 'ENTREZID',     # 基因ID类型
                   ont           = "BP",           
                   pAdjustMethod = "BH",           # p值校正方法
                   pvalueCutoff  = 0.5,           # p值阈值
                   )
                   
gobpRes = ego_bp@result
colnames(gobpRes)[3]<-'Count'
write.csv(gobpRes, file.path(outdir, "RRA/GO_bp.csv"),row.names = FALSE)

# MF
ego_mf <- gseGO   (gene          = geneList,
                   OrgDb         = GSA_orgdb,
                   keyType       = 'ENTREZID',
                   ont           = "MF",          
                   pAdjustMethod = "BH",
                   pvalueCutoff  = 1)
gomfRes = ego_mf@result
colnames(gomfRes)[3]<-'Count'
write.csv(gomfRes, file.path(outdir, "RRA/GO_mf.csv"),row.names = FALSE)

# CC
ego_cc <- gseGO   (gene          = geneList,
                   OrgDb         = GSA_orgdb,
                   keyType       = 'ENTREZID',
                   ont           = "CC",           
                   pAdjustMethod = "BH",
                   pvalueCutoff  = 0.5)

goccRes = ego_cc@result
colnames(goccRes)[3]<-'Count'
write.csv(goccRes, file.path(outdir, "RRA/GO_cc.csv"),row.names = FALSE)

GOview(gobpRes[which(gobpRes$Count!=0),], goccRes[which(goccRes$Count!=0),], gomfRes[which(gomfRes$Count!=0),], file.path(outdir, "RRA/GO.png"))

# 1. 读入你下载的 CSV 文件
# 网页导出的通常自带表头，且逗号分隔
df <- read.csv("mart_export.csv", stringsAsFactors = FALSE)

# 2. 重命名列名（因为默认的列名含有空格，读入R后会变成一堆丑陋的点）
# 强制将第一列命名为 ENSEMBL，第二列命名为 ENTREZID
colnames(df) <- c("ENSEMBL", "ENTREZID")

# 3. 数据清洗 (非常关键)
# 网页版导出的数据通常包含一些没有对应 Entrez ID 的空行，以及重复的转录本行
# 3.1 去除没有匹配到 Entrez ID 的行 (NA 或者是空字符串)
df_clean <- df[!is.na(df$ENTREZID) & df$ENTREZID != "", ]

# 3.2 去除重复的 Ensembl ID (复刻 mapIds 里 multiVals = 'first' 的效果)
df_clean <- df_clean[!duplicated(df_clean$ENSEMBL), ]

# 4. 构造目标格式：带名字的字符向量 (Named Vector)
# 将 ENTREZID 设为向量的值，ENSEMBL 设为它的名字
gene_entrez_ids <- setNames(as.character(df_clean$ENTREZID), df_clean$ENSEMBL)

# 5. 检查结果
head(gene_entrez_ids)
