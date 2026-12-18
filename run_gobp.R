library(clusterProfiler)
library(AnnotationHub)

# 1. 通过 AnnotationHub 获取猪的 OrgDb
cat("正在从 AnnotationHub 获取猪的注释数据库...\n")
ah <- AnnotationHub()
pig_query <- query(ah, c("Sus scrofa", "OrgDb"))
print(pig_query)

# 取最新的 OrgDb
if (length(pig_query) > 0) {
  pig_ah_id <- rownames(mcols(pig_query))[1]
  cat("使用 OrgDb:", pig_ah_id, "\n")
  pig_db <- pig_query[[pig_ah_id]]
  cat("OrgDb 加载成功\n")
} else {
  stop("AnnotationHub 中未找到猪的 OrgDb")
}

# 2. 用 ReadRRA2 读取基因摘要
source("GSEAview.R")
gene_raw <- read.csv("CRK26-239.gene_summary.csv", check.names = FALSE)
gdata <- ReadRRA2(gene_raw)

# 过滤对照基因
gdata <- gdata[!grepl("^NonTargetingControl", gdata$id), ]
gdata <- gdata[!grepl("^Control", gdata$id), ]

cat("基因数量:", nrow(gdata), "\n")

# 3. 基因符号 -> Entrez ID
cat("正在进行基因 ID 转换...\n")
id_map <- bitr(gdata$id, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = pig_db)
cat("成功映射:", nrow(id_map), "个基因\n")

# 构建 geneList（用 Entrez ID 命名）
geneList <- gdata$logFC
names(geneList) <- gdata$id
idx <- match(names(geneList), id_map$SYMBOL)
geneList <- geneList[!is.na(idx)]
names(geneList) <- id_map$ENTREZID[idx[!is.na(idx)]]
geneList <- sort(geneList, decreasing = TRUE)
geneList <- geneList[!duplicated(names(geneList))]

cat("GSEA geneList 长度:", length(geneList), "\n")

# 4. 运行 GOBP GSEA
cat("正在运行 GOBP GSEA 富集分析...\n")
gseares <- gseGO(geneList     = geneList,
                 OrgDb        = pig_db,
                 keyType      = "ENTREZID",
                 ont          = "BP",
                 minGSSize    = 10,
                 maxGSSize    = 500,
                 pvalueCutoff = 0.5,
                 verbose      = TRUE)

# 5. 保存结果
gobpRes <- gseares@result
write.csv(gobpRes, file.path("RRA", "GO_bp.csv"), row.names = FALSE)
cat("GO_bp GSEA 完成，共", nrow(gobpRes), "条结果\n")
