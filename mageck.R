args=commandArgs(T)
workdir = args[1]
dir = args[2]
proj = args[3]
organism = args[4]
print(workdir)
print(dir)
setwd(workdir)
library(MAGeCKFlute)
library(clusterProfiler)
library(ggplot2)
library(corrplot)
source("Correlation.R")
source("GSEAview.R")

# hsa或mmu
# organism = "hsa"
# organism = "mmu"

keytype = "symbol"
scale_cutoff = 1
top = 5
limit = c(2, 100)
width = 12
height = 6
incorporateDepmap = FALSE
omitEssential = TRUE
lineages = "All"
# 结果存储路径
outdir = dir
file1 = file.path(outdir, paste0(proj, '.gene_summary.txt'))
file2 = file.path(outdir, paste0(proj, '.sgrna_summary.txt'))
file3 = file.path(outdir, paste0(proj, '.count.csv'))

# dir.create(file.path(outdir), showWarnings = FALSE)
dir.create(file.path(outdir, "RRA"), showWarnings = FALSE)
dir.create(file.path(outdir, "temp"), showWarnings = FALSE)

gdata = ReadRRA2(file1)
gdata$LogFDR = -log10(gdata$FDR)

if(organism %in% c("hsa","mmu")){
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
}else if(organism %in% c("csab1.1")){
  fpath <- "/opt/library_analysis/app/utils/csab1.1.csv"
  
  csabinfo <- read.csv(fpath, stringsAsFactors = FALSE)
  
  csabinfo$Symbol <- as.character(csabinfo$Symbol)

  input_genes <- as.character(gdata[, 1]) 

  m_idx <- match(input_genes, csabinfo$Symbol)

  gdata$EntrezID <- csabinfo[m_idx, 8] 

  new_symbols <- csabinfo[m_idx, 7]

  gdata$Symbol <- new_symbols

  gdata$Symbol[is.na(gdata$Symbol)] <- input_genes[is.na(gdata$Symbol)]

  gdata$HumanGene <- gdata$Symbol
       
    
  }
# idx1 = is.na(gdata$EntrezID)
# idx2 = !is.na(gdata$EntrezID) & duplicated(gdata$EntrezID)
# idx = idx1 | idx2
# if (sum(idx1) > 0){
#   message(sum(idx1), " genes fail to convert into Entrez IDs: ",
#           paste0(gdata$id[idx1], collapse = ", "))
# }
#
# if (sum(idx2) > 0){
#   message(sum(idx2), " genes have duplicate Entrez IDs: ",
#           paste0(gdata$id[idx2], collapse = ", "))
# }
  
# gdata = gdata[!idx, ]

{
  sdata = ReadsgRRA(file2)
  # sdata = sdata[sdata$Gene %in% gdata$id, ]
  if (tolower(keytype) == "entrez") {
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
#  if (organism != "hsa") {
#    sdata$HumanGene = TransGeneID(sdata$Gene, keytype, 
#                                  "Symbol", fromOrg = organism, toOrg = "hsa")
#  }
#  else {
#    sdata$HumanGene = sdata$Gene
#  }
}

cutoff = c(-4,4)

# if (omitEssential) {
#   gdata = OmitCommonEssential(gdata, symbol = "HumanGene")
#   sdata = OmitCommonEssential(sdata, symbol = "HumanGene")
# }
# toplabels = NULL
gdata$RandomIndex = sample(1:nrow(gdata), nrow(gdata))

# 保存数据，方便作图
write.csv(gdata, file.path(outdir, "processed_data.csv"), row.names = FALSE)

# 火山图
VolcanoView(gdata, outdir)

gdata$Rank = rank(gdata$logFC)

# p1 = ScatterView(gdata, x="Rank", y="logFC", label = "Symbol", top=top, max.overlaps=500,
#                  auto_cut_y = TRUE, ylab = "LFC", groups = c("top", "bottom"),  group_col = c("#D01027","#011999")) +
#   theme(panel.grid = element_blank())
#
# ggsave(file.path(outdir, "RRA/RankView_gene.png"), p1, units = "in",
#        width = 8, height = 6)

# rm(p1)
# RRA Score正筛
try({
p6 <- RankView_rra_score(gdata, rank = "positive")
ggsave(file.path(outdir, "RRA/RankView_positive.png"), p6, units = "in", width = 6, height = 4)
ggsave(file.path(outdir, "RRA/RankView_positive.pdf"), p6, units = "in", width = 6, height = 4)
}, silent = FALSE)
# RRA Score负筛
try({
p7 <- RankView_rra_score(gdata, rank = "negative")
ggsave(file.path(outdir, "RRA/RankView_negative.png"), p7, units = "in", width = 6, height = 4)
ggsave(file.path(outdir, "RRA/RankView_negative.pdf"), p7, units = "in", width = 6, height = 4)
}, silent = FALSE)

try({
p9 <- sgRNAView(sdata, gdata, rank="positive")
ggsave(file.path(outdir, "RRA/RankView_sgRNA_positive.png"), p9, units = "in",
       width = 6.5, height = 5)
ggsave(file.path(outdir, "RRA/RankView_sgRNA_positive.pdf"), p9, units = "in",
       width = 6.5, height = 5)
rm(p9)
}, silent = FALSE)

try({
p10 <- sgRNAView(sdata, gdata, rank="negative")
ggsave(file.path(outdir, "RRA/RankView_sgRNA_negative.png"), p10, units = "in",
       width = 6.5, height = 5)
ggsave(file.path(outdir, "RRA/RankView_sgRNA_negative.pdf"), p10, units = "in",
       width = 6.5, height = 5)
rm(p10)
}, silent = FALSE)


try({
p3 = ScatterView(gdata[gdata$logFC > 0, ], x = "RandomIndex", y = "logFC", 
                 label = "Symbol", auto_cut_y = TRUE, groups = "top", top = top)
ggsave(file.path(outdir, "RRA/ScatterView_Positive.png"), 
       p3, width = 5, height = 4)
ggsave(file.path(outdir, "RRA/ScatterView_Positive.pdf"),
       p3, width = 5, height = 4)
rm(p3)
}, silent = FALSE)

try({
p4 = ScatterView(gdata[gdata$logFC < 0, ], x = "RandomIndex", y = "logFC", 
                 label = "Symbol", auto_cut_y = TRUE, groups = "bottom", 
                 top = top)
ggsave(file.path(outdir, "RRA/ScatterView_Negative.png"), 
       p4, width = 5, height = 4)
ggsave(file.path(outdir, "RRA/ScatterView_Negative.pdf"),
       p4, width = 5, height = 4)
rm(p4)
}, silent = FALSE)

# 样本相关性
data <- read.csv(file3)
cor_pic <- Correlation_view(data)
ggsave(file.path(outdir, "correlation.png"), cor_pic, width = 10, height = 8)
ggsave(file.path(outdir, "correlation.pdf"), cor_pic, width = 10, height = 8)

# （gRNA分布）核密度估计
p8 <- Count_density(data)
ggsave(file.path(outdir, "RRA/density.png"), p8, units = "in", width = 6, height = 4)
ggsave(file.path(outdir, "RRA/density.pdf"), p8, units = "in", width = 6, height = 4)

universe = gdata$HumanGene
if(organism %in% c("hsa","mmu")){
  geneList = gdata$logFC
  names(geneList) = gdata$Symbol
  # KEGG
  enrichRes = EnrichAnalyzer(geneList, organism = organism, method = "GSEA", type = "KEGG")

  for(i in 1:10){
    p_kegg<-gseaplot(enrichRes, geneSetID = i, title = enrichRes$Description[i])
    ggsave(file.path(outdir, 'RRA', paste0(enrichRes$ID[i], ".png")), p_kegg,
           units = "in", width = 12, height = 8)
    ggsave(file.path(outdir, 'RRA', paste0(enrichRes$ID[i], ".pdf")), p_kegg,
           units = "in", width = 12, height = 8)
  }

  keggRes = enrichRes@result

  write.csv(keggRes, file.path(outdir, "RRA/KEGG.csv"), row.names = FALSE)

  KEGGview(keggRes, file.path(outdir, "RRA/KEGG.png"))
  rm(enrichRes)
  rm(keggRes)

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
  rm(enrichRes)
  rm(gobpRes)
  rm(goccRes)
  rm(gomfRes)
}
