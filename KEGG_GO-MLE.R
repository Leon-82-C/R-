library(MAGeCKFlute)
library(clusterProfiler)
library(ggplot2)
RankView_mle <- function(gdata, outdir,organism = "hsa") {
  gdata <- read.csv(gdata)
  universe = gdata$Gene
  geneList = gdata$Diff
  
  names(geneList) = gdata$Gene
  # KEGG
  enrichRes = EnrichAnalyzer(geneList, organism = organism, method = "GSEA", type = "KEGG")
  
  for(i in 1:10){
    p_kegg<-gseaplot(enrichRes, geneSetID = i, title = enrichRes$Description[i])
    ggsave(file.path(outdir, 'temp', paste0(enrichRes$ID[i], ".png")), p_kegg,
           units = "in", width = 12, height = 8)
  }
  
  keggRes = enrichRes@result
  
  write.csv(keggRes, file.path(outdir, "temp/KEGG.csv"), row.names = FALSE)
  
  KEGGview(keggRes, file.path(outdir, "temp/KEGG.png"))
  rm(enrichRes)
  rm(keggRes)
  
  # GOBP
  enrichRes = EnrichAnalyzer(geneList, organism = organism, method = "GSEA", type = "GOBP")
  gobpRes = enrichRes@result
  write.csv(gobpRes, file.path(outdir, "temp/GO_bp.csv"),row.names = FALSE)
  
  # GOCC
  enrichRes = EnrichAnalyzer(geneList, organism = organism, method = "GSEA", type = "GOCC")
  goccRes = enrichRes@result
  write.csv(goccRes, file.path(outdir, "temp/GO_cc.csv"), row.names = FALSE)
  
  # GOMF
  enrichRes = EnrichAnalyzer(geneList, organism = organism, method = "GSEA", type = "GOMF")
  gomfRes = enrichRes@result
  write.csv(gomfRes, file.path(outdir, "temp/GO_mf.csv"), row.names = FALSE)
  
  GOview(gobpRes[which(gobpRes$Count!=0),], goccRes[which(goccRes$Count!=0),], gomfRes[which(gomfRes$Count!=0),], file.path(outdir, "temp/GO.png"))
  rm(enrichRes)
  rm(gobpRes)
  rm(goccRes)
  rm(gomfRes)
}

RankView_mle("diff_result.csv",outdir="./",organism = "hsa")
head(read.csv("diff_result.csv"))
