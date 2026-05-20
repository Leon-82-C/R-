library(AnnotationHub)
library(dplyr)
library(clusterProfiler)

organism="Sus scrofa"
ah <- AnnotationHub()

orgdb_query <- query(ah, pattern = c(organism, "OrgDb"))
result <- orgdb_query@.db_uid 
orgdb_id <- names(result)

orgdb <- ah[[orgdb_id]]


gdata = ReadRRA2("CRK25-183.gene_summary.txt")


de_genes_symbol <- gdata$id

gene_entrez_ids <- mapIds(orgdb,
                          keys = de_genes_symbol,
                          keytype = "SYMBOL", 
                          column = "ENTREZID", 
                          multiVals = 'first')


gdata$ENTREZID <- gene_entrez_ids
gdata <- na.omit(gdata)

gene_list <- gdata$logFC
names(gene_list) <- gdata$ENTREZID


gene_list <- sort(gene_list, decreasing = TRUE)



enrichRes <- gseKEGG(geneList     = gene_list,
                             organism     = 'ssc',       
                             keyType      = 'ncbi-geneid',
                             pvalueCutoff = 0.5,         
                             pAdjustMethod = "BH",
                             verbose      = TRUE)       
for(i in 1:10){
  p5<-gseaplot(enrichRes, geneSetID = i, title = enrichRes$Description[i])
  ggsave(file.path(outdir, 'RRA', paste0(enrichRes$ID[i], ".png")), p5, 
         units = "in", width = 12, height = 8)
}

keggRes = enrichRes@result


write.csv(keggRes, file.path(outdir, "RRA/KEGG.csv"), row.names = FALSE)

colnames(keggRes)[3]<-"Count"

KEGGview(keggRes, file.path(outdir, "RRA/KEGG.png"))

ego_bp <- gseGO(gene          = gene_list,
                   OrgDb         = orgdb,
                   keyType       = 'ENTREZID',  
                   ont           = "BP",           
                   pAdjustMethod = "BH",          
                   pvalueCutoff  = 0.05)           
gobpRes = ego_bp@result
write.csv(gobpRes, file.path(outdir, "RRA/GO_bp.csv"),row.names = FALSE)

# MF
ego_mf <- gseGO(gene          = gene_list,
                   OrgDb         = orgdb, 
                   keyType       = 'ENTREZID',
                   ont           = "MF",          
                   pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05)
gomfRes = ego_mf@result
write.csv(gomfRes, file.path(outdir, "RRA/GO_mf.csv"),row.names = FALSE)

# CC
ego_cc <- gseGO(gene          = gene_entrez_ids,
                   OrgDb         = orgdb, 
                   keyType       = 'ENTREZID',
                   ont           = "CC",           
                   pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05)

goccRes = ego_cc@result
write.csv(goccRes, file.path(outdir, "RRA/GO_cc.csv"),row.names = FALSE)

colnames(gobpRes)[3]<-"Count"
colnames(goccRes)[3]<-"Count"
colnames(gomfRes)[3]<-"Count"
GOview(gobpRes[which(gobpRes$Count!=0),], goccRes[which(goccRes$Count!=0),], gomfRes[which(gomfRes$Count!=0),],file.path(outdir, "RRA/GO.png"))
