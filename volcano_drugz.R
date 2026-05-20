library(MAGeCKFlute)
library(ggplot2)

Volcano_View_drugz <- function(data,gdata,genes_to_plot, outdir) {
  if (!is.null(genes_to_plot)) {
    gene_list <- strsplit(genes_to_plot, ",")[[1]]
  }
  drugz_results <- read.delim(gdata, sep = "\t", header = TRUE)
  neg_data <- drugz_results[drugz_results$normZ <= 0, ]
  pos_data <- drugz_results[drugz_results$normZ > 0, ]
  neg_data_processed <- neg_data[, !grepl("_supp$", names(neg_data))]
  names(neg_data_processed) <- sub("_synth$", "", names(neg_data_processed))
  pos_data_processed <- pos_data[, !grepl("_synth$", names(pos_data))]
  names(pos_data_processed) <- sub("_supp$", "", names(pos_data_processed))
  drugz_results <- rbind(neg_data_processed, pos_data_processed)

  lfc_data <- read.csv(data, header = TRUE)
  
  lfc_agg <- aggregate(LFC ~ GENE, data = lfc_data, FUN = mean)
  
  colnames(lfc_agg)[colnames(lfc_agg) == "Gene"] <- "GENE"
  
  merged_data <- merge(drugz_results, lfc_agg, by = "GENE", all.x = TRUE)
  

  cutoff <- c(-2,2)
  
  color_map <- c("topright" = "#D01027",  
                 "topleft" = "#154f7f",    
                 "none" = "#202020")      
  merged_data$LogFDR <- -log10(merged_data$pval)
  if (!is.null(genes_to_plot)) {
    gene_list <- strsplit(genes_to_plot, ",")[[1]]
  }
  p1 <- ScatterView(merged_data, x = "LFC", y = "LogFDR", label = "GENE",
                    x_cut = cutoff, y_cut = 2, model = "volcano", top = 5 ,toplabels = gene_list, max.overlaps = Inf,
                    xlab = "LFC", ylab = "-lg(P)", display_cut = TRUE) +
    scale_color_manual(values = color_map)
  ggsave(file.path(outdir, "temp/VolcanoView.png"), p1, 
         units = "in", width = 6, height = 4)
  
  
  color_map <- c("topright" = "#D01027",  
                 "none" = "#202020") 
  p2 <- ScatterView(merged_data[merged_data$LFC>0,], x = "LFC", y = "LogFDR", label = "GENE",
                    x_cut = 2, y_cut = 2, model = "volcano", top = 5 ,toplabels = gene_list, max.overlaps = Inf,
                    xlab = "LFC", ylab = "-lg(P)", display_cut = TRUE) +
    scale_color_manual(values = color_map)
  ggsave(file.path(outdir, "temp/VolcanoView_positive.png"), p2, 
         units = "in", width = 6, height = 4)
  
  color_map <- c("topleft" = "#154f7f",  
                 "none" = "#202020") 
  p3 <- ScatterView(merged_data[merged_data$LFC<0,], x = "LFC", y = "LogFDR", label = "GENE",
                    x_cut = -2, y_cut = 2, model = "volcano", top = 5 ,toplabels = gene_list, max.overlaps = Inf,
                    xlab = "LFC", ylab = "-lg(P)", display_cut = TRUE) +
    scale_color_manual(values = color_map)
  ggsave(file.path(outdir, "temp/VolcanoView_negative.png"), p3, 
         units = "in", width = 6, height = 4)
}





Volcano_View_drugz(data="CRK24-026-lfc.txt",gdata="CRK24-026_drugz.results.txt",genes_to_plot=NULL, outdir='./')










