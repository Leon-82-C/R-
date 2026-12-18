library(MAGeCKFlute)
library(ggplot2)

Volcano_View_rra <- function(genes_to_plot, outdir) {
  gene_list <- strsplit(genes_to_plot, ",")[[1]]
  
  gdata <- read.csv(file.path(outdir, "processed_data.csv"))
  cutoff <- c(-2,2)
  
  color_map <- c("topright" = "#D01027",  
                 "topleft" = "#154f7f",    
                 "none" = "#202020")      
  
  p1 <- ScatterView(gdata, x = "logFC", y = "LogFDR", label = "Symbol",
                    x_cut = cutoff, y_cut = 2, model = "volcano", toplabels = gene_list, max.overlaps = 50,
                    xlab = "LFC", ylab = "-lg(P)", display_cut = TRUE) +
                    scale_color_manual(values = color_map)
  ggsave(file.path(outdir, "temp/VolcanoView.png"), p1, 
         units = "in", width = 6, height = 4)
  
  
  color_map <- c("topright" = "#D01027",  
                 "none" = "#202020") 
  p2 <- ScatterView(gdata[gdata$logFC>0,], x = "logFC", y = "LogFDR", label = "Symbol",
                    x_cut = 2, y_cut = 2, model = "volcano", toplabels = gene_list, max.overlaps = 50,
                    xlab = "LFC", ylab = "-lg(P)", display_cut = TRUE) +
    scale_color_manual(values = color_map)
  ggsave(file.path(outdir, "temp/VolcanoView_positive.png"), p2, 
         units = "in", width = 6, height = 4)
  
  color_map <- c("topleft" = "#154f7f",  
                 "none" = "#202020") 
  p3 <- ScatterView(gdata[gdata$logFC<0,], x = "logFC", y = "LogFDR", label = "Symbol",
                    x_cut = -2, y_cut = 2, model = "volcano", toplabels = gene_list, max.overlaps = 50,
                    xlab = "LFC", ylab = "-lg(P)", display_cut = TRUE) +
    scale_color_manual(values = color_map)
  ggsave(file.path(outdir, "temp/VolcanoView_negative.png"), p3, 
         units = "in", width = 6, height = 4)
}