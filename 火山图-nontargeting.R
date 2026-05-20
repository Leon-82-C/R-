gdata = ReadRRA2("CRK25-054-5.gene_summary.txt")

gdata$LogFDR = -log10(gdata$FDR)

gdata$color_group <- "none" 
gdata$color_group[gdata$logFC > cutoff[2] & gdata$FDR < fdr_cutoff] <- "topright"
gdata$color_group[gdata$logFC < cutoff[1] & gdata$FDR < fdr_cutoff] <- "topleft"
gdata$color_group[grepl("NonTargeting", gdata$id, fixed = TRUE)] <- "nontargeting" 


gdata$label_for_plot <- gdata$id
gdata$label_for_plot[gdata$color_group == "nontargeting"] <- ""

color_map_new <- c("topright" = "#D01027",
                   "topleft" = "#154f7f",
                   "none" = "#202020",
                   "nontargeting" = "yellow")

p1 <- ScatterView(gdata, x = "logFC", y = "LogFDR",
                  label = "label_for_plot",       
                  color = "color_group",          
                  x_cut = cutoff, y_cut = 2, model = "volcano", top = top, max.overlaps = 50,
                  xlab = "LFC", ylab = "-lg(P)", display_cut = TRUE) +
  scale_color_manual(values = color_map_new) + 
  theme(legend.position = "none")

ggsave('CRK25-054-5.PNG', plot = p1, width = 8, height = 7, dpi = 300)