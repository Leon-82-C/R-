library(pheatmap)

count_data <- read.csv("DMS24-044.count.csv", row.names = 1)
count_numeric <- count_data[, sapply(count_data, is.numeric)]

cor_matrix <- cor(count_numeric, method = "pearson")

breaks <- seq(0.1, 1, length.out = 100)
colors <- colorRampPalette(c("white", "#D01027"))(length(breaks))

pheatmap(cor_matrix,
         color = colors,
         breaks = breaks,
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         legend = TRUE,
         legend_breaks = seq(0.1, 1, 0.2),
         legend_labels = sprintf("%.1f", seq(0.1, 1, 0.2)),
         main = "Heatmap",
         fontsize = 12)
