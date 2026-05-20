library(pheatmap)

count_data <- read.csv("CRK25-181.count - 副本.csv") 
count_numeric <- count_data[, sapply(count_data, is.numeric)]
cor_matrix <- cor(count_numeric, method = "pearson")


user_colors <- c("#ffdec4", "#d01027") 
color_func <- colorRampPalette(user_colors)
color_palette <- color_func(100)

off_diagonal_values <- cor_matrix[lower.tri(cor_matrix)]
min_val <- min(off_diagonal_values, na.rm = TRUE)
max_val <- 1.0 

if (min_val >= max_val) {
  min_val <- max_val - 1e-9 
}

color_breaks <- seq(min_val, max_val, length.out = 101)

ph_temp <- pheatmap(cor_matrix, silent = TRUE)
row_tree <- ph_temp$tree_row
row_order <- ph_temp$tree_row$order
matrix_cols_ordered <- cor_matrix[, row_order]

p1<-pheatmap(matrix_cols_ordered,
         color = color_palette,
         breaks = color_breaks, 
         cluster_rows = row_tree,      
         cluster_cols = FALSE,         
         legend = TRUE,                
         display_numbers = TRUE,
         fontsize_number = 8)

write.csv(cor_matrix,"correlation.csv")
ggsave('correlation.png', p1)
ggsave('correlation.pdf', p1)