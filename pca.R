
df <- read.csv("CRK24-127-IC20.count.csv")
count_data <- df %>% 
  #dplyr::select("Ctrl.1","Ctrl.2","Ctrl.3","EPIC.1230.FS1","EPIC.1230.FS2","EPIC.1230.FS3") %>%
  dplyr::select("IC20.ctrl1","IC20.ctrl2","IC20.FS1","IC20.FS2") %>%
  filter(rowSums(.) > 0)

log_counts <- log10(count_data + 1)
t_data <- t(log_counts)

# 找出方差不为0的列
non_zero_var_cols <- apply(t_data, 2, var) != 0

# 只保留方差不为0的列
t_data_filtered <- t_data[, non_zero_var_cols]

pca_result <- prcomp(t_data_filtered, scale. = TRUE)
#pca_result <- prcomp(t_data, scale. = TRUE)



pca_df <- data.frame(
  PC1 = pca_result$x[,1],
  PC2 = pca_result$x[,2],
  Sample = rownames(t_data)
)


p2<-ggplot(pca_df, aes(x = PC1, y = PC2, color = Sample)) +
  geom_point(size = 5) +
  geom_text(aes(label = Sample), hjust = 0.5, vjust = -1, show.legend = FALSE) +
  labs(
    x = 'PC1',
    y = 'PC2',
    title = "PCA"
  ) +
  theme_bw() +
  scale_color_manual(values = c("#E69F00", "#56B4E9","#D01027","#011999","#DAD895","#FF68DD")) +
  theme(plot.title = element_text(hjust = 0.5))
p2


ggsave('pca1.png',p2)
