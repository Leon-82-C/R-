group_names <- c("FS", "Ctrl")

count <- read.csv("CRK25-145.count.csv", row.names = 1)


for (group in group_names) {
  
  sample_columns <- count[, grep(group, colnames(count), fixed = TRUE)]

  if (ncol(sample_columns) < 2) {
    cat(sprintf("未能分析 '%s' 组：在文件中找到的样本数少于2。\n", group))
    cat("-----------------------------------------------\n\n")
    next # 跳过当前循环，继续处理下一个组
  }
  
  cor_matrix <- cor(sample_columns, method = "pearson")

  correlation_values <- cor_matrix[lower.tri(cor_matrix)]
  
  # --- 打印结果 ---
  cat(sprintf(">>> %s 组的 %d 个相关系数值:\n", group, length(correlation_values)))
  print(round(correlation_values, 6)) 
  cat("-----------------------------------------------\n\n")
  
}
