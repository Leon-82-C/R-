# 1. 读取CSV文件
data <- read.csv("results_ctrl.csv")

# 2. 将数据按 normZ 分为两个表 (normZ <= 0 和 normZ > 0)
neg_data <- data[data$normZ <= 0, ]
pos_data <- data[data$normZ > 0, ]

# 3. 处理 neg_data (_synth)
# 3.1. 删除以 "_supp" 结尾的列
neg_data_processed <- neg_data[, !grepl("_supp$", names(neg_data))]
# 3.2. 将列名中的 "_synth" 后缀移除
names(neg_data_processed) <- sub("_synth$", "", names(neg_data_processed))


# 4. 处理 pos_data (_supp)
# 4.1. 删除以 "_synth" 结尾的列
pos_data_processed <- pos_data[, !grepl("_synth$", names(pos_data))]
# 4.2. 将列名中的 "_supp" 后缀移除
names(pos_data_processed) <- sub("_supp$", "", names(pos_data_processed))


# 5. 将两个处理后的表重新合并
# 注意：合并前，两个表的列名必须完全一致
final_data <- rbind(neg_data_processed, pos_data_processed)


# 6. (可选) 将最终合并的表保存为新的CSV文件
write.csv(final_data, "results_ctrl_pro.csv", row.names = FALSE)


