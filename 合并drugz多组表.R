
library(readr)
library(dplyr)

df_t <- read_csv("results_T_pro.csv")
df_c <- read_csv("results_ctrl_pro.csv")

# 2. 为每个数据框选择并重命名列
# 我们只选择 GENE 和 normZ 列，并立刻重命名 normZ
df_t_subset <- df_t %>%
  select(GENE, normZ_T = normZ)

df_c_subset <- df_c %>%
  select(GENE, normZ_C = normZ)

# 3. 使用 full_join (相当于 outer merge) 按 "GENE" 列合并两个数据框
merged_df <- full_join(df_t_subset, df_c_subset, by = "GENE")

# 4. (可选) 将合并后的数据框保存到新的CSV文件
write.csv(merged_df, "merged_normZ.csv", row.names = FALSE)
