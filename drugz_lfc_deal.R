library(dplyr)


input_filepath <- "CRK25-035-lfc.txt"

raw_data <- read.table(input_filepath)

# 3. 移除空白行
cleaned_data <- raw_data[rowSums(is.na(raw_data)) != ncol(raw_data), ]

# 4. 计算 LFC 并格式化表格
processed_for_sgRNAView <- cleaned_data %>%
  rowwise() %>%
  mutate(
    LFC = mean(c_across(starts_with("fc")), na.rm = TRUE)
  ) %>%
  ungroup() %>%
  select(
    GENE = GENE,
    LFC
  )

output_filepath <- "lfc_for_sgRNAView1.txt"
write.table(processed_for_sgRNAView, 
            output_filepath, 
            sep = "\t", 
            row.names = FALSE, 
            quote = FALSE)
