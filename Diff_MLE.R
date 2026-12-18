library(dplyr)

#' 处理基因差异分析并生成排名文件的函数
#'
#' @param input_file 输入 CSV 文件的路径 (字符串)
#' @param group1_col 第一组数据的列名 (字符串, e.g., "Treat1.beta")
#' @param group2_col 第二组数据的列名 (字符串, e.g., "Treat2.beta")
#' @param output_prefix 输出文件名的前缀 (字符串, 默认为 "diff_result")
#' @param gene_col 基因ID的列名 (字符串, 默认为 "Gene")
#'
#' @return 无返回值 (将直接生成三个 CSV 文件)
process_gene_diff <- function(input_file, group1_col, group2_col, output_prefix = "diff_result", gene_col = "Gene") {
  
  # 1. 读取数据
  if (!file.exists(input_file)) {
    stop(paste("找不到文件:", input_file))
  }
  gene_summary_data <- read.csv(input_file)
  
  # 检查列名是否存在
  required_cols <- c(gene_col, group1_col, group2_col)
  missing_cols <- setdiff(required_cols, names(gene_summary_data))
  if (length(missing_cols) > 0) {
    stop(paste("输入文件中缺少以下列:", paste(missing_cols, collapse = ", ")))
  }
  
  # ===================================================================
  # 计算步骤: 生成差异文件并添加全局排名
  # ===================================================================
  
  # 使用 .data[[string]] 来引用动态列名
  diff_data_calculated <- gene_summary_data %>%
    # 步骤 a: 计算差值 (Group1 - Group2)
    mutate(Diff = .data[[group1_col]] - .data[[group2_col]]) %>%
    
    # 步骤 b: 按 Diff 列升序排序
    arrange(Diff) %>%
    
    # 步骤 c: 添加全局 Rank 列
    mutate(Rank = row_number()) %>%
    
    # 步骤 d: 选择并按最终顺序排列各列
    dplyr::select(all_of(gene_col), all_of(group1_col), all_of(group2_col), Diff, Rank)
  
  # 保存带有【全局排名】的完整差异文件
  global_filename <- paste0(output_prefix, ".csv")
  write.csv(diff_data_calculated, global_filename, row.names = FALSE)
  message(paste("已保存全局文件:", global_filename))
  
  # ===================================================================
  # 分割子集并生成【独立排名】
  # ===================================================================
  
  # 1. 创建 negative 子集并【重新独立排名】(Diff < 0)
  negative_diff <- diff_data_calculated %>%
    filter(Diff < 0) %>%
    # 保持原有排序 (Diff 越小越靠前)，重新生成 Rank
    mutate(Rank = row_number())
  
  neg_filename <- paste0(output_prefix, "_negative.csv")
  write.csv(negative_diff, neg_filename, row.names = FALSE)
  message(paste("已保存负值子集:", neg_filename))
  
  # 2. 创建 positive 子集并【重新独立排名】(Diff >= 0)
  positive_diff <- diff_data_calculated %>%
    filter(Diff >= 0) %>%
    # 正值通常需要按 Diff 降序排列 (Diff 越大越靠前)
    arrange(desc(Diff)) %>%
    mutate(Rank = row_number())
  
  pos_filename <- paste0(output_prefix, "_positive.csv")
  write.csv(positive_diff, pos_filename, row.names = FALSE)
  message(paste("已保存正值子集:", pos_filename))
}

process_gene_diff("CRK26-220-1.gene_summary.csv","X118RT6.15_FS.beta","X118con6.9_ctrl.beta")
