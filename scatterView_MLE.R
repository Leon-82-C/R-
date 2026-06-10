library(ggplot2)
library(ggrepel)
library(dplyr)
library(MAGeCKFlute) # 确保加载了 MAGeCKFlute

#' 生成 Rank View 散点图的函数
#'
#' @param input_file 输入 CSV 文件路径 (通常是包含 Rank 和 Diff 列的文件)
#' @param ctrl_prefix 用于过滤控制探针的前缀 (字符串, 默认 "NonTargetingControlGuideFor")
#' @param output_filename 输出图片的文件名 (字符串, 默认 "RankView_gene_diff.png")
#' @param x_col X轴列名 (字符串, 默认 "Rank")
#' @param y_col Y轴列名 (字符串, 默认 "Diff")
#' @param gene_col 基因列名 (字符串, 默认 "Gene")
#' @param top_n 标记 Top N 基因的数量 (数值, 默认 5)
#' @param y_axis_label Y轴显示的标签 (字符串, 默认 "Diff")
#'
#' @return 返回 ggplot 对象
plot_rank_scatter <- function(input_file, 
                              ctrl_prefix = "NonTargetingControlGuideFor", 
                              output_filename = "RankView_gene_diff.png",
                              x_col = "Rank", 
                              y_col = "Diff", 
                              gene_col = "Gene",
                              top_n = 5,
                              y_axis_label = "Diff") {
  
  # 2. 读取数据
  if (!file.exists(input_file)) {
    stop(paste("找不到文件:", input_file))
  }
  gdata <- read.csv(input_file)
  
  # 检查必要的列是否存在
  required_cols <- c(x_col, y_col, gene_col)
  if (!all(required_cols %in% names(gdata))) {
    stop(paste("输入文件中缺少必要的列:", paste(setdiff(required_cols, names(gdata)), collapse = ", ")))
  }

  
  # 3. 过滤 Control 基因
  # 使用 .data[[]] 语法确保动态列名也能正常工作
  gdata_filtered <- gdata %>%
    dplyr::filter(!startsWith(.data[[gene_col]], ctrl_prefix))
  
  # 4. 绘图
  # ScatterView 的 x, y, label 参数接受的是字符串形式的列名
  p2 <- ScatterView(
    data = gdata_filtered, 
    x = x_col, 
    y = y_col, 
    label = gene_col, 
    top = top_n, 
    max.overlaps = Inf,
    auto_cut_y = TRUE, 
    ylab = y_axis_label, 
    groups = c("top", "bottom"), 
    group_col = c("#D01027", "#011999")
  ) +
    theme(panel.grid = element_blank())
  
  # 5. 保存并返回
  ggsave(output_filename, p2, units = "in", width = 8, height = 6)
  message(paste("图表已保存至:", output_filename))
  
  return(p2)
}

plot_rank_scatter("diff_result.csv",ctrl_prefix = "NonTargetingControlGuideFor")
