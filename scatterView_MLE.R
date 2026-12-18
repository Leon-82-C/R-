library(ggplot2)
library(ggrepel)
library(dplyr)
library(RColorBrewer)

#' 生成 Rank View 散点图的函数
#'
#' 绘图形式仿照 RankView_rra：灰色底点 + 按基因多色高亮 Top N + theme_classic。
#'
#' @param input_file 输入 CSV 文件路径 (通常是包含 Rank 和 Diff 列的文件)
#' @param ctrl_prefix 用于过滤控制探针的前缀 (字符串, 默认 "NonTargetingControlGuideFor")
#' @param output_filename 输出图片的文件名 (字符串, 默认 "RankView_gene_diff.png")
#' @param y_col Y轴列名 (字符串, 默认 "Diff")
#' @param gene_col 基因列名 (字符串, 默认 "Gene")
#' @param top_n 标记 Top N 基因的数量 (数值, 默认 5)
#' @param y_axis_label Y轴显示的标签 (字符串, 默认 "Diff")
#' @param invert_y 是否将 Y 轴数值取反 (逻辑, 默认 FALSE). 负向筛选建议设为 TRUE,
#'                 使耗竭基因(Diff<0)翻到顶部, 曲线方向与正向筛选一致
#' @param genes_to_plot 逗号分隔的高亮基因列表 (字符串, 默认 "").
#'                      留空则按 |y_col| 降序自动取 top_n 个基因高亮
#'
#' @return 返回 ggplot 对象
plot_rank_scatter <- function(input_file,
                              ctrl_prefix = "NonTargetingControlGuideFor",
                              output_filename = "RankView_gene_diff.png",
                              y_col = "Diff",
                              gene_col = "Gene",
                              top_n = 10,
                              y_axis_label = "Diff",
                              invert_y = FALSE,
                              genes_to_plot = "") {

  # 2. 读取数据
  if (!file.exists(input_file)) {
    stop(paste("找不到文件:", input_file))
  }
  gdata <- read.csv(input_file)

  # 检查必要的列是否存在
  required_cols <- c(y_col, gene_col)
  if (!all(required_cols %in% names(gdata))) {
    stop(paste("输入文件中缺少必要的列:", paste(setdiff(required_cols, names(gdata)), collapse = ", ")))
  }

  # 3. 过滤 Control 基因
  # 使用 .data[[]] 语法确保动态列名也能正常工作
  gdata_filtered <- gdata %>%
    dplyr::filter(!startsWith(.data[[gene_col]], ctrl_prefix))

  # 3.5 可选: Y 轴取反 (负向筛选时让曲线方向与正向一致)
  if (invert_y) {
    gdata_filtered[[y_col]] <- -gdata_filtered[[y_col]]
  }

  # 4. 计算 x 轴: rank(|y|), top (|y| 最大) 靠左
  #    ties.method = "max" 使 |y| 最大者 Rank 最小 (=1), 落在最左边
  plot_data <- gdata_filtered %>%
    filter(!is.na(.data[[y_col]])) %>%
    mutate(abs_y = abs(.data[[y_col]])) %>%
    arrange(desc(abs_y)) %>%
    mutate(Rank = rank(-abs_y, ties.method = "max"))

  # 解析基因列表: 留空则自动取 |y| 前 top_n
  if (is.null(genes_to_plot) || genes_to_plot == "") {
    gene_list <- plot_data[[gene_col]][seq_len(min(top_n, nrow(plot_data)))]
  } else {
    gene_list <- unique(trimws(strsplit(genes_to_plot, ",")[[1]]))
  }

  highlight_data <- plot_data %>% filter(.data[[gene_col]] %in% gene_list)
  background_data <- plot_data %>% filter(!(.data[[gene_col]] %in% gene_list))

  # 调色板: 按基因多色 (仿照 RankView_rra 的 brewer.pal 思路)
  n_highlight <- nrow(highlight_data)
  if (n_highlight > 12) {
    color_palette <- colorRampPalette(brewer.pal(12, "Set3"))(n_highlight)
  } else {
    color_palette <- brewer.pal(max(n_highlight, 3), "Set3")
  }

  # 5. 绘图 (仿照 RankView_rra 的形式: 灰底 + 彩色高亮 + theme_classic)
  p <- ggplot() +
    # 所有普通点（灰色）
    geom_point(
      data = background_data,
      aes(x = Rank, y = .data[[y_col]]),
      color = "grey80",
      size = 1,
      alpha = 0.6
    ) +
    # 高亮点（按基因多色,右侧图例自动标注）
    geom_point(
      data = highlight_data,
      aes(x = Rank, y = .data[[y_col]], color = .data[[gene_col]]),
      size = 4
    ) +
    # 自定义颜色和图例 (图例在右侧外,跟随 gene 列名作为标题)
    scale_color_manual(
      values = color_palette,
      breaks = highlight_data[[gene_col]]
    ) +
    labs(
      x = "Genes",
      y = y_axis_label,
      color = "Gene"
    ) +
    theme_classic() +
    theme(
      legend.position = c(0.85, 0.55),
      legend.background = element_rect(fill = "white", color = "black")
    )

  # 5. 保存并返回
  ggsave(output_filename, p, units = "in", width = 8, height = 6)
  message(paste("图表已保存至:", output_filename))

  return(p)
}

# 6. 生成负向筛选 RankView 散点图
#    invert_y=TRUE 把耗竭基因(Diff<0)翻至顶部, 曲线方向与正向一致
plot_rank_scatter(
  input_file      = "E:/work/report_HTML_MLE/MAGeCKFlute_CRK25-258-MLE-2/MLE/diff_result_negative.csv",
  output_filename = "E:/work/report_HTML_MLE/MAGeCKFlute_CRK25-258-MLE-2/MLE/RankView_gene_diff_negative.png",
  y_axis_label   = "negative Diff",
  invert_y       = TRUE
)

# 7. 生成正向筛选 RankView 散点图
plot_rank_scatter(
  input_file      = "E:/work/report_HTML_MLE/MAGeCKFlute_CRK25-258-MLE-2/MLE/diff_result_positive.csv",
  output_filename = "E:/work/report_HTML_MLE/MAGeCKFlute_CRK25-258-MLE-2/MLE/RankView_gene_diff_positive.png",
  y_axis_label   = "Positive Diff"
)
