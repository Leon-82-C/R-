library(ggplot2)
library(ggrepel)
library(dplyr)
library(MAGeCKFlute)

# ===================================================================
# 1. 核心绘图函数 (基于你的修改版 SquareView_label)
# ===================================================================
SquareView_label <- function(df, ctrlname = "Control", treatname = "Treatment", 
                             label = 0, label.top = TRUE, top = 5, genelist = c(), x_cut = NULL, 
                             y_cut = NULL, slope = 1, intercept = NULL, auto_cut = FALSE, 
                             auto_cut_x = auto_cut, auto_cut_y = auto_cut, auto_cut_diag = auto_cut, 
                             groups = c("midleft", "topcenter", "midright", "bottomcenter"), 
                             groupnames = paste0("Group", 1:length(groups)), legend.position = "none", 
                             main = NULL, filename = NULL, width = 6, height = 4, ...) {
  
  requireNamespace("ggrepel", quietly = TRUE) || stop("need ggrepel package")
  
  # 数据准备
  if (!all(c(ctrlname, treatname) %in% colnames(df))) {
    stop(paste("列名不匹配: 找不到", ctrlname, "或", treatname))
  }
  
  if (label == 0) df$Gene = rownames(df) else df$Gene = df[, label]
  df$x = rowMeans(df[, ctrlname, drop = FALSE])
  df$y = rowMeans(df[, treatname, drop = FALSE])
  df$diff = df$y - df$x
  
  # 自动计算阈值 (Cutoff)
  if (length(x_cut) == 0) x_cut = c(-CutoffCalling(df$x, 2), CutoffCalling(df$x, 2))
  if (length(y_cut) == 0) y_cut = c(-CutoffCalling(df$y, 2), CutoffCalling(df$y, 2))
  if (length(intercept) == 0) intercept = c(-CutoffCalling(df$y - slope * df$x, 2), CutoffCalling(df$y - slope * df$x, 2))
  
  if (length(x_cut) == 1) x_cut = sort(c(-x_cut, x_cut))
  if (length(y_cut) == 1) y_cut = sort(c(-y_cut, y_cut))
  if (length(intercept) == 1) intercept = sort(c(-intercept, intercept))
  
  if (auto_cut_x) x_cut = c(-CutoffCalling(df$x, auto_cut_x), CutoffCalling(df$x, auto_cut_x))
  if (auto_cut_y) y_cut = c(-CutoffCalling(df$y, auto_cut_y), CutoffCalling(df$y, auto_cut_y))
  if (auto_cut_diag) intercept = c(-CutoffCalling(df$y - slope * df$x, auto_cut_diag), CutoffCalling(df$y - slope * df$x, auto_cut_diag))
  
  # 分组逻辑
  y_min = df$x + intercept[1]
  y_max = df$x + intercept[2]
  idx0 = df$y < y_max & df$y > y_min
  df$group = "Others"
  idx1 = df$x < x_cut[1]
  idx2 = df$x > x_cut[2]
  idx3 = df$y < y_cut[1]
  idx4 = df$y > y_cut[2]
  
  df$group[idx1 & idx3] = "bottomleft"
  df$group[idx1 & idx4] = "topleft"
  df$group[idx2 & idx3] = "bottomright"
  df$group[idx2 & idx4] = "topright"
  df$group[!idx1 & !idx2 & idx3] = "bottomcenter"
  df$group[!idx1 & !idx2 & idx4] = "topcenter"
  df$group[!idx3 & !idx4 & idx1] = "midleft"
  df$group[!idx3 & !idx4 & idx2] = "midright"
  df$group[!(df$group %in% groups)] = "Others"
  df$group[idx0] = "Others"
  
  # 颜色定义
  mycolour = c("#377eb8", "#ff7f00", "#a65628", "#4daf4a", 
               "#005CB7", "#e41a1c", "#984ea3", "#f781bf", "gray80")
  names(mycolour) = c("topleft", "topcenter", "topright", 
                      "midleft", "midright", "bottomleft", "bottomcenter", 
                      "bottomright", "Others")
  names(groupnames) = groups
  
  # 排名逻辑 (用于选出 Top N)
  df$text = df$Gene
  df$rank = top + 1
  
  # 针对不同区域定义不同的排序规则
  if("topleft" %in% unique(df$group)) df$rank[df$group == "topleft"] = rank((df$x - df$y)[df$group == "topleft"])
  if("topcenter" %in% unique(df$group)) df$rank[df$group == "topcenter"] = rank(-df$y[df$group == "topcenter"])
  if("topright" %in% unique(df$group)) df$rank[df$group == "topright"] = rank((-df$x - df$y)[df$group == "topright"])
  if("midleft" %in% unique(df$group)) df$rank[df$group == "midleft"] = rank((df$x)[df$group == "midleft"])
  if("midright" %in% unique(df$group)) df$rank[df$group == "midright"] = rank((-df$x)[df$group == "midright"])
  if("bottomleft" %in% unique(df$group)) df$rank[df$group == "bottomleft"] = rank((df$x + df$y)[df$group == "bottomleft"])
  if("bottomcenter" %in% unique(df$group)) df$rank[df$group == "bottomcenter"] = rank(df$y[df$group == "bottomcenter"])
  if("bottomright" %in% unique(df$group)) df$rank[df$group == "bottomright"] = rank((df$y - df$x)[df$group == "bottomright"])
  
  df$text[df$rank > top & !(df$Gene %in% genelist)] = NA
  df$group = factor(df$group, levels = c(groups, "Others"))
  
  # 绘图部分
  gg = df
  label_gg = gg[!is.na(gg$text), ]
  
  p = ggplot(gg, aes_string(x = "x", y = "y", colour = "group")) +
    geom_jitter(size = 1, alpha = 0.8) +
    scale_color_manual(values = mycolour, labels = groupnames) +
    geom_vline(xintercept = x_cut[2], linetype = "dotted") +
    geom_vline(xintercept = x_cut[1], linetype = "dotted") +
    geom_hline(yintercept = y_cut[2], linetype = "dotted") +
    geom_hline(yintercept = y_cut[1], linetype = "dotted")
  
  if (!all(intercept == 0)) {
    p = p + geom_abline(slope = 1, intercept = intercept, linetype = "dotted")
  }
  
  p = p + labs(x = ctrlname, y = treatname, title = main)
  
  if (label.top) {
    # 你的核心修改：标签颜色映射到 group
    p = p + ggrepel::geom_text_repel(aes_string(x = "x", y = "y", label = "Gene", colour = "group"), 
                                     data = label_gg, show.legend = FALSE)
  }
  
  # 添加区域计数注释 (Annotate counts)
  count_func <- function(grp, x_pos, y_pos, hj, vj) {
    if (grp %in% groups) {
      annotate("text", color = "red", x = x_pos, y = y_pos, vjust = vj, hjust = hj, label = sum(df$group == grp))
    }
  }
  
  # 简单的坐标界限用于放置注释
  max_y = max(gg$y, na.rm=TRUE); min_y = min(gg$y, na.rm=TRUE)
  max_x = max(gg$x, na.rm=TRUE); min_x = min(gg$x, na.rm=TRUE)
  
  p = p + count_func("topleft", x_cut[1], max_y, 3, 0) +
    count_func("topcenter", 0, max_y, 0, 0) +
    count_func("topright", x_cut[2], max_y, -3, 0) +
    count_func("midleft", min_x, 0, -1, 0) +
    count_func("midright", max_x, 0, 1, 0) +
    count_func("bottomleft", x_cut[1], min_y, 3, 0) +
    count_func("bottomcenter", 0, min_y, 0, 0) +
    count_func("bottomright", x_cut[2], min_y, -3, 0)
  
  p = p + theme_bw(base_size = 14) +
    theme(legend.key = element_rect(fill = "transparent"),
          plot.title = element_text(hjust = 0.5),
          legend.title = element_blank(),
          legend.position = legend.position)
  
  return(p)
}


# ===================================================================
# 2. 封装的主调用函数
# ===================================================================
#' 生成九宫格图并保存
#'
#' @param input_file 输入CSV文件路径
#' @param treat_col 实验组列名 (Y轴, e.g., "Treat1.beta")
#' @param ctrl_col 对照组列名 (X轴, e.g., "Treat2.beta")
#' @param gene_col 基因ID列名 (默认 "Gene")
#' @param output_filename 输出图片文件名
#' @param top_n 每个区域标记前N个基因
#' @param auto_cut 是否自动计算分割线 (默认 TRUE)
#'
#' @return ggplot对象
plot_nine_square <- function(input_file, treat_col, ctrl_col, 
                             gene_col = "Gene", 
                             output_filename = "nine_square_plot.png",
                             top_n = 5,
                             auto_cut = TRUE) {
  
  # 1. 读取数据
  if (!file.exists(input_file)) {
    stop(paste("找不到文件:", input_file))
  }
  gene_data <- read.csv(input_file)
  
  # 2. 准备标题和标签
  # 从列名中提取简短的组名用于标题 (去除 .beta 后缀如果存在)
  clean_treat <- gsub("\\.beta$", "", treat_col)
  clean_ctrl <- gsub("\\.beta$", "", ctrl_col)
  main_title <- paste0(clean_treat, ' VS ', clean_ctrl)
  
  # 3. 调用核心绘图函数
  message("正在生成九宫格图...")
  
  # 注意：SquareView_label 内部需要 df 包含实际的列名
  p_final <- SquareView_label(
    df = gene_data,
    ctrlname = ctrl_col,  
    treatname = treat_col,
    label = gene_col,
    main = main_title,
    auto_cut = auto_cut,
    top = top_n,
    max.overlaps = 500
  ) + 
    labs(
      x = paste0("Ctrl_Beta-Score (", clean_ctrl, ")"),
      y = paste0("Treat_Beta-Score (", clean_treat, ")")
    )
  
  # 4. 保存文件
  ggsave(output_filename, plot = p_final, width = 8, height = 7, dpi = 300)
  message(paste("图表已保存至:", output_filename))
  
  return(p_final)
}


plot_nine_square("diff_result.csv","I7.beta","N7.beta",auto_cut = FALSE)
