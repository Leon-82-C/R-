library(ggplot2)
library(ggrepel)
library(reshape2)
library(dplyr)
source("GSEAview.R")



# ===================================================================
#                    PART I: 参数和文件路径设置
# ===================================================================
count_file <- "CRK25-139-2.count.csv"
gene_summary_file <- "CRK25-139-2.gene_summary.txt"
control_prefix <- "^NonTargetingControlGuideForHuman"

# ---- 可调整的火山图阈值 ----
LFC_THRESHOLD <- 4
FDR_THRESHOLD <- 0.01

# ===================================================================
#                   PART II: 可视化功能函数定义
# ===================================================================

# ===================================================================
#           >>>>>> 改造后的读数分布图函数 <<<<<<
# ===================================================================
#' @title 只绘制对照基因的读数分布箱线图
#' @param count_df 原始计数数据框.
#' @param prefix 用于识别对照基因的字符串前缀.
#' @return 一个ggplot对象.
plot_control_gene_distribution <- function(count_df, prefix) {
  message("正在筛选并生成【对照基因】的读数分布图...")
  
  # 1. 只筛选出对照基因
  control_counts_df <- count_df %>%
    filter(grepl(prefix, Gene, ignore.case = TRUE))
  
  # 2. 检查是否找到了对照基因
  if(nrow(control_counts_df) == 0){
    warning("在数据中未找到任何匹配的对照基因，跳过此图的绘制。")
    return(NULL) # 返回一个空的图对象
  }
  
  # 3. 忽略'Sequence'列, 并将宽数据转为长数据
  count_long <- control_counts_df %>%
    select(-any_of("Sequence")) %>%
    reshape2::melt(
      id.vars = c("sgRNA", "Gene"),
      variable.name = "Sample",
      value.name = "Count"
    )
  
  count_long$Count <- as.numeric(count_long$Count)
  
  # 4. 绘图
  p <- ggplot(count_long, aes(x = Sample, y = log2(Count + 1), fill = Sample)) +
    geom_boxplot() +
    labs(
      title = "Read Count Distribution of Control Genes", # 更新标题
      x = "Sample",
      y = "Log2(Read Count + 1)"
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  
  return(p)
}


# (火山图函数 plot_volcano_final 保持不变)
plot_volcano_final <- function(mageck_res_df) {
  message("正在生成最终版火山图...")
  res_df <- mageck_res_df %>%
    mutate(
      color_group = case_when(
        is_control == TRUE ~ "Nontargeting",
        TRUE ~ "None"
      )
    )

  color_map <- c("None" = "grey", "Nontargeting" = "#E69F00")
  
  p <- ggplot(data = res_df, aes(x = logFC, y = -log10(FDR), col = color_group)) +
    geom_point(alpha = 0.6, size = 1.5) +
    scale_color_manual(values = color_map, name = "Gene Group") +
    geom_vline(xintercept = c(-LFC_THRESHOLD, LFC_THRESHOLD), col = "black", linetype = 'dashed') +
    geom_hline(yintercept = -log10(FDR_THRESHOLD), col = "black", linetype = 'dashed') +
    labs(x = "Log2 Fold Change", y = "-Log10(FDR)") +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "top")
  
  return(p)
}


# ===================================================================
#                        PART III: 主执行流程
# ===================================================================

# 1. 绘制【对照基因】的读数分布图
raw_counts_df <- read.csv(count_file, check.names = FALSE)
# 调用新的、只绘制对照基因的函数
p1 <- plot_control_gene_distribution(raw_counts_df, control_prefix)
# 只有在成功生成图像时才保存
if(!is.null(p1)){
  ggsave("control_genes_read_distribution.png", plot = p1, width = 8, height = 6, dpi = 300)
  message("已生成【对照基因】的读数分布图: control_genes_read_distribution.png")
}


# 2. 绘制火山图
if(file.exists(gene_summary_file)) {
  message(paste("正在使用您指定的 'ReadRRA2' 函数读取", gene_summary_file, "..."))
  gdata <- ReadRRA2(gene_summary_file)
  
  # 根据您的数据结构创建LFC列
  if(all(c("pos.lfc", "neg.lfc") %in% colnames(gdata))){
    gdata <- gdata %>% mutate(LFC = ifelse(abs(neg.lfc) > abs(pos.lfc), neg.lfc, pos.lfc))
  }
  
  # 重命名fdr列
  if("fdr" %in% colnames(gdata) & !"FDR" %in% colnames(gdata)){
    gdata <- gdata %>% rename(FDR = fdr)
  }
  
  gdata$is_control <- grepl(control_prefix, gdata$id)
  
  # 绘制火山图
  if(all(c("logFC", "FDR") %in% colnames(gdata))){
    p_volcano <- plot_volcano_final(gdata)
    ggsave("volcano_plot_final.png", plot = p_volcano, width = 8, height = 7, dpi = 300)
    message("已成功生成最终版火山图: volcano_plot_final.png")
  } else{
    warning("警告: 最终的数据框中仍缺少'LFC'或'FDR'列。跳过火山图的绘制。")
  }
  
} else {
  warning(paste("警告: 主执行流程未找到 '", gene_summary_file, "'。请先运行mageck test命令。"))
}