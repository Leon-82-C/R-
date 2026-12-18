# KEGG通路富集可视化
library(ggrepel)
library(scales)

KEGGview <- function(data, file) {
  top <- 10
  if (nrow(data) < 10) {
    top <- nrow(data)
  }
  ### 气泡图
  p <- ggplot(data[1:top,], aes(y = Description, x = pvalue)) +
    geom_point(aes(size = Count, color = p.adjust)) +
    scale_color_gradient(low = "#D01027", high = "#F68E5A") +
    labs(x = "pvalue", y = "Pathways") +
    theme_bw()
  ggsave(filename = file, plot = p, units = "in", width = 6, height = 4)
  #ggsave(filename = "KEGG.png", plot = p, units = "in", width = 6, height = 4)
}

GOview <- function(bp, cc, mf, file) {
  options(scipen = -2)
  number <- 5
  go_enrich_pos <- data.frame(ID = c(bp[1:5,]$ID, cc[1:5,]$ID, mf[1:5,]$ID),
                              Description = c(bp[1:5,]$Description, cc[1:5,]$Description, mf[1:5,]$Description),
                              GeneNumber = c(bp[1:5,]$Count, cc[1:5,]$Count, mf[1:5,]$Count),
                              pvalue = c(signif(bp[1:5,]$pvalue, 2), signif(cc[1:5,]$pvalue, 2), signif(mf[1:5,]$pvalue, 2)),
                              type = factor(c(rep("biological process", 5),
                                              rep("cellular component", 5),
                                              rep("molecular function", 5)),
                                            levels = c("biological process", "cellular component", "molecular function")))
  for (i in 1:nrow(go_enrich_pos)) {
    description_splite = strsplit(go_enrich_pos$Description[i], split = " ")
    description_collapse = paste(description_splite[[1]][1:5], collapse = " ")
    go_enrich_pos$Description[i] = description_collapse
  }
  go_enrich_pos$Description = gsub("NA", "", go_enrich_pos$Description)

  # 柱状图
  cols <- c("#D01027", "#F68E5A", "#656B71")
  p <- ggplot(data = go_enrich_pos, aes(x = Description, y = GeneNumber, fill = type)) +
    geom_bar(stat = "identity", width = 0.8) +
    scale_fill_manual(values = cols) +
    coord_flip() +
    labs(x = "GO term", y = "Gene Number") +
    # geom_text(data = go_enrich_pos, aes(x=Description, label=paste0("p=",pvalue)),  hjust = "inward")+
    theme_bw()


  ggsave(file, p, width = 8, height = 4)
  #ggsave("GO.png", p, width = 8, height = 4)
}


ReadRRA3 <- function(gene_summary)
{
  if (is.null(dim(gene_summary))) {
    gene_summary = read.table(file = gene_summary, sep = "\t",
                              header = TRUE, quote = "", comment.char = "", check.names = FALSE,
                              stringsAsFactors = FALSE)
  }
  if (all(c("id", "Score", "p-value") %in% colnames(gene_summary))) {
    dd = as.data.frame(gene_summary[, c("id", "Score", "p-value")],
                       stringsAsFactors = FALSE)
    dd$id = as.character(dd$id)
    return(dd)
  }
  gene_summary = gene_summary[, c(1, 3, 9, 8, 14, 4, 10)]
  colnames(gene_summary) = c("id", "negscore", "poscore", "neglfc",
                             "poslfc", "negp", "posp")
  dd = gene_summary

  dd$LFC = dd$poslfc
  dd$LFC[abs(dd$neglfc) > dd$poslfc] = dd$neglfc[abs(dd$neglfc) > dd$poslfc]

  idx_neg = dd$negscore < dd$poscore
  dd$Score = apply(-log10(dd[, 2:3]), 1, max)
  dd$Score[idx_neg] = -dd$Score[idx_neg]
  dd$FDR = dd$posp
  dd$FDR[idx_neg] = dd$negp[idx_neg]
  dd = dd[, c("id", "Score", "LFC", "FDR")]

  colnames(dd) = c("id", "Score", "logFC", "FDR")
  dd$id = as.character(dd$id)
  return(dd)
}


ReadRRA2 <- function(gene_summary, score = c("lfc", "rra")[1])
{
  if (is.null(dim(gene_summary))) {
    gene_summary = read.table(file = gene_summary, sep = "\t",
                              header = TRUE, quote = "", comment.char = "", check.names = FALSE,
                              stringsAsFactors = FALSE)
  }
  if (all(c("id", "Score", "p-value") %in% colnames(gene_summary))) {
    dd = as.data.frame(gene_summary[, c("id", "Score", "p-value")],
                       stringsAsFactors = FALSE)
    dd$id = as.character(dd$id)
    return(dd)
  }
  gene_summary = gene_summary[, c(1, 3, 9, 8, 14, 4, 10)]
  colnames(gene_summary) = c("id", "negscore", "poscore", "neglfc",
                             "poslfc", "negfdr", "posfdr")
  dd = gene_summary
  if ("lfc" %in% tolower(score)) {
    dd$LFC = dd$poslfc
    dd$FDR = dd$posfdr
    dd$LFC[abs(dd$neglfc) > dd$poslfc] = dd$neglfc[abs(dd$neglfc) >
                                                     dd$poslfc]
    dd$FDR[abs(dd$neglfc) > dd$poslfc] = dd$negfdr[abs(dd$neglfc) >
                                                     dd$poslfc]
    dd = dd[, c("id", "LFC", "FDR", "negscore", "poscore")]
  }
  else if ("rra" %in% tolower(score)) {
    idx_neg = dd$negscore < dd$poscore
    dd$LFC = apply(-log10(dd[, 2:3]), 1, max)
    dd$LFC[idx_neg] = -dd$LFC[idx_neg]
    dd$FDR = dd$posfdr
    dd$FDR[idx_neg] = dd$negfdr[idx_neg]
    dd = dd[, c("id", "LFC", "FDR", "negscore", "poscore")]
  }
  colnames(dd) = c("id", "logFC", "FDR", "negscore", "poscore")
  dd$id = as.character(dd$id)
  return(dd)
}


RankView_rra_score <- function(gdata, rank) {
  library(ggrepel)
  library(RColorBrewer)
  # 创建足够的颜色调色板，支持更多基因
  color_palette <- c(brewer.pal(9, "Set1"), brewer.pal(8, "Set2"), brewer.pal(12, "Set3"))
  if (rank == "positive") {
    # RRA Score正筛
    data <- data.frame(gene = gdata$id, rra_score = gdata$poscore, log2fc = gdata$logFC)
  } else {
    # RRA Score负筛
    data <- data.frame(gene = gdata$id, rra_score = gdata$negscore, log2fc = gdata$logFC)
  }
  data$Rank <- rank(data$rra_score, ties.method = "first")
  data_sorted <- data[order(data$Rank),]
  highlight_data <- data_sorted[1:10,]

  p <- ggplot() +
    # 绘制所有普通点（灰色）
    geom_point(
      data = data_sorted[!data_sorted$gene %in% highlight_data$gene,],
      aes(x = Rank, y = -log10(rra_score)),
      color = "grey80",
      size = 1,
      alpha = 0.6
    ) +
    geom_smooth(color = "grey80", size = 2) +
    # 绘制高亮点（不同颜色）
    geom_point(
      data = highlight_data,
      aes(x = Rank, y = -log10(rra_score), color = gene),
      size = 3
    ) +
    # 自定义颜色和图例
    scale_color_manual(
      # name = "Highlighted Genes",  # 图例标题
      values = color_palette,      # 指定颜色向量
      breaks = highlight_data$gene  # 确保图例显示所有标签
    ) +
    # 主题和标签调整
    labs(
      # title = "Scatter Plot with 10 Highlighted Points",
      x = "Genes",
      y = "-log10(rra_score)"
    ) +
    theme_classic() +
    theme(
      legend.position = c(0.85, 0.55),  # 图例位置（右下角）
      legend.background = element_rect(fill = "white", color = "black")
    )

  return(p)
}

Count_density <- function(data) {
  library(tidyr)
  library(dplyr)
  df_long <- data %>%
  pivot_longer(cols = -c(sgRNA, Gene), names_to = "group", values_to = "count") %>%
  mutate(log_count = log10(count + 1))

  p<-ggplot(df_long, aes(x = log_count, color = group)) +
    geom_density(linewidth = 1 ) +
    labs(x = "log10(Read Count)", y = "density",color = "group") +
    theme_minimal() +
    theme(
      legend.position = "right",
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    )
  return(p)
}

VolcanoView <- function(gdata, outdir){
  cutoff <- c(-2,2)

  color_map <- c("topright" = "#D01027",
                 "topleft" = "#154f7f",
                 "none" = "#202020")
  print("running volcano")
  p1 <- ScatterView(gdata, x = "logFC", y = "LogFDR", label = "Symbol",
                    x_cut = cutoff, y_cut = 2, model = "volcano", top = 5, max.overlaps = 100,
                    xlab = "LFC", ylab = "-lg(P)", display_cut = TRUE) +
                    scale_color_manual(values = color_map)
  ggsave(file.path(outdir, "RRA/VolcanoView_RRA.svg"), p1,
         units = "in", width = 8, height = 5)
  ggsave(file.path(outdir, "RRA/VolcanoView_RRA.pdf"), p1,
         units = "in", width = 8, height = 5)


  color_map <- c("topright" = "#D01027",
                 "none" = "#202020")
  tryCatch({
  p2 <- ScatterView(gdata[gdata$logFC>0,], x = "logFC", y = "LogFDR", label = "Symbol",
                    x_cut = 2, y_cut = 2, model = "volcano", top = 5, max.overlaps = 100,
                    xlab = "LFC", ylab = "-lg(P)", display_cut = TRUE) +
    scale_color_manual(values = color_map)
  ggsave(file.path(outdir, "RRA/VolcanoView_positive.svg"), p2,
         units = "in", width = 8, height = 5)
  ggsave(file.path(outdir, "RRA/VolcanoView_positive.pdf"), p2,
         units = "in", width = 8, height = 5)
  }, error = function(e) {
    message(paste("Error skipping:", e$message))
  })
  color_map <- c("topleft" = "#154f7f",
                 "none" = "#202020")
  tryCatch({
  p3 <- ScatterView(gdata[gdata$logFC<0,], x = "logFC", y = "LogFDR", label = "Symbol",
                    x_cut = -2, y_cut = 2, model = "volcano", top = 5, max.overlaps = 100,
                    xlab = "LFC", ylab = "-lg(P)", display_cut = TRUE) +
    scale_color_manual(values = color_map)
  ggsave(file.path(outdir, "RRA/VolcanoView_negative.svg"), p3,
         units = "in", width = 8, height = 5)
  ggsave(file.path(outdir, "RRA/VolcanoView_negative.pdf"), p3,
         units = "in", width = 8, height = 5)
  }, error = function(e) {
    message(paste("Error skipping:", e$message))
  })
}

reverselog_trans <- function(base = exp(1)) {
  trans <- function(x) -log(x, base)
  inv <- function(x) base^(-x)
  trans_new(paste0("reverselog-", format(base)), trans, inv,
            log_breaks(base = base),
            domain = c(1e-100, Inf))
}

sgRNAView <- function(sdata, gdata, rank, binwidth = 0.8, interval = 0.2) {

  if (rank == "positive") {
    # RRA Score正筛
    data <- data.frame(gene = gdata$id, rra_score = gdata$poscore, log2fc = gdata$logFC)
  } else {
    # RRA Score负筛
    data <- data.frame(gene = gdata$id, rra_score = gdata$negscore, log2fc = gdata$logFC)
  }
  data$Rank <- rank(data$rra_score, ties.method = "first")
  data_sorted <- data[order(data$Rank),]
  highlight_data <- data_sorted[1:10,]
  selected_genes <- highlight_data$gene

  gene_order <- rev(selected_genes)

  plot_data <- sdata %>%
    filter(Gene %in% selected_genes) %>%
    mutate(
      Gene = factor(Gene, levels = gene_order),
      color_group = ifelse(LFC > 0, "pos", "neg"),
      gene_index = as.numeric(Gene),
      y_start = (gene_index - 1) * (binwidth + interval),
      y_end = y_start + binwidth
    )

  if(nrow(plot_data) == 0) {
    message("没有找到符合条件的基因数据，返回一个空图表。")
    return(ggplot() + theme_void())
  }

  x_max <- max(plot_data$LFC, na.rm = TRUE)
  x_min <- min(plot_data$LFC, na.rm = TRUE)
  x_padding <- (x_max - x_min) * 0.05
  plot_xlim <- c(x_min - x_padding, x_max + x_padding)

  background_rects <- data.frame(
    ymin = (1:length(gene_order) - 1) * (binwidth + interval),
    ymax = ((1:length(gene_order) - 1) * (binwidth + interval)) + binwidth
  )

  p <- ggplot() +
    geom_rect(
      data = background_rects,
      aes(xmin = plot_xlim[1], xmax = plot_xlim[2], ymin = ymin, ymax = ymax),
      fill = 'gray90', color = 'black', size = 0.5
    ) +
    geom_segment(
      data = background_rects,
      aes(x = plot_xlim[1], xend = plot_xlim[1], y = ymin, yend = ymax),
      color = "black", size = 0.5
    ) +
    geom_segment(
      data = plot_data,
      aes(x = LFC, xend = LFC, y = y_start, yend = y_end, color = color_group)
    ) +
    scale_color_manual(values = c("pos" = "#e41a1c", "neg" = "#377eb8")) +
    scale_y_continuous(
      breaks = (1:length(gene_order) - 1) * (binwidth + interval) + (binwidth / 2),
      labels = gene_order,
      expand = c(0, 0)
    ) +
    coord_cartesian(xlim = plot_xlim, expand = FALSE) +
    labs(x = "Log2(Fold change)", y = NULL) +
    theme_classic() +
    theme(
      legend.position = "none",
      axis.ticks.y = element_blank(),
      axis.line = element_blank()
    )

  return(p)
}