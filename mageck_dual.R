setwd("E:/work/CRISPR文库分析/MAGeCKFlute")
library("MAGeCKFlute")
library("clusterProfiler")
library("ggplot2")
source("GSEAview.R")
source("RANKview(1).R")
source("sample_info_plots.R")
library(dplyr)
library(tidyr)
library(pheatmap)
library(svglite)
library(textshaping)
library(ggrepel)
library(BiocParallel)
register(SerialParam())

# ==============================================================================
# 0. 项目与双 sgRNA 参数配置区
# ==============================================================================
{
  organism <- "hsa"                  # 物种："hsa"(人) / "mmu"(鼠) / "ssc"(猪)
  CtrlGene_patterns <- c(            # 阴性对照前缀（用于过滤非靶向/基因间对照）
    "NonTargeting",
    "NonTargetingControlGuideFor",
    "Intergenic",
    "safe",
    "Control"
  )
  exclude_single_ctrl_from_hits <- TRUE  # RRA 排名/火山图/sgRNAView 中是否排除单敲对照 *_SingleCtrl
  run_enrichment <- TRUE                 # 是否运行 KEGG/GO GSEA（仅针对规范单基因符号；非编码区 CRISPR-del 可设 FALSE）
  run_gi_analysis <- TRUE                # 若文库含双基因组合 + 单敲对照，是否计算遗传互作 (Delta LFC / GI Z-score)

  keytype <- "symbol"
  scale_cutoff <- 1
  top <- 5
  limit <- c(2, 100)
  width <- 12
  height <- 6

  # 双 sgRNA 文库文件（放置于 outdir 中）
  lib1_file <- "Cpf1_lib.txt"        # Guide 1 文库（对应 mageck2 count -l）
  lib2_file <- "Cas9_lib.txt"        # Guide 2 文库（对应 mageck2 count --list-seq-2）
  pair_file <- "guide_pair.txt"      # 设计配对白名单（对应 mageck2 count --pg-pair-only；无则设为 NULL）

  proj <- "demo7_dual"
  dir  <- "demo7_dual"
  sample_prefixes <- c("HAP1_Dual", "HAP1_Dual_Torin1")

  incorporateDepmap <- FALSE
  omitEssential <- FALSE
  lineages <- "All"

  outdir <- file.path("E:/work/CRISPR文库分析/MAGeCKFlute", paste0("MAGeCKFlute_", dir))
  file1 <- file.path(outdir, paste0(proj, ".gene_summary.txt"))
  file2 <- file.path(outdir, paste0(proj, ".sgrna_summary.txt"))
  file3 <- file.path(outdir, paste0(proj, ".pg_count.txt"))          # 双 sgRNA 核心配对计数表
  file3_unmapped <- file.path(outdir, paste0(proj, ".pg_unmapped.txt"))  # 配对未匹配/嵌合重组表
  file4 <- file.path(outdir, paste0(proj, ".countsummary.txt"))      # 仅取总 Reads，其余按双 sgRNA 配对口径重算
  file_lib1 <- file.path(outdir, lib1_file)
  file_lib2 <- file.path(outdir, lib2_file)
  file_pair <- if (!is.null(pair_file)) file.path(outdir, pair_file) else NULL

  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  dir.create(file.path(outdir, "RRA"), showWarnings = FALSE, recursive = TRUE)
}

# ==============================================================================
# 1. 通用工具函数：自动分列读取、双 sgRNA 基因名规范化、配对 Gini 计算
# ==============================================================================
{
  resolve_input_table_path <- function(path) {
    if (file.exists(path)) return(path)
    alt_path <- if (grepl("\\.txt$", path, ignore.case = TRUE)) {
      sub("\\.txt$", ".csv", path, ignore.case = TRUE)
    } else if (grepl("\\.csv$", path, ignore.case = TRUE)) {
      sub("\\.csv$", ".txt", path, ignore.case = TRUE)
    } else {
      NULL
    }
    if (!is.null(alt_path) && file.exists(alt_path)) {
      message("未找到 ", basename(path), "，自动回退读取：", basename(alt_path))
      return(alt_path)
    }
    stop("未找到输入文件：", path,
         if (!is.null(alt_path)) paste0("（也未找到回退文件：", alt_path, "）") else "")
  }

  read_mageck_table <- function(path, allow_fallback = TRUE) {
    actual_path <- if (allow_fallback) resolve_input_table_path(path) else path
    if (!file.exists(actual_path)) stop("未找到输入文件：", actual_path)

    raw_head <- tryCatch(
      readLines(actual_path, n = 20, warn = FALSE, encoding = "UTF-8"),
      error = function(e) readLines(actual_path, n = 20, warn = FALSE)
    )
    non_empty <- raw_head[nzchar(trimws(raw_head))]
    if (length(non_empty) == 0) stop("输入文件为空：", actual_path)
    header_line <- sub("^\ufeff", "", sub("\r$", "", non_empty[1]))

    if (grepl("\t", header_line, fixed = TRUE)) {
      if (grepl('^".*"$', trimws(header_line))) {
        all_lines <- tryCatch(
          readLines(actual_path, warn = FALSE, encoding = "UTF-8"),
          error = function(e) readLines(actual_path, warn = FALSE)
        )
        all_lines <- sub("\r$", "", all_lines)
        all_lines[1] <- sub("^\ufeff", "", all_lines[1])
        all_lines <- sub('^"(.*)"$', "\\1", all_lines)
        df <- read.delim(text = paste(all_lines, collapse = "\n"),
                         sep = "\t", header = TRUE, quote = "",
                         comment.char = "", check.names = FALSE,
                         stringsAsFactors = FALSE)
      } else {
        df <- read.delim(actual_path, sep = "\t", header = TRUE, quote = "",
                         comment.char = "", check.names = FALSE,
                         stringsAsFactors = FALSE)
      }
    } else if (grepl(",", header_line, fixed = TRUE)) {
      df <- read.csv(actual_path, header = TRUE, comment.char = "",
                     check.names = FALSE, stringsAsFactors = FALSE)
    } else {
      df <- read.table(actual_path, header = TRUE, sep = "", quote = "",
                       comment.char = "", check.names = FALSE,
                       stringsAsFactors = FALSE)
    }
    colnames(df) <- trimws(sub("^\ufeff", "", colnames(df)))
    message("已自动读取并分列表格：", actual_path,
            "（", nrow(df), " 行 × ", ncol(df), " 列）")
    return(df)
  }

  resolve_sample_cols <- function(prefixes, candidate_cols) {
    if (anyDuplicated(prefixes)) {
      warning("sample_prefixes 存在重复项，已自动去重：",
              paste(unique(prefixes[duplicated(prefixes)]), collapse = ", "))
      prefixes <- unique(prefixes)
    }
    matched_list <- setNames(vector("list", length(prefixes)), prefixes)
    remaining <- candidate_cols

    is_exact <- prefixes %in% remaining
    for (p in prefixes[is_exact]) {
      matched_list[[p]] <- p
      remaining <- setdiff(remaining, p)
    }
    non_exact <- prefixes[!is_exact]
    if (length(non_exact) > 0) {
      non_exact_ordered <- non_exact[order(nchar(non_exact), decreasing = TRUE)]
      for (p in non_exact_ordered) {
        hits <- remaining[startsWith(remaining, p)]
        matched_list[[p]] <- hits
        remaining <- setdiff(remaining, hits)
      }
    }
    empty_prefixes <- prefixes[lengths(matched_list) == 0]
    if (length(empty_prefixes) > 0) {
      warning("没有列名匹配到前缀：", paste(empty_prefixes, collapse = ", "))
    }
    unlist(matched_list[prefixes], use.names = FALSE)
  }

  # 按 MAGeCK2 源码一致的公式计算 Gini 系数（含未检出配对补零）
  calc_mageck_gini <- function(counts_vec, total_expected = length(counts_vec)) {
    n_missing <- max(0L, as.integer(total_expected) - length(counts_vec))
    full_vec <- c(as.numeric(counts_vec), rep(0, n_missing))
    x <- sort(log(full_vec + 1.0))
    n <- length(x)
    if (n <= 1) return(0)
    ysum <- sum(x)
    if (ysum == 0) return(0)
    gssum <- sum(seq_len(n) * x)
    1.0 - 2.0 * (n - gssum / ysum) / (n - 1)
  }

  # 规范化双 sgRNA Gene1_Gene2 列：
  #   - 去除 ":exonic" / ":intergenic" 等区域注释后缀
  #   - 同基因双敲（GeneA_GeneA） -> GeneA (SameGene_Dual)
  #   - 单敲对照（GeneA_--- 或 ---_GeneA） -> GeneA_SingleCtrl (SingleKO_Ctrl)
  #   - 双阴性对照（---_---） -> NonTargeting_Dual (Double_NT_Ctrl)
  #   - 双基因组合（GeneA_GeneB） -> 按字母序归并 GeneA_GeneB (GenePair_Paralog)
  normalize_dual_gene <- function(gene_pair_vec) {
    n <- length(gene_pair_vec)
    norm_gene <- character(n)
    pair_type <- character(n)
    gene1_clean <- character(n)
    gene2_clean <- character(n)

    for (i in seq_len(n)) {
      raw_str <- as.character(gene_pair_vec[i])
      parts <- strsplit(raw_str, "_", fixed = TRUE)[[1]]
      g1 <- sub(":.*$", "", parts[1])
      g2 <- if (length(parts) >= 2) sub(":.*$", "", parts[2]) else "---"
      gene1_clean[i] <- g1
      gene2_clean[i] <- g2

      is_nt1 <- g1 %in% c("---", "NT", "Intergenic", "NonTargeting", "NA", "")
      is_nt2 <- g2 %in% c("---", "NT", "Intergenic", "NonTargeting", "NA", "")

      if (is_nt1 && is_nt2) {
        pair_type[i] <- "Double_NT_Ctrl"
        norm_gene[i] <- "NonTargeting_Dual"
      } else if (g1 == g2) {
        pair_type[i] <- "SameGene_Dual"
        norm_gene[i] <- g1
      } else if (is_nt1 && !is_nt2) {
        pair_type[i] <- "SingleKO_Ctrl"
        norm_gene[i] <- paste0(g2, "_SingleCtrl")
      } else if (!is_nt1 && is_nt2) {
        pair_type[i] <- "SingleKO_Ctrl"
        norm_gene[i] <- paste0(g1, "_SingleCtrl")
      } else {
        pair_type[i] <- "GenePair_Paralog"
        norm_gene[i] <- paste(sort(c(g1, g2)), collapse = "_")
      }
    }
    data.frame(
      Gene_Raw  = as.character(gene_pair_vec),
      Gene      = norm_gene,
      Gene1     = gene1_clean,
      Gene2     = gene2_clean,
      PairType  = pair_type,
      stringsAsFactors = FALSE
    )
  }

  is_control_gene <- function(gene_vec, patterns) {
    if (length(patterns) == 0) return(rep(FALSE, length(gene_vec)))
    g_chr <- as.character(gene_vec)
    hit <- rep(FALSE, length(g_chr))
    for (pat in patterns) {
      hit <- hit | startsWith(g_chr, pat)
    }
    hit
  }
}

# ==============================================================================
# 2. 读取双 sgRNA 配对计数表（pg_count.txt）并标准化列
# ==============================================================================
{
  count_raw <- read_mageck_table(file3)
  if (anyDuplicated(colnames(count_raw))) {
    stop("pg_count 表存在重复列名：",
         paste(colnames(count_raw)[duplicated(colnames(count_raw))], collapse = ", "))
  }

  # 兼容 MAGeCK2 pg_count 表头 (sgRNA1_sgRNA2 / Gene1_Gene2) 与标准表头 (sgRNA / Gene)
  if ("sgRNA1_sgRNA2" %in% colnames(count_raw)) {
    colnames(count_raw)[colnames(count_raw) == "sgRNA1_sgRNA2"] <- "sgRNA"
  }
  if ("Gene1_Gene2" %in% colnames(count_raw)) {
    colnames(count_raw)[colnames(count_raw) == "Gene1_Gene2"] <- "Gene"
  }
  if (!all(c("sgRNA", "Gene") %in% colnames(count_raw))) {
    stop("双 sgRNA 计数表缺少 sgRNA/sgRNA1_sgRNA2 或 Gene/Gene1_Gene2 列；实际列名：",
         paste(colnames(count_raw), collapse = ", "))
  }

  candidate_sample_cols <- setdiff(colnames(count_raw), c("sgRNA", "Gene", "Sequence", "Sequence1", "Sequence2", "PairType"))
  sample_cols_kept <- resolve_sample_cols(sample_prefixes, candidate_sample_cols)
  if (length(sample_cols_kept) == 0) {
    stop("pg_count 表中没有任何列匹配 sample_prefixes：", paste(sample_prefixes, collapse = ", "))
  }
  drop_cols <- setdiff(colnames(count_raw), c("sgRNA", "Gene", sample_cols_kept))
  if (length(drop_cols) > 0) {
    message("pg_count 表自动删除多余列：", paste(drop_cols, collapse = ", "))
  }

  count <- count_raw[, c("sgRNA", "Gene", sample_cols_kept), drop = FALSE]
  count$sgRNA <- as.character(count$sgRNA)
  for (col in sample_cols_kept) {
    if (!is.numeric(count[[col]])) {
      count[[col]] <- suppressWarnings(as.numeric(trimws(as.character(count[[col]]))))
    }
  }

  # 规范化双 sgRNA 基因名并保留配对分类信息
  dual_gene_info <- normalize_dual_gene(count$Gene)
  count$Gene <- dual_gene_info$Gene
  pair_type_vec <- dual_gene_info$PairType

  message("双 sgRNA 配对构成分类统计：")
  print(table(pair_type_vec))

  # 过滤阴性对照（用于基因覆盖统计）
  filtered_data <- count[!is_control_gene(count$Gene, CtrlGene_patterns), , drop = FALSE]
  print(paste0("有效靶标数（含单基因双敲/组合对/单敲对照，去除阴性对照）：", length(unique(filtered_data$Gene))))

  # ---- 2.1 Count 分布密度图 (density.svg) ----
  Count_density_dual <- function(data) {
    df_long <- data %>%
      pivot_longer(cols = -c(sgRNA, Gene), names_to = "group", values_to = "count") %>%
      mutate(log_count = log10(count + 1))

    ggplot(df_long, aes(x = log_count, color = group)) +
      geom_density(linewidth = 1) +
      labs(x = "log10(Paired-sgRNA Read Count + 1)", y = "density", color = "group") +
      theme_minimal() +
      theme(
        legend.position = "right",
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
      )
  }
  density_p <- Count_density_dual(count)
  ggsave(file.path(outdir, "density.svg"), density_p, units = "in", width = 6, height = 4)

  # ---- 2.2 向量化基因/基因对聚合统计 (gene_statistics.csv) ----
  # 相比旧版逐基因 for 循环，向量化聚合在数万条双 sgRNA 数据上快数十倍
  new_data <- count %>%
    group_by(Gene) %>%
    summarise(
      across(all_of(sample_cols_kept),
             list(total = ~sum(.x, na.rm = TRUE), mean = ~mean(.x, na.rm = TRUE)),
             .names = "{.col}_{.fn}"),
      .groups = "drop"
    ) %>%
    dplyr::rename(gene = Gene)
  write.csv(new_data, file.path(outdir, paste0(proj, ".gene_statistics.csv")), row.names = FALSE)
}

# ==============================================================================
# 3. RRA 下游统计与可视化（Volcano / RankView / sgRNAView）
# ==============================================================================
{
  gdata_all <- ReadRRA2(file1)
  gdata_all$LogFDR <- -log10(pmax(gdata_all$FDR, 1e-300))
  gdata_all <- na.omit(gdata_all)

  # 标注目标类别：SameGene_Dual / GenePair_Paralog / SingleKO_Ctrl / Control
  gdata_all$TargetClass <- dplyr::case_when(
    is_control_gene(gdata_all$id, CtrlGene_patterns) ~ "Control",
    endsWith(gdata_all$id, "_SingleCtrl")            ~ "SingleKO_Ctrl",
    grepl("_", gdata_all$id, fixed = TRUE)           ~ "GenePair_Paralog",
    TRUE                                             ~ "SameGene_Dual"
  )

  # 过滤阴性对照（及可选的单敲对照）用于核心筛选图展示
  gdata <- gdata_all %>% dplyr::filter(TargetClass != "Control")
  if (exclude_single_ctrl_from_hits) {
    gdata <- gdata %>% dplyr::filter(TargetClass != "SingleKO_Ctrl")
  }

  # 安全执行基因 ID 转换（仅对单基因 Symbol 调用 TransGeneID，组合基因对 GeneA_GeneB 保留原名防止报错/NA 污染）
  gdata$Symbol    <- gdata$id
  gdata$EntrezID  <- gdata$id
  gdata$HumanGene <- gdata$id
  is_single_sym <- gdata$TargetClass == "SameGene_Dual"
  if (any(is_single_sym)) {
    if (tolower(keytype) == "entrez") {
      gdata$EntrezID[is_single_sym] <- TransGeneID(gdata$id[is_single_sym], keytype, "Entrez", organism = organism)
    }
    if (tolower(keytype) != "symbol") {
      gdata$Symbol[is_single_sym] <- TransGeneID(gdata$id[is_single_sym], keytype, "Symbol", organism = organism)
    }
    if (organism != "hsa") {
      gdata$HumanGene[is_single_sym] <- TransGeneID(gdata$id[is_single_sym], keytype, "Symbol",
                                                    fromOrg = organism, toOrg = "hsa")
    } else {
      gdata$HumanGene[is_single_sym] <- gdata$Symbol[is_single_sym]
    }
  }

  # 读取 sgrna_summary.txt
  sdata_all <- ReadsgRRA(file2)
  sdata_all$Gene <- as.character(sdata_all$Gene)
  sdata <- sdata_all %>% dplyr::filter(!is_control_gene(Gene, CtrlGene_patterns))
  if (exclude_single_ctrl_from_hits) {
    sdata <- sdata %>% dplyr::filter(!endsWith(Gene, "_SingleCtrl"))
  }
  sdata$Symbol    <- sdata$Gene
  sdata$EntrezID  <- sdata$Gene
  sdata$HumanGene <- sdata$Gene

  if (omitEssential) {
    gdata <- OmitCommonEssential(gdata, symbol = "HumanGene")
    sdata <- OmitCommonEssential(sdata, symbol = "HumanGene")
  }

  set.seed(42)
  gdata$RandomIndex <- sample(seq_len(nrow(gdata)), nrow(gdata))
  gdata$Rank <- rank(gdata$logFC)

  # ---- 3.1 火山图 (RRA/VolcanoView_RRA.svg) ----
  color_map <- c("topright" = "#D01027",
                 "topleft"  = "#154f7f",
                 "none"     = "#202020",
                 "label_up" = "#D01027",
                 "label_dn" = "#154f7f")
  cutoff <- c(-1.5, 1.5)

  p1 <- ScatterView(gdata, x = "logFC", y = "LogFDR", label = "Symbol",
                    x_cut = cutoff, y_cut = 2, model = "volcano", top = top, max.overlaps = Inf,
                    toplabels = NULL,
                    xlab = "LFC", ylab = "-log10 (P)", display_cut = TRUE) +
    scale_color_manual(values = color_map)
  ggsave(file.path(outdir, "RRA/VolcanoView_RRA.svg"), p1, units = "in", width = 6, height = 4)

  # ---- 3.2 RankView 与 ScatterView (正筛/负筛) ----
  p2 <- RankView_rra(gdata = gdata, rank = "positive", genes_to_plot = "", outdir = outdir)
  p3 <- RankView_rra(gdata = gdata, rank = "negative", genes_to_plot = "", outdir = outdir)

  # ---- 3.3 sgRNAView (正筛/负筛) ----
  p_4 <- sgRNAView(gdata = gdata, sdata = sdata, rank = "positive", genes_to_plot = "", outdir = outdir)
  p_5 <- sgRNAView(gdata = gdata, sdata = sdata, rank = "negative", genes_to_plot = "", outdir = outdir)
}

# ==============================================================================
# 4. KEGG & GO GSEA 通路富集分析（仅针对规范单基因符号，自动跳过组合基因对）
# ==============================================================================
if (run_enrichment) {
  gdata_single <- gdata %>% dplyr::filter(TargetClass == "SameGene_Dual", !is.na(logFC), !is.na(Symbol))
  if (nrow(gdata_single) >= 50) {
    # 对低测序深度下大量 logFC == 0 的同分基因，用带符号 RRA score 做微小破平（不改变显著基因排序），避免 fgsea ties 报错
    rra_tie <- ifelse(gdata_single$negscore < gdata_single$poscore,
                      log10(pmax(gdata_single$negscore, 1e-300)),
                      -log10(pmax(gdata_single$poscore, 1e-300)))
    geneList <- gdata_single$logFC + 1e-4 * rra_tie
    names(geneList) <- gdata_single$Symbol
    geneList <- sort(geneList[!duplicated(names(geneList))], decreasing = TRUE)
    message("GSEA 富集输入单基因数量：", length(geneList),
            "（已自动排除 ", sum(gdata$TargetClass == "GenePair_Paralog"), " 个组合基因对）")

    # KEGG
    tryCatch({
      enrichRes <- EnrichAnalyzer(geneList, organism = organism, method = "GSEA", type = "KEGG")
      keggRes <- enrichRes@result
      write.csv(keggRes, file.path(outdir, "RRA/KEGG.csv"), row.names = FALSE)
      if (nrow(keggRes) > 0) {
        n_plot <- min(10L, nrow(keggRes))
        for (i in seq_len(n_plot)) {
          p_gsea <- gseaplot(enrichRes, geneSetID = i, title = enrichRes$Description[i])
          ggsave(file.path(outdir, "RRA", paste0(enrichRes$ID[i], ".svg")), p_gsea,
                 units = "in", width = 12, height = 8)
        }
        KEGGview(keggRes, file.path(outdir, "RRA/KEGG.svg"))
      }
    }, error = function(e) warning("KEGG GSEA 分析跳过：", e$message))

    # GO BP / CC / MF
    gobpRes <- data.frame(); goccRes <- data.frame(); gomfRes <- data.frame()
    tryCatch({
      gobpRes <- EnrichAnalyzer(geneList, organism = organism, method = "GSEA", type = "GOBP")@result
      write.csv(gobpRes, file.path(outdir, "RRA/GO_bp.csv"), row.names = FALSE)
    }, error = function(e) warning("GOBP GSEA 分析跳过：", e$message))
    tryCatch({
      goccRes <- EnrichAnalyzer(geneList, organism = organism, method = "GSEA", type = "GOCC")@result
      write.csv(goccRes, file.path(outdir, "RRA/GO_cc.csv"), row.names = FALSE)
    }, error = function(e) warning("GOCC GSEA 分析跳过：", e$message))
    tryCatch({
      gomfRes <- EnrichAnalyzer(geneList, organism = organism, method = "GSEA", type = "GOMF")@result
      write.csv(gomfRes, file.path(outdir, "RRA/GO_mf.csv"), row.names = FALSE)
    }, error = function(e) warning("GOMF GSEA 分析跳过：", e$message))

    bp_ok <- if (nrow(gobpRes) > 0) gobpRes[gobpRes$Count != 0, , drop = FALSE] else data.frame()
    cc_ok <- if (nrow(goccRes) > 0) goccRes[goccRes$Count != 0, , drop = FALSE] else data.frame()
    mf_ok <- if (nrow(gomfRes) > 0) gomfRes[gomfRes$Count != 0, , drop = FALSE] else data.frame()
    if (nrow(bp_ok) >= 5 && nrow(cc_ok) >= 5 && nrow(mf_ok) >= 5) {
      old_scipen <- getOption("scipen")
      GOview(bp_ok, cc_ok, mf_ok, file.path(outdir, "RRA/GO.svg"))
      options(scipen = old_scipen)
    } else {
      warning("部分 GO 子类有效条目不足 5 条，已保留各 GO CSV，跳过合并 GOview 绘图。")
    }
  } else {
    warning("可用于 GSEA 的标准单基因数量不足（<50），跳过 KEGG/GO 富集。")
  }
}

# ==============================================================================
# 5. 双 sgRNA 专属模块：旁系同源/双基因遗传互作 (Delta LFC / GI Z-score)
# ==============================================================================
if (run_gi_analysis) {
  paralog_df <- gdata_all %>% dplyr::filter(TargetClass == "GenePair_Paralog")
  single_ctrl_df <- gdata_all %>% dplyr::filter(TargetClass == "SingleKO_Ctrl")

  if (nrow(paralog_df) > 0 && nrow(single_ctrl_df) > 0) {
    # 构建单基因效应查找表（优先用 SingleKO_Ctrl，缺失时回退到 SameGene_Dual）
    single_lfc_map <- setNames(single_ctrl_df$logFC, sub("_SingleCtrl$", "", single_ctrl_df$id))
    same_df <- gdata_all %>% dplyr::filter(TargetClass == "SameGene_Dual")
    same_lfc_map <- setNames(same_df$logFC, same_df$id)

    split_pairs <- strsplit(paralog_df$id, "_", fixed = TRUE)
    g1_vec <- vapply(split_pairs, `[`, character(1), 1)
    g2_vec <- vapply(split_pairs, `[`, character(1), 2)

    lookup_single <- function(g) {
      v <- unname(single_lfc_map[g])
      miss <- is.na(v)
      if (any(miss)) v[miss] <- unname(same_lfc_map[g[miss]])
      v
    }

    lfc1 <- lookup_single(g1_vec)
    lfc2 <- lookup_single(g2_vec)
    valid_gi <- !is.na(lfc1) & !is.na(lfc2)

    if (sum(valid_gi) >= 10) {
      gi_df <- data.frame(
        GenePair     = paralog_df$id[valid_gi],
        Gene1        = g1_vec[valid_gi],
        Gene2        = g2_vec[valid_gi],
        LFC_Gene1    = round(lfc1[valid_gi], 4),
        LFC_Gene2    = round(lfc2[valid_gi], 4),
        LFC_Expected = round(lfc1[valid_gi] + lfc2[valid_gi], 4),
        LFC_Observed = round(paralog_df$logFC[valid_gi], 4),
        RRA_FDR      = paralog_df$FDR[valid_gi],
        stringsAsFactors = FALSE
      )
      gi_df$Delta_LFC <- round(gi_df$LFC_Observed - gi_df$LFC_Expected, 4)
      med_d <- median(gi_df$Delta_LFC, na.rm = TRUE)
      mad_d <- mad(gi_df$Delta_LFC, na.rm = TRUE)
      gi_df$GI_Zscore <- if (mad_d > 0) round((gi_df$Delta_LFC - med_d) / mad_d, 4) else 0
      gi_df$GI_Type <- dplyr::case_when(
        gi_df$GI_Zscore <= -2 ~ "Synthetic_Lethal",
        gi_df$GI_Zscore >=  2 ~ "Buffering_or_Rescue",
        TRUE                  ~ "Neutral"
      )
      gi_df <- gi_df[order(gi_df$GI_Zscore), ]
      write.csv(gi_df, file.path(outdir, "RRA/Dual_Genetic_Interaction.csv"), row.names = FALSE)
      message("双基因遗传互作分析完成：共评估 ", nrow(gi_df), " 个基因对（Synthetic_Lethal: ",
              sum(gi_df$GI_Type == "Synthetic_Lethal"), "，Buffering_or_Rescue: ",
              sum(gi_df$GI_Type == "Buffering_or_Rescue"), "）")

      # Expected vs Observed LFC 散点图
      top_sl  <- head(gi_df[gi_df$GI_Type == "Synthetic_Lethal", ], 8)
      top_buf <- head(gi_df[order(-gi_df$GI_Zscore), ][gi_df[order(-gi_df$GI_Zscore), "GI_Type"] == "Buffering_or_Rescue", ], 8)
      gi_labels <- rbind(top_sl, top_buf)

      p_gi <- ggplot(gi_df, aes(x = LFC_Expected, y = LFC_Observed, color = GI_Type)) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
        geom_point(alpha = 0.75, size = 1.8) +
        scale_color_manual(values = c(
          "Synthetic_Lethal"    = "#154f7f",
          "Buffering_or_Rescue" = "#D01027",
          "Neutral"             = "#999999"
        )) +
        ggrepel::geom_text_repel(
          data = gi_labels,
          aes(label = GenePair),
          size = 3.2, fontface = "bold", max.overlaps = 30, box.padding = 0.35
        ) +
        labs(
          title = "Dual-sgRNA Genetic Interaction (Expected vs. Observed LFC)",
          x = "Expected LFC (Gene1 + Gene2)",
          y = "Observed Double-KO LFC (Gene1_Gene2)",
          color = "Interaction"
        ) +
        theme_bw() +
        theme(plot.title = element_text(hjust = 0.5, face = "bold"))
      ggsave(file.path(outdir, "RRA/DualGI_Expected_vs_Observed.svg"), p_gi,
             units = "in", width = 7, height = 5.5)
    }
  }
}

# ==============================================================================
# 6. 重算双 sgRNA 配对层面的真实质控指标（替代原单端 Read 1 的 countsummary）
# ==============================================================================
{
  # 6.1 读取原始 countsummary.txt（仅提取每个样本的测序总 Reads）
  countsum_r1 <- read_mageck_table(file4)
  countsum_r1$Label <- trimws(as.character(countsum_r1$Label))
  cs_idx <- match(sample_cols_kept, countsum_r1$Label)
  if (anyNA(cs_idx)) {
    stop("countsummary 表的 Label 列缺少样本：",
         paste(sample_cols_kept[is.na(cs_idx)], collapse = ", "))
  }
  total_reads_vec <- as.numeric(countsum_r1$Reads[cs_idx])

  # 6.2 读取双文库与设计白名单（获取真实总设计配对数、总设计靶标数，并用于拼接双序列）
  lib1_df <- read_mageck_table(file_lib1, allow_fallback = TRUE)
  lib2_df <- read_mageck_table(file_lib2, allow_fallback = TRUE)
  lib1_sub <- lib1_df[, seq_len(min(3, ncol(lib1_df))), drop = FALSE]
  lib2_sub <- lib2_df[, seq_len(min(3, ncol(lib2_df))), drop = FALSE]
  colnames(lib1_sub) <- c("sgid1", "seq1", "gene1")
  colnames(lib2_sub) <- c("sgid2", "seq2", "gene2")
  lib1_sub$sgid1 <- as.character(lib1_sub$sgid1)
  lib2_sub$sgid2 <- as.character(lib2_sub$sgid2)
  lib1_sub <- lib1_sub[!duplicated(lib1_sub$sgid1), , drop = FALSE]
  lib2_sub <- lib2_sub[!duplicated(lib2_sub$sgid2), , drop = FALSE]

  if (!is.null(file_pair) && file.exists(file_pair)) {
    pair_df <- read_mageck_table(file_pair, allow_fallback = TRUE)
    pair_sub <- pair_df[, 1:2, drop = FALSE]
    colnames(pair_sub) <- c("sgid1", "sgid2")
    pair_sub$sgid1 <- as.character(pair_sub$sgid1)
    pair_sub$sgid2 <- as.character(pair_sub$sgid2)
    pair_sub <- pair_sub[!duplicated(paste0(pair_sub$sgid1, "_", pair_sub$sgid2)), , drop = FALSE]
    total_designed_pairs <- nrow(pair_sub)

    # 构造双 sgRNA 序列查找表（正向构造 sgid1_sgid2，不受 ID 内含下划线影响）
    pair_annot <- pair_sub %>%
      left_join(lib1_sub, by = "sgid1") %>%
      left_join(lib2_sub, by = "sgid2") %>%
      mutate(
        sgRNA     = paste0(sgid1, "_", sgid2),
        Sequence  = paste0(seq1, ";", seq2),
        Gene_Raw  = paste0(gene1, "_", gene2)
      )
    designed_genes_norm <- normalize_dual_gene(pair_annot$Gene_Raw)$Gene
    total_designed_genes <- length(unique(designed_genes_norm[!is_control_gene(designed_genes_norm, CtrlGene_patterns)]))
  } else {
    total_designed_pairs <- nrow(count)
    total_designed_genes <- length(unique(filtered_data$Gene))
    pair_annot <- NULL
  }

  # 6.3 计算每个样本的配对层面基因覆盖数
  aggregated_data <- aggregate(filtered_data[sample_cols_kept],
                               by = list(GeneID = filtered_data$Gene), FUN = sum)
  detected_genes_per_sample <- vapply(sample_cols_kept, function(col) {
    sum(aggregated_data[[col]] > 0, na.rm = TRUE)
  }, integer(1))
  zero_genes_per_sample <- pmax(0L, as.integer(total_designed_genes) - detected_genes_per_sample)

  # 6.4 计算双 sgRNA 真实配对层面 Mapped / Percentage / Zerocounts / GiniIndex
  mapped_pairs_reads <- vapply(sample_cols_kept, function(col) sum(count[[col]], na.rm = TRUE), numeric(1))
  pct_pairs <- round(mapped_pairs_reads / total_reads_vec, 4)
  n_unobserved_pairs <- max(0L, as.integer(total_designed_pairs) - nrow(count))
  zero_pairs_vec <- vapply(sample_cols_kept, function(col) {
    n_unobserved_pairs + sum(count[[col]] == 0, na.rm = TRUE)
  }, integer(1))
  gini_pairs_vec <- vapply(sample_cols_kept, function(col) {
    round(calc_mageck_gini(count[[col]], total_expected = total_designed_pairs), 4)
  }, numeric(1))

  countsum1 <- data.frame(
    Label       = sample_cols_kept,
    Reads       = as.integer(round(total_reads_vec)),
    Mapped      = as.integer(round(mapped_pairs_reads)),
    Percentage  = pct_pairs,
    TotalsgRNAs = rep(as.integer(total_designed_pairs), length(sample_cols_kept)),
    Zerocounts  = zero_pairs_vec,
    Totalgenes  = rep(as.integer(total_designed_genes), length(sample_cols_kept)),
    Zerogenes   = zero_genes_per_sample,
    GiniIndex   = gini_pairs_vec,
    stringsAsFactors = FALSE
  )
  print(countsum1)
  write.csv(countsum1, file.path(outdir, paste0(proj, ".countsummary.csv")), row.names = FALSE)

  # 6.5 额外统计嵌合重组率 (chimeric_qc.csv)，直接利用 pg_unmapped.txt
  if (file.exists(file3_unmapped)) {
    unmap_df <- read_mageck_table(file3_unmapped, allow_fallback = FALSE)
    if (all(c("Gene1_Gene2", sample_cols_kept) %in% colnames(unmap_df))) {
      is_g2_unmatched <- endsWith(as.character(unmap_df$Gene1_Gene2), "_None")
      chimeric_reads <- vapply(sample_cols_kept, function(col) {
        sum(as.numeric(unmap_df[[col]][!is_g2_unmatched]), na.rm = TRUE)
      }, numeric(1))
      g2_unmatched_reads <- vapply(sample_cols_kept, function(col) {
        sum(as.numeric(unmap_df[[col]][is_g2_unmatched]), na.rm = TRUE)
      }, numeric(1))
      both_known_reads <- mapped_pairs_reads + chimeric_reads
      chimeric_qc <- data.frame(
        Label                  = sample_cols_kept,
        Total_Reads            = as.integer(round(total_reads_vec)),
        Valid_Pair_Reads       = as.integer(round(mapped_pairs_reads)),
        Chimeric_Swapped_Reads = as.integer(round(chimeric_reads)),
        Unmatched_Guide2_Reads = as.integer(round(g2_unmatched_reads)),
        Valid_Pair_Rate_Pct    = round(100 * mapped_pairs_reads / total_reads_vec, 2),
        Chimeric_Rate_Pct      = round(100 * chimeric_reads / pmax(both_known_reads, 1), 2),
        stringsAsFactors = FALSE
      )
      write.csv(chimeric_qc, file.path(outdir, paste0(proj, ".chimeric_qc.csv")), row.names = FALSE)
      message("嵌合重组质控已保存：", file.path(outdir, paste0(proj, ".chimeric_qc.csv")))
      print(chimeric_qc)
    }
  }

  # 6.6 拼接双 sgRNA 序列并输出标准 count.csv（与 generate_report.py 完全兼容）
  if (!is.null(pair_annot)) {
    seq_lookup <- pair_annot[, c("sgRNA", "Sequence", "sgid1", "seq1", "sgid2", "seq2"), drop = FALSE]
    seq_lookup <- seq_lookup[!duplicated(seq_lookup$sgRNA), , drop = FALSE]
    final_data <- count %>%
      left_join(seq_lookup[, c("sgRNA", "Sequence"), drop = FALSE], by = "sgRNA") %>%
      relocate(Sequence, .after = Gene)

    # 另存一份含拆分 Sequence1 / Sequence2 / PairType 的详表供核查
    detail_data <- count %>%
      mutate(PairType = pair_type_vec) %>%
      left_join(seq_lookup[, c("sgRNA", "sgid1", "seq1", "sgid2", "seq2"), drop = FALSE], by = "sgRNA") %>%
      relocate(PairType, sgid1, seq1, sgid2, seq2, .after = Gene)
    write.csv(detail_data, file.path(outdir, paste0(proj, ".dual_count_detail.csv")), row.names = FALSE)
  } else {
    final_data <- count %>%
      mutate(Sequence = NA_character_) %>%
      relocate(Sequence, .after = Gene)
  }
  write.csv(final_data, file.path(outdir, paste0(proj, ".count.csv")), row.names = FALSE)

  # 6.7 绘制样本质控三图（使用重算后的真实配对层面 countsummary.csv）
  plot_all_sample_info_from_table(
    countsummary_file = file.path(outdir, paste0(proj, ".countsummary.csv")),
    output_dir = file.path(outdir, "RRA")
  )
}

# ==============================================================================
# 7. 样本相关性矩阵与热图 (correlation.csv / correlation.svg)
# ==============================================================================
{
  count_numeric <- count[, sample_cols_kept, drop = FALSE]
  lib_sizes <- colSums(count_numeric, na.rm = TRUE)
  cpm_data <- sweep(count_numeric, 2, lib_sizes, FUN = "/") * 1e6
  normalized_numeric <- log2(cpm_data + 1)

  cor_matrix <- cor(normalized_numeric, method = "pearson")

  user_colors <- c("#ffdec4", "#d01027")
  color_palette <- colorRampPalette(user_colors)(100)
  off_diagonal_values <- cor_matrix[lower.tri(cor_matrix)]
  min_val <- min(off_diagonal_values, na.rm = TRUE)
  max_val <- 1.0
  if (!is.finite(min_val) || min_val >= max_val) min_val <- max_val - 1e-9
  color_breaks <- seq(min_val, max_val, length.out = 101)

  if (ncol(cor_matrix) >= 3) {
    ph_temp <- pheatmap(cor_matrix, silent = TRUE)
    row_tree <- ph_temp$tree_row
    matrix_cols_ordered <- cor_matrix[, row_tree$order, drop = FALSE]
    p_cor <- pheatmap(matrix_cols_ordered,
                      color = color_palette, breaks = color_breaks,
                      cluster_rows = row_tree, cluster_cols = FALSE,
                      legend = TRUE, display_numbers = TRUE, fontsize_number = 8)
  } else {
    # 2 样本时关闭聚类树更清晰美观
    p_cor <- pheatmap(cor_matrix,
                      color = color_palette, breaks = color_breaks,
                      cluster_rows = FALSE, cluster_cols = FALSE,
                      legend = TRUE, display_numbers = TRUE, fontsize_number = 10)
  }

  write.csv(cor_matrix, file.path(outdir, "correlation.csv"))
  ggsave(file.path(outdir, "correlation.svg"), p_cor, width = 6, height = 5)
}

# ==============================================================================
# 8. 输出标准 CSV 版 gene_summary.csv 与 sgrna_summary.csv（供 HTML 报告调用）
# ==============================================================================
{
  if (file.exists(file1)) {
    df_gene <- read.delim(file1, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
    if ("neg|rank" %in% colnames(df_gene) && "pos|rank" %in% colnames(df_gene)) {
      is_ctrl <- is_control_gene(df_gene$id, CtrlGene_patterns)
      if (exclude_single_ctrl_from_hits) {
        is_ctrl <- is_ctrl | endsWith(as.character(df_gene$id), "_SingleCtrl")
      }
      neg_top10_ctrl <- which(is_ctrl & df_gene[["neg|rank"]] <= 10)
      if (length(neg_top10_ctrl) > 0) {
        df_gene[["neg|rank"]][neg_top10_ctrl] <- df_gene[["neg|rank"]][neg_top10_ctrl] + max(df_gene[["neg|rank"]], na.rm = TRUE) + 10000
        df_gene[["neg|rank"]] <- rank(df_gene[["neg|rank"]], ties.method = "first")
      }
      pos_top10_ctrl <- which(is_ctrl & df_gene[["pos|rank"]] <= 10)
      if (length(pos_top10_ctrl) > 0) {
        df_gene[["pos|rank"]][pos_top10_ctrl] <- df_gene[["pos|rank"]][pos_top10_ctrl] + max(df_gene[["pos|rank"]], na.rm = TRUE) + 10000
        df_gene[["pos|rank"]] <- rank(df_gene[["pos|rank"]], ties.method = "first")
      }
      df_gene <- df_gene[order(df_gene[["neg|rank"]]), ]
    }
    out_gene_csv <- file.path(outdir, paste0(proj, ".gene_summary.csv"))
    write.csv(df_gene, out_gene_csv, row.names = FALSE)
    message("file1 处理完成，已保存至: ", out_gene_csv)
  }

  if (file.exists(file2)) {
    df_sgrna <- read.delim(file2, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
    out_sgrna_csv <- file.path(outdir, paste0(proj, ".sgrna_summary.csv"))
    write.csv(df_sgrna, out_sgrna_csv, row.names = FALSE)
    message("file2 转换完成，已保存至: ", out_sgrna_csv)
  }
}

message("====== mageck_dual.R 全流程运行完毕！输出目录：", outdir, " ======")
