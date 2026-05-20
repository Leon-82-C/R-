proj <- 'CRK25-013_EPIC-0718'
in_file <- file.path("E://work/CRISPR文库分析/MAGeCKFlute", 
                     paste0("MAGeCKFlute_", proj), 
                     paste0(proj, '.countsummary.csv'))

out_mapping_plot <- "mapping_ratio_plot.png"
out_gini_plot <- "gini_index_plot.png"


if (file.exists(in_file)) {
  
  # 1. 生成并保存 Mapping Ratio 图
  mapping_plot <- plot_mapping_ratio(
    input_file = in_file,
    output_file = out_mapping_plot
  )
  
  #print(mapping_plot)
  
  # 2. 生成并保存 GINI Index 图
  gini_plot <- plot_gini_index(
    input_file = in_file,
    output_file = out_gini_plot
  )
  
  # print(gini_plot)
  
  cat("图表已成功生成并保存到:\n")
  cat(out_mapping_plot, "\n")
  cat(out_gini_plot, "\n")
  
} else {
  
  cat("错误：输入文件未找到，请检查路径:\n", in_file, "\n")
  
}
