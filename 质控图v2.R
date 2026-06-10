library(openxlsx)
library(ineq)
library(ggplot2)
library(dplyr)
library(stringr)

# ================= 配置区域 =================
# 1. 设置工作路径到包含所有测序样本文件夹的上一级目录
workpath <- "G://项目/CRK26-057-FS" 
setwd(workpath)

# 2. 设置需要固定的、要被截掉的文件夹前缀字段
prefix_to_remove <- "CRK26-057-" 
# ============================================

current_dir <- getwd()

# 3. 在根目录创建一个用于存放汇总数据和图片的新文件夹
output_dir <- file.path(current_dir, "clean_summary")
if (!dir.exists(output_dir)) {
  dir.create(output_dir)
  message(paste("已创建输出文件夹:", output_dir))
}

# 获取当前工作路径下的所有一级子文件夹名称
# 注意：排除掉我们刚刚创建的 Output 文件夹
folders <- list.dirs(path = current_dir, recursive = FALSE, full.names = FALSE)
folders <- folders[folders != "Summary_Output"]

# 初始化一个空的 list，用来存放每个样本的 clean_summary 第一行
summary_list <- list()

for (folder_name in folders) {
  # 构建当前文件夹的绝对/相对路径
  current_workpath <- file.path(current_dir, folder_name)
  
  # 定义需要读取的数据文件路径
  clean_data_path <- file.path(current_workpath, "1. Clean_data", "clean_summary.csv")
  score_data_path <- file.path(current_workpath, "1. Clean_data", "score.csv")
  
  # 检查当前文件夹内是否存在所需的数据文件
  if (file.exists(clean_data_path) && file.exists(score_data_path)) {
    message(paste("正在处理:", folder_name))
    
    # 获取图片/样本后缀
    img_suffix <- str_replace(folder_name, fixed(prefix_to_remove), "")
    
    # ------------------ 0. 提取 clean_summary.csv 第一行 ------------------
    clean_data <- read.csv(clean_data_path) # 默认 header=TRUE，自动把原本的表头作为列名
    first_row <- clean_data[1, , drop = FALSE] # 取第一行
    
    # 将样本名称作为新列加到第一行的最前面，防止合并后分不清对应哪个样本
    first_row <- cbind(Sample = img_suffix, first_row) 
    
    # 存入 list 中
    summary_list[[folder_name]] <- first_row
    
    # ------------------ 1. 饼状图 ------------------
    data <- data.frame(label=c("Clean reads in read1", "Discard reads"),
                       value=c(clean_data[1,3], clean_data[1,4]))
    
    data$pct <- paste0(round(data$value/sum(data$value) *100, 1), '%')
    
    pie <- ggplot(data, aes(x=c(1,1.5), y=value, fill=label)) +
      geom_bar(stat = 'identity', width = 8, size = 1.5, position ="stack", color="white") +
      geom_text(aes(x=1.2, y=sum(value)-cumsum(value)+value/2, label=pct), size=8) +
      scale_fill_manual(values=c("#CCCCCC", "#D01027")) +
      theme_bw() +
      theme(rect = element_rect(fill = "transparent"),
            plot.background = element_rect(fill = "transparent", color = NA),
            legend.title = element_blank(),
            legend.position = "right",
            legend.text = element_text(colour = 'black', size = 16),
            axis.text = element_blank(),
            axis.title = element_blank(),
            axis.ticks = element_blank(),
            panel.border = element_blank(),
            panel.grid = element_blank(),
            plot.title = element_text(hjust = 0.5, vjust=-5, size = 25)) +
      coord_polar(theta = 'y')
    
    # 拼接并保存饼状图（路径改为 output_dir）
    pie_filename <- file.path(output_dir, paste0("Raw reads classification_", img_suffix, ".png"))
    png(pie_filename, width = 300*8, height=300*6, res = 72*4, bg="transparent")
    print(pie)
    dev.off()
    
    # ------------------ 2. 碱基质量值与错误率 ------------------
    score_raw <- read.csv(score_data_path, header = FALSE)
    score_data = data.frame(x=1:150, score=as.numeric(score_raw[1,1:150])/as.numeric(score_raw[2,1:150]))
    
    p2 <- ggplot(score_data, aes(x=x,y=score)) +
      geom_point(size=1, color="#D01027") +
      geom_line(color="#D01027") +
      scale_y_continuous(name="Mean Quality",
                         sec.axis = sec_axis(~./100, name = 'Error Rate(%)', breaks = seq(0,0.4,0.05)),
                         expand = c(0,0), limits = c(0,42),
                         breaks = seq(0,40,5)) +
      xlab("Base Position ") +
      geom_point(data=score_data, aes(x=x, y=10^(-score/10)*100*100) ,color="#00913a", size=1) +
      geom_line(data=score_data, aes(x=x, y=10^(-score/10)*100*100), color="#00913a") +
      theme(panel.background = element_rect(fill = '#c2dcf2', colour = 'white'))
    
    # 拼接并保存折线图（路径改为 output_dir）
    line_filename <- file.path(output_dir, paste0("base_quality_and_error_rate_", img_suffix, ".png"))
    png(file = line_filename, width = 480*3, height = 480*2, res = 72*3)
    print(p2)
    dev.off()
    
  } else {
    message(paste("⚠️ 跳过:", folder_name, " (未找到对应文件)"))
  }
}

# ------------------ 3. 合并所有第一行数据并输出 ------------------
if (length(summary_list) > 0) {
  # 使用 dplyr 的 bind_rows 将 list 里的所有 dataframe 垂直合并
  merged_summary <- bind_rows(summary_list)
  
  # 保存到新建的输出文件夹中，去掉了 R 原生的行号 (row.names = FALSE)
  merged_csv_path <- file.path(output_dir, "clean_summary.csv")
  write.csv(merged_summary, file = merged_csv_path, row.names = FALSE)
  
  message(paste("✅ 全部任务完成！合并的数据及所有图片已保存至:", output_dir))
} else {
  message("⚠️ 未找到任何有效数据，未生成汇总表格。")
}