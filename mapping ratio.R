library(ggplot2)
library(reshape2)
library(scales) 
library(dplyr) 
library(tidyr)

proj = 'CRK25-013_EPIC-0718'
dir = 'CRK25-013_EPIC-0718'
outdir = file.path("E://work/CRISPR文库分析/MAGeCKFlute", paste0("MAGeCKFlute_", dir))
file = file.path(outdir, paste0(proj, '.countsummary.csv'))
df <- read.csv(file)

df$unMapped <- df$Reads - df$Mapped

df_plot_data <- df %>%
  select(Label, Mapped, unMapped) %>%
  melt(id.vars = "Label",           
       measure.vars = c("unMapped", "Mapped"), 
       variable.name = "ReadType",  
       value.name = "Count")        

df_plot_data$ReadType <- factor(df_plot_data$ReadType,
                                levels = c("unMapped", "Mapped"))


df_labels_data <- df %>%
  select(Label, Reads, Mapped, unMapped) %>%
  mutate(prop_Mapped = Mapped / Reads,
         prop_unMapped = unMapped / Reads) %>%
  
  melt(id.vars = c("Label", "Reads"),
       measure.vars = c("unMapped", "Mapped"),
       variable.name = "ReadType",
       value.name = "Count") %>%
  
  mutate(Proportion = Count / Reads)

df_labels_data$ReadType <- factor(df_labels_data$ReadType,
                                  levels = c("unMapped", "Mapped"))

df_labels_pos <- df_labels_data %>%
  
  arrange(Label, ReadType) %>%
  group_by(Label) %>%
  mutate(y_pos = cumsum(Count) - (0.5 * Count)) %>%
  ungroup()

df_labels_pos$y_pos  <-  df_labels_pos$Reads - df_labels_pos$y_pos

p1 <- ggplot(df_plot_data, aes(x = Label, y = Count, fill = ReadType)) +
  
  geom_bar(stat = "identity",   
           position = "stack", 
           width = 0.7) +      
  
  labs(title = "Mapping Ratio",
       x = "Sample",
       y = "Reads") +
  
  
  scale_fill_manual(
    values = c("Mapped" = "#D01027", "unMapped" = "#666"), 
    name = "Reads Type",
    labels = c("Mapped" = "Mapped Reads", "unMapped" = "unMapped Reads") 
  ) +
  
  
  geom_text(data = df_labels_pos,
            aes(y = y_pos,       
                label = scales::percent(Proportion, accuracy = 0.1)), 
            color = "white", 
            size = 2) +      
  
  theme_minimal() +
  
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1), 
    plot.title = element_text(hjust = 0.5),             
    legend.title = element_text(face = "bold"),         
    legend.text = element_text(size = 10)               
  )


ggsave("Mapping ratio.png", 
       p1, width = 5, height = 4)



n_segments <- 100

gradient_data <- df %>%
  rowwise() %>%
  mutate(
    # 为每个Label生成 n_segments 个小的y值分段
    y_segment = list(seq(0, GiniIndex, length.out = n_segments + 1)),
    # 对应的颜色权重（0到1，用于颜色插值）
    color_weight = list(seq(0, 1, length.out = n_segments + 1))
  ) %>%
  ungroup() %>%
  unnest(cols = c(y_segment, color_weight)) %>%
  mutate(y_min = y_segment,
         y_max = lead(y_segment),
         gradient_value = y_min / GiniIndex
  ) %>%
  filter(!is.na(y_max) & GiniIndex > 0) 

p2 <- ggplot(gradient_data, aes(x = Label)) +
  geom_rect(aes(xmin = as.numeric(factor(Label)) - 0.5 * 0.5, 
                xmax = as.numeric(factor(Label)) + 0.5 * 0.5, 
                ymin = y_min,
                ymax = y_max,
                fill = gradient_value),
            color = NA) +
  
  labs(title = "Evenness of sgRNA reads",
       x = "Sample Label",
       y = "GINI Index") +
  scale_fill_gradient(
    low = "#D01027",      
    high = "#D0102725",   
    guide = "colorbar"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5),
    legend.position = "none"
  )


ggsave("GINI.png", 
       p2, width = 5, height = 4)
