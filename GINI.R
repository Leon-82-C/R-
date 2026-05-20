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


n_segments <- 100

gradient_data <- df %>%
  rowwise() %>%
  mutate(
    y_segment = list(seq(0, GiniIndex, length.out = n_segments + 1)),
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
