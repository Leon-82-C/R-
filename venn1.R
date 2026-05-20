
library(dplyr)
library(readr)
library(eulerr)
library(ggplot2) 



vdata<-melt (c1)
vdata<-vdata%>%group_by(Gene,variable)


merged_data <- vdata %>%
  group_by(Gene, variable) %>%
  summarize(merged_value = sum(value, na.rm = TRUE)) 

vdata<-as.data.frame(merged_data)
value_threshold <- 1000



genes_gfp1_gt1000 <- vdata[(vdata['variable'] == "FS1") & (vdata['merged_value'] > value_threshold)]


genes_gfp2_gt1000 <- vdata[(vdata['variable'] == "FS2") & (vdata['merged_value'] > value_threshold)]
  

  intersection_genes <- intersect(genes_gfp1_gt1000, genes_gfp2_gt1000)
  count_intersection <- length(intersection_genes)
  

  count_gfp1_only <- length(setdiff(genes_gfp1_gt1000, genes_gfp2_gt1000))
  

  count_gfp2_only <- length(setdiff(genes_gfp2_gt1000, genes_gfp1_gt1000))

  set_name_gfp1 <- paste0("FS1\n(value > ", value_threshold, ")") # 使用 \n 换行使标签更美观
  set_name_gfp2 <- paste0("FS2\n(value > ", value_threshold, ")")
  

  euler_input_vector <- c()
  has_gfp1_only = FALSE
  has_gfp2_only = FALSE
  has_intersection = FALSE
  
  if (count_gfp1_only > 0 || count_intersection > 0) { # 如果Set1本身非空
    euler_input_vector[set_name_gfp1] <- count_gfp1_only
    has_gfp1_only = TRUE
  }
  if (count_gfp2_only > 0 || count_intersection > 0) { # 如果Set2本身非空
    euler_input_vector[set_name_gfp2] <- count_gfp2_only
    has_gfp2_only = TRUE
  }
  if (count_intersection > 0) {
    euler_input_vector <- c() 
    if (count_gfp1_only > 0) euler_input_vector[set_name_gfp1] <- count_gfp1_only
    if (count_gfp2_only > 0) euler_input_vector[set_name_gfp2] <- count_gfp2_only
    if (count_intersection > 0) euler_input_vector[paste0(set_name_gfp1, "&", set_name_gfp2)] <- count_intersection
    has_intersection = TRUE
  }
  


    fit <- euler(euler_input_vector, shape = "ellipse") 

    p3<-euler_plot <- plot(fit,
                       quantities = list(type = c("counts", "percent"), cex = 0.9), 
                       labels = list(font = 2, cex = 1), 
                       fills = list(fill = c("#0073C2FF", "#EFC000FF", "#CD534CFF"), alpha = 0.6), 
                       legend = FALSE 
    ) 
    
print(p3)
ggsave('FS1_2_venn_1000.png',p3)


value_threshold <- 10000
genes_gfp1_gt10000 <- vdata[(vdata['variable'] == "FS3") & (vdata['merged_value'] > value_threshold)]


genes_gfp2_gt10000 <- vdata[(vdata['variable'] == "FS4") & (vdata['merged_value'] > value_threshold)]


intersection_genes <- intersect(genes_gfp1_gt10000, genes_gfp2_gt10000)
count_intersection <- length(intersection_genes)


count_gfp1_only <- length(setdiff(genes_gfp1_gt10000, genes_gfp2_gt10000))


count_gfp2_only <- length(setdiff(genes_gfp2_gt10000, genes_gfp1_gt10000))

set_name_gfp1 <- paste0("FS3\n(value > ", value_threshold, ")") # 使用 \n 换行使标签更美观
set_name_gfp2 <- paste0("FS4\n(value > ", value_threshold, ")")


euler_input_vector <- c()
has_gfp1_only = FALSE
has_gfp2_only = FALSE
has_intersection = FALSE

if (count_gfp1_only > 0 || count_intersection > 0) { # 如果Set1本身非空
  euler_input_vector[set_name_gfp1] <- count_gfp1_only
  has_gfp1_only = TRUE
}
if (count_gfp2_only > 0 || count_intersection > 0) { # 如果Set2本身非空
  euler_input_vector[set_name_gfp2] <- count_gfp2_only
  has_gfp2_only = TRUE
}
if (count_intersection > 0) {
  euler_input_vector <- c() 
  if (count_gfp1_only > 0) euler_input_vector[set_name_gfp1] <- count_gfp1_only
  if (count_gfp2_only > 0) euler_input_vector[set_name_gfp2] <- count_gfp2_only
  if (count_intersection > 0) euler_input_vector[paste0(set_name_gfp1, "&", set_name_gfp2)] <- count_intersection
  has_intersection = TRUE
}



fit <- euler(euler_input_vector, shape = "ellipse") 

p4<-euler_plot <- plot(fit,
                       quantities = list(type = c("counts", "percent"), cex = 0.9), 
                       labels = list(font = 2, cex = 1), 
                       fills = list(fill = c("#0073C2FF", "#EFC000FF", "#CD534CFF"), alpha = 0.6), 
                       legend = FALSE 
) 

print(p4)
ggsave('FS3_4_venn_10000.png',p4)

    
#ggsave('FS3_4.png',p5)

#ggsave('FS.png',p)


#p5<-grid.arrange(p1,p2,p3,p4,ncol=2)
#print(p5) 


