count <- read.csv('leukemia.new.csv')

filtered_data <- count %>%
  dplyr::filter(!startsWith(Gene, CtrlGene))
count <-filtered_data

gene_id_col <- "Gene"

sample_cols_to_analyze <- c("HL60.initial", "KBM7.initial","HL60.final", "KBM7.final")

existing_samples <- sample_cols_to_analyze[sample_cols_to_analyze %in% names(count)]
missing_samples <- sample_cols_to_analyze[!sample_cols_to_analyze %in% names(count)]


gene_summary <- count %>%
  group_by(!!sym(gene_id_col)) %>%
  summarise(across(all_of(existing_samples), ~all(. == 0)), .groups = 'drop')

total_genes_df <- data.frame(
  Sample = sample_cols_to_analyze,
  Totalgenes = sapply(sample_cols_to_analyze, function(col) {
    nrow(count)
  })
)
zero_counts <- colSums(gene_summary[existing_samples])

summary_df <- data.frame(
  Sample = names(zero_counts),
  ZeroReads = as.numeric(zero_counts)
)

print(summary_df)
