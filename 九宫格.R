SquareView_label<-function (df, ctrlname = "Control", treatname = "Treatment", 
          label = 0, label.top = TRUE, top = 5, genelist = c(), x_cut = NULL, 
          y_cut = NULL, slope = 1, intercept = NULL, auto_cut = FALSE, 
          auto_cut_x = auto_cut, auto_cut_y = auto_cut, auto_cut_diag = auto_cut, 
          groups = c("midleft", "topcenter", "midright", "bottomcenter"), 
          groupnames = paste0("Group", 1:length(groups)), legend.position = "none", 
          main = NULL, filename = NULL, width = 6, height = 4, ...) 
{
  requireNamespace("ggrepel", quietly = TRUE) || stop("need ggrepel package")
  if (!all(c(ctrlname, treatname) %in% colnames(df))) {
    stop("Sample names are not consistent with column names of df.")
  }
  if (label == 0) 
    df$Gene = rownames(df)
  else df$Gene = df[, label]
  df$x = rowMeans(df[, ctrlname, drop = FALSE])
  df$y = rowMeans(df[, treatname, drop = FALSE])
  df$diff = df$y - df$x
  if (length(x_cut) == 0) 
    x_cut = c(-CutoffCalling(df$x, 2), CutoffCalling(df$x, 
                                                     2))
  if (length(y_cut) == 0) 
    y_cut = c(-CutoffCalling(df$y, 2), CutoffCalling(df$y, 
                                                     2))
  if (length(intercept) == 0) 
    intercept = c(-CutoffCalling(df$y - slope * df$x, 2), 
                  CutoffCalling(df$y - slope * df$x, 2))
  if (length(x_cut) == 1) 
    x_cut = sort(c(-x_cut, x_cut))
  if (length(y_cut) == 1) 
    y_cut = sort(c(-y_cut, y_cut))
  if (length(intercept) == 1) 
    intercept = sort(c(-intercept, intercept))
  if (auto_cut_x) 
    x_cut = c(-CutoffCalling(df$x, auto_cut_x), CutoffCalling(df$x, 
                                                              auto_cut_x))
  if (auto_cut_y) 
    y_cut = c(-CutoffCalling(df$y, auto_cut_y), CutoffCalling(df$y, 
                                                              auto_cut_y))
  if (auto_cut_diag) 
    intercept = c(-CutoffCalling(df$y - slope * df$x, auto_cut_diag), 
                  CutoffCalling(df$y - slope * df$x, auto_cut_diag))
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
  mycolour = c("#377eb8", "#ff7f00", "#a65628", "#4daf4a", 
               "#005CB7", "#e41a1c", "#984ea3", "#f781bf", "gray80")
  names(mycolour) = c("topleft", "topcenter", "topright", 
                      "midleft", "midright", "bottomleft", "bottomcenter", 
                      "bottomright", "Others")
  names(groupnames) = groups
  df$text = df$Gene
  df$rank = top + 1
  idx = df$group == "topleft"
  df$rank[idx] = rank((df$x - df$y)[idx])
  idx = df$group == "topcenter"
  df$rank[idx] = rank(-df$y[idx])
  idx = df$group == "topright"
  df$rank[idx] = rank((-df$x - df$y)[idx])
  idx = df$group == "midleft"
  df$rank[idx] = rank((df$x)[idx])
  idx = df$group == "midright"
  df$rank[idx] = rank((-df$x)[idx])
  idx = df$group == "bottomleft"
  df$rank[idx] = rank((df$x + df$y)[idx])
  idx = df$group == "bottomcenter"
  df$rank[idx] = rank(df$y[idx])
  idx = df$group == "bottomright"
  df$rank[idx] = rank((df$y - df$x)[idx])
  df$text[df$rank > top & !(df$Gene %in% genelist)] = NA
  df$group = factor(df$group, levels = c(groups, "Others"))
  tmp = ifelse(label.top, 0.1, 5e-02)
  x_min = round(min(df$x[df$group != "Others"]), 2) - tmp
  x_max = round(max(df$x[df$group != "Others"]), 2) + tmp
  y_min = round(min(df$y[df$group != "Others"]), 2) - tmp
  y_max = round(max(df$y[df$group != "Others"]), 2) + tmp
  gg = df
  label_gg = gg[!is.na(gg$text), ]
  
  # ---------- MODIFICATION START ----------
  
  p = ggplot(gg, aes_string(x = "x", y = "y", colour = "group"))
  p = p + geom_jitter(size = 1, alpha = 0.8)
  p = p + scale_color_manual(values = mycolour, labels = groupnames)
  p = p + geom_vline(xintercept = x_cut[2], linetype = "dotted")
  p = p + geom_vline(xintercept = x_cut[1], linetype = "dotted")
  p = p + geom_hline(yintercept = y_cut[2], linetype = "dotted")
  p = p + geom_hline(yintercept = y_cut[1], linetype = "dotted")
  if (!all(intercept == 0)) 
    p = p + geom_abline(slope = 1, intercept = intercept, 
                        linetype = "dotted")
  p = p + labs(x = "Control", y = "Treatment")
  if (label.top) 
    # The key change is here: color is now an aesthetic mapped to the 'group'
    p = p + ggrepel::geom_text_repel(aes_string(x = "x", 
                                                y = "y", label = "Gene", colour = "group"), 
                                     data = label_gg,
                                     show.legend = FALSE) # Hide legend for text to avoid duplication
  
  # ---------- MODIFICATION END ----------
  
  if ("topleft" %in% groups) 
    p = p + annotate("text", color = "red", x = x_cut[1], 
                     y = max(gg$y), vjust = 0, hjust = 3, label = sum(gg$group == 
                                                                        "topleft"))
  if ("topcenter" %in% groups) 
    p = p + annotate("text", color = "red", x = 0, y = max(gg$y), 
                     vjust = 0, hjust = 0, label = sum(df$group == "topcenter"))
  if ("topright" %in% groups) 
    p = p + annotate("text", color = "red", x = x_cut[2], 
                     y = max(gg$y), vjust = 0, hjust = -3, label = sum(df$group == 
                                                                         "topright"))
  if ("midleft" %in% groups) 
    p = p + annotate("text", color = "red", x = min(gg$x), 
                     y = 0, vjust = 0, hjust = -1, label = sum(df$group == 
                                                                 "midleft"))
  if ("midright" %in% groups) 
    p = p + annotate("text", color = "red", x = max(gg$x), 
                     y = 0, vjust = 0, hjust = 1, label = sum(df$group == 
                                                                "midright"))
  if ("bottomleft" %in% groups) 
    p = p + annotate("text", color = "red", x = x_cut[1], 
                     y = min(gg$y), vjust = 0, hjust = 3, label = sum(df$group == 
                                                                        "bottomleft"))
  if ("bottomcenter" %in% groups) 
    p = p + annotate("text", color = "red", x = 0, y = min(gg$y), 
                     vjust = 0, hjust = 0, label = sum(df$group == "bottomcenter"))
  if ("bottomright" %in% groups) 
    p = p + annotate("text", color = "red", x = x_cut[2], 
                     y = min(gg$y), vjust = 0, hjust = -3, label = sum(df$group == 
                                                                         "bottomright"))
  p = p + theme(legend.key = element_rect(fill = "transparent"))
  p = p + theme_bw(base_size = 14)
  p = p + theme(plot.title = element_text(hjust = 0.5))
  p = p + theme(legend.title = element_blank())
  p = p + theme(legend.position = legend.position)
  if (!is.null(filename)) {
    write.table(p$data, gsub("\\....$", ".txt", filename), 
                sep = "\t", quote = FALSE, row.names = FALSE)
    ggsave(filename, p, units = "in", width = width, height = height, 
           ...)
  }
  return(p)
}