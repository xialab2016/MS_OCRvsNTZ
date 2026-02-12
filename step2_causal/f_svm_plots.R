plot_tsne_results <- function(X_train, X_new, predictions) {
  library(Rtsne)
  library(dplyr)
  library(ggplot2)
  library(here)
  
  combined <- rbind(X_train, X_new)
  tsne_result <- Rtsne(combined, dims = 2, perplexity = 30, verbose = FALSE, max_iter = 500)
  
  tsne_data <- data.frame(
    Dim1 = tsne_result$Y[,1],
    Dim2 = tsne_result$Y[,2]
  )
  
  n_train <- nrow(X_train)
  group_labels <- c(
    rep("OCR+NTZ", n_train),
    ifelse(predictions, "RTX (inlier)", "RTX (outlier)")
  )
  tsne_data$Group <- factor(group_labels, levels = c("OCR+NTZ", "RTX (inlier)", "RTX (outlier)"))
  tsne_data <- tsne_data %>%
    arrange(factor(Group, levels = c("OCR+NTZ", "RTX (outlier)", "RTX (inlier)")))
  
  p <- ggplot(tsne_data, aes(x = Dim1, y = Dim2, color = Group, shape = Group)) +
    geom_point(size = 2, alpha = 0.8) +
    scale_color_manual(values = c("OCR+NTZ" = "#1f77b4", "RTX (inlier)" = "#2ca02c", "RTX (outlier)" = "#d62728")) +
    scale_shape_manual(values = c("OCR+NTZ" = 16, "RTX (inlier)" = 8, "RTX (outlier)" = 17)) +
    theme_minimal(base_size = 14) +
    labs(x = "t-SNE 1", y = "t-SNE 2", color = "Data Group", shape = "Data Group") +
    theme(
      legend.title = element_text(size = 13),
      legend.text = element_text(size = 12),
      axis.title = element_text(size = 14),
      axis.text = element_text(size = 12)
    )
  
  ggsave(here("Results", "BCD_NTZ_0427", "Baseline", "rtx_svm_tsne_plot.png"), plot = p, width = 8, height = 5, dpi = "print")
}


plot_umap_results <- function(X_train, X_new, predictions) {
  library(uwot)
  library(dplyr)
  library(ggplot2)
  library(here)
  
  combined <- rbind(X_train, X_new)
  umap_result <- umap(combined, n_neighbors = 15, min_dist = 0.1, metric = "euclidean")
  
  umap_data <- data.frame(
    UMAP1 = umap_result[,1],
    UMAP2 = umap_result[,2]
  )
  
  n_train <- nrow(X_train)
  group_labels <- c(
    rep("OCR+NTZ", n_train),
    ifelse(predictions, "RTX (inlier)", "RTX (outlier)")
  )
  umap_data$Group <- factor(group_labels, levels = c("OCR+NTZ", "RTX (inlier)", "RTX (outlier)"))
  umap_data <- umap_data %>%
    arrange(factor(Group, levels = c("OCR+NTZ", "RTX (outlier)", "RTX (inlier)")))
  
  p <- ggplot(umap_data, aes(x = UMAP1, y = UMAP2, color = Group, shape = Group)) +
    geom_point(size = 2, alpha = 0.8) +
    scale_color_manual(values = c("OCR+NTZ" = "#1f77b4", "RTX (inlier)" = "#2ca02c", "RTX (outlier)" = "#d62728")) +
    scale_shape_manual(values = c("OCR+NTZ" = 16, "RTX (inlier)" = 8, "RTX (outlier)" = 17)) +
    theme_minimal(base_size = 14) +
    labs(x = "UMAP 1", y = "UMAP 2", color = "Data Group", shape = "Data Group") +
    theme(
      legend.title = element_text(size = 13),
      legend.text = element_text(size = 12),
      axis.title = element_text(size = 14),
      axis.text = element_text(size = 12)
    )
  
  ggsave(here("Results", "BCD_NTZ_0427", "Baseline", "rtx_svm_umap_plot.png"), plot = p, width = 8, height = 5, dpi = "print")
}


