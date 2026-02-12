library(umap)
library(pls)
library(ggplot2)

pls_umap_visualization <- function(X, Y, treatment_desc, n_pls = 5, umap_config = umap::umap.defaults) {

  X <- as.data.frame(X)
  Y <- as.numeric(Y)
  
  # Step 1: Supervised Dimensionality Reduction using PLS
  pls_model <- plsr(Y ~ ., data = X, ncomp = n_pls, scale = FALSE)
  pls_scores <- scores(pls_model)[, 1:n_pls, drop = FALSE]
  
  
  # Step 2: Unsupervised Reduction with UMAP
  umap_result <- umap(pls_scores, config = umap_config)
  umap_embedding <- as.data.frame(umap_result$layout)
  colnames(umap_embedding) <- c("UMAP1", "UMAP2")
  umap_embedding$Label <- treatment_desc
  
  custom_colors <- c(
    "NTZ" = "#7CAE00",
    "RTX" = "#F8766D",
    "OCR" = "#00BFC4",
    "RTX-outlier" = "#C77CFF"
  )
  
  # Reorder factor levels so RTX and RTX-outlier come last (plot last = top layer)
  unique_labels <- unique(umap_embedding$Label)
  ordered_levels <- c( setdiff(unique_labels, c("RTX", "RTX-outlier")),"RTX", "RTX-outlier")
  
  umap_embedding$Label <- factor(umap_embedding$Label, levels = ordered_levels)
  
  # Plot
  p <- ggplot(umap_embedding, aes(x = UMAP1, y = UMAP2, color = Label)) + 
    geom_point(size = 2, alpha = 0.9) + 
    scale_color_manual(values = custom_colors) +
    labs(
      title = "",
      x = "UMAP Dimension 1", y = "UMAP Dimension 2",
      color = "Label"
    ) +
    theme_minimal()
  
  print(p)  # Optional, shows plot in interactive sessions
  ggsave(here("Results", results_subdir, "Baseline", "rtx_svm_outlier_detection_plot.png"), plot = p)
}
