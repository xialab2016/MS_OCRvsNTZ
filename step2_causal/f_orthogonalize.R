# Function to orthogonalize matrix X based on columns specified in keep_set
orthogonalize <- function(X, keep_set) {
  
  # Extract v1 and v2 columns as a matrix
  V <- as.matrix(X[, keep_set, drop = FALSE])  # Use drop=FALSE to ensure it's still a matrix
  
  # Compute the projection matrix for V
  projection <- V %*% solve(t(V) %*% V) %*% t(V)
  
  # Initialize an orthogonalized matrix with the same structure as X
  X_orthogonalized <- X
  
  # Fill the orthogonalized matrix
  for (col_name in colnames(X)) {
    if (!(col_name %in% keep_set)) {
      # Orthogonalize other columns against all features in keep_set
      X_orthogonalized[, col_name] <- X[, col_name] - projection %*% X[, col_name, drop = FALSE]
    }
  }
  
  return(X_orthogonalized)
}
