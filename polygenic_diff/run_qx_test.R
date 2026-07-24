#!/bin/R
#Chindhe, Somnath
# R function created to perform polygenic differntiation on Meta-GWAS
run_qx_test <- function(df, beta_col = "beta", freq1_col = "FINNGEN_af_alt",
                        freq2_col = "UKBB_af_alt", snp_id_col = "rsids",
                        pop_names = c("FINNGEN", "UKBB")) {
  
  # Step 0: Filter for SNPs and complete data
  df <- df[nchar(df$ref) == 1 & nchar(df$alt) == 1, ]
  df <- df[df[[freq1_col]] != "" & df[[freq2_col]] != "", ]
  df <- df[!is.na(df[[freq1_col]]) & !is.na(df[[freq2_col]]), ]
  
  # Step 1: Create allele frequency matrix (pops x SNPs)
  p_mat <- t(as.matrix(df[, c(freq1_col, freq2_col)]))
  colnames(p_mat) <- df[[snp_id_col]]
  rownames(p_mat) <- pop_names
  
  # Step 2: Effect sizes
  a <- df[[beta_col]]
  
  # Step 3: Mean allele frequency per SNP
  phi <- colMeans(p_mat)
  
  # Step 4: Polygenic scores Z = 2 * p_mat %*% a
  Z <- as.vector(2 * (p_mat %*% a))
  names(Z) <- rownames(p_mat)
  
  # Step 5: Mean polygenic score (mu)
  mu <- 2 * sum(a * phi)
  
  # Step 6: Additive genetic variance (VA)
  VA <- 2 * sum(a^2 * phi * (1 - phi))
  
  # Step 7: Normalized allele frequency deviations
  X <- sweep(p_mat, 2, phi) / sqrt(phi * (1 - phi))
  
  # Step 8: Coancestry matrix F
  L <- ncol(X)
  F <- (X %*% t(X)) / (L - 1)
  F_INV <- solve(F)
  
  # Step 9: QX statistic
  Zc <- Z - mu
  QX <- as.numeric(t(Zc) %*% F_INV %*% Zc) / (2 * VA)
  
  # Step 10: p-value
  df_pop <- length(Z) - 1
  p_value <- pchisq(QX, df = df_pop, lower.tail = FALSE)
  
  # Step 11: Divergence metrics
  Z_FIN <- Z[pop_names[1]]
  Z_UKBB <- Z[pop_names[2]]
  F_FINFIN <- F[pop_names[1], pop_names[1]]
  Zst <- (Z_FIN - Z_UKBB) / mu
  Zd <- (Z_FIN - mu) / sqrt(2 * VA * F_FINFIN)
  
  # Return named list
  return(list(
    QX = QX,
    p_value = p_value,
    mu = mu,
    VA = VA,
    Z_FIN = Z_FIN,
    Z_UKBB = Z_UKBB,
    Zst = Zst,
    Zd = Zd,
    L = L,
    F_matrix = F
  ))
}
