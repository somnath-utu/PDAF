#!/bin/R
#Chindhe, Somnath

options(stringsAsFactors = FALSE)

# Paths
phenodir <- "//projappl/project_2011445/Finngen_GWAS_06-25/phenofile"
script_qx <- "/projappl/project_2011445/Finngen_GWAS_06-25/scripts/Qx/run_qx_test.R"
randomdir<- 
  
# Qx function
source(script_qx)

phenofiles <- list.files(phenodir, pattern = "\\.tsv$", full.names = TRUE)

all_results <- data.frame()

safe_run <- function(d) {
  if (is.null(d) || nrow(d) < 2) {
    return(list(QX=NA, p_value=NA, Z_FIN=NA, Z_UKBB=NA, Zst=NA, Zd=NA, L=nrow(d)))
  }
  tryCatch(run_qx_test(d),
           error = function(e) list(QX=NA, p_value=NA, Z_FIN=NA, Z_UKBB=NA, Zst=NA, Zd=NA, L=nrow(d)))
}

for (file in phenofiles) {
  cat("Processing:", file, "\n")
  
  # ---- Read & clean base ----
  df0 <- read.table(file, header = TRUE, sep = "\t", quote = "", comment.char = "", fill = TRUE)
  
  # Keep biallelic SNPs
  df0 <- df0[nchar(df0$ref) == 1 & nchar(df0$alt) == 1, ]
  
  # Require AF present
  df0 <- df0[df0$FINNGEN_af_alt != "" & df0$UKBB_af_alt != "", ]
  df0 <- df0[!is.na(df0$FINNGEN_af_alt) & !is.na(df0$UKBB_af_alt), ]
  
  # Coerce to numeric
  df0$FINNGEN_af_alt <- as.numeric(df0$FINNGEN_af_alt)
  df0$UKBB_af_alt    <- as.numeric(df0$UKBB_af_alt)
  df0$beta           <- as.numeric(df0$beta)
  
  # Drop rows with NA beta or AF after coercion
  df0 <- df0[is.finite(df0$FINNGEN_af_alt) & is.finite(df0$UKBB_af_alt) & is.finite(df0$beta), ]
  
  # ---- Subsets ----
  # Common-variant working set for tails/Qx
  df_common <- df0[
    df0$FINNGEN_af_alt >= 0.05 & df0$FINNGEN_af_alt <= 0.95 &
    df0$UKBB_af_alt    >= 0.0 & df0$UKBB_af_alt    <= 0.95, ]
  
  # Low-frequency set taken from the cleaned base (not from df_common)
  df_lowfreq <- df0[df0$FINNGEN_af_alt >= 0 & df0$FINNGEN_af_alt <= 0.10, ]
  
  # If too few SNPs, skip gracefully
  if (nrow(df_common) < 2 && nrow(df_lowfreq) < 2) {
    cat("  Skipping (too few SNPs after filters):", basename(file), "\n")
    next
  }
  
  # Tails (on common set)
  
  lower_cutoff <- as.numeric(quantile(df_common$beta, 0.1, na.rm = TRUE))
  upper_cutoff <- as.numeric(quantile(df_common$beta, 0.9, na.rm = TRUE))
  top10pct_lower     <- df_common[df_common$beta <= lower_cutoff, , drop=FALSE]
  top10pct_upper     <- df_common[df_common$beta >= upper_cutoff, , drop=FALSE]
  top10_two_tailed   <- rbind(top5pct_lower, top5pct_upper)
  
  cat ("GWAS name :", basename(file), "\n")
  print(top5pct_upper)
  print(top5pct_lower)
  
  # ---- Run Qx ----
  res_all        <- safe_run(df_common)
  res_top10_lower <- safe_run(top10pct_lower)
  res_top10_upper <- safe_run(top10pct_upper)
  res_top10_two   <- safe_run(top10_two_tailed)
  
  
  # ---- Collect ----
  pheno_name <- gsub("\\.tsv$", "", basename(file))
  result_df <- data.frame(
    Phenotype = pheno_name,
    Set = c("Total", "Top10%_TwoTailed", "Bottom10%", "Top10%"),
    QX = c(res_all$QX, res_top10_two$QX, res_top10_lower$QX, res_top10_upper$QX),
    p_value = c(res_all$p_value, res_top10_two$p_value, res_top10_lower$p_value, res_top10_upper$p_value),
    Z_FIN = c(res_all$Z_FIN, res_top10_two$Z_FIN, res_top10_lower$Z_FIN, res_top10_upper$Z_FIN),
    Z_UKBB = c(res_all$Z_UKBB, res_top10_two$Z_UKBB, res_top10_lower$Z_UKBB, res_top10_upper$Z_UKBB),
    Zst = c(res_all$Zst, res_top10_two$Zst, res_top10_lower$Zst, res_top10_upper$Zst),
    Zd = c(res_all$Zd, res_top10_two$Zd, res_top10_lower$Zd, res_top10_upper$Zd),
    SNPs = c(res_all$L, res_top10_two$L, res_top10_lower$L, res_top10_upper$L)
  )
  
  all_results <- rbind(all_results, result_df)
}

# ---- Save ----
outfile <- "/projappl/project_2011445/Finngen_GWAS_06-25/multigwas_Qx_summary_results_06_10_25_top10.tsv"
write.table(all_results, file = outfile, sep = "\t", quote = FALSE, row.names = FALSE)
cat("Qx results saved to:", outfile, "\n")
print(all_results)

############################plot results#########################
df_plot <- all_results %>%
  # Keep only the main SNP sets
  filter(Set %in% c("Total", "Top10%")) 


random_stat <- df_plot %>%
  filter(grepl("^Random", Phenotype, ignore.case = FALSE)) %>%
  group_by(Set) %>%
  summarise(
    Qx = mean(QX, na.rm = TRUE),
    SD = sd(QX, na.rm = TRUE),
    N = sum(!is.na(QX)),
    .groups = "drop"
  ) %>%
  mutate(
    SE = SD / sqrt(N),
    Phenotype = "Random_phenotypes"
  ) %>%
  select(Phenotype, Set, Qx, SE)

## 2) Extract Diseases (everything NOT starting with Random)
disease_stat <- df_plot %>%
  filter(!grepl("^Random", Phenotype)) %>%
  select(Phenotype, Set, Qx = QX) %>%
  mutate(SE = NA_real_)

## 3) Combine
final_table <- bind_rows(random_stat, disease_stat)
mutate()

# View

ggplot(final_table, aes(x = Phenotype, y = Qx, fill = Set)) +
  geom_bar(stat = "identity", position = position_dodge(0.9)) +
#  geom_text(aes(label = round(Qx, 2)),
#            position = position_dodge(0.9),
#            vjust = -0.5, size = 3) +
  geom_errorbar(aes(ymin = Qx - SE, ymax = Qx + SE),
                width = 0.2,
                position = position_dodge(0.9)) +
  geom_hline(yintercept = 3.83, linetype = "dashed", color = "grey40") +
  
  
  labs(
    title = "Polygenic Divergence (Qx) in AutoimmuneGWAS vrs random GWAS",
    x = "Phenotype",
    y = "Qx Score",
    fill = "SNP Set"
  ) +
  theme_minimal(base_size = ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_manual(values = c(
    "Total" = "#8FBBD9",      # soft sky blue
    "Top10%" = "#F4A582",     # peach / coral
    "Bottom10%" = "#91A3B2"   # pastel blue-green
  ))

# SORT BAR BASED TOP 10 Qx values
outfile <- "/projappl/project_2011445/Finngen_GWAS_06-25/Fingenn_UKBB_Qx_06_10_25_new.tsv"
write.table(final_table, file = outfile, sep = "\t", quote = FALSE, row.names = FALSE)
