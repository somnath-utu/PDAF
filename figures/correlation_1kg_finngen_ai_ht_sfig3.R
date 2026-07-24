# Correlation plot between allele frequency and p1

library(ggpubr)

# 1) Read data
ai_xpdf <- read.table(
  "/projappl/project_2011445/Finngen_GWAS_06-25/selection/xpnsl/Autoimmune_Diseases_common_xpnsl_stat.tsv",
  header = TRUE, sep = "\t", quote = "", comment.char = "", fill = TRUE
)

# 2) Define Top 10% by |beta|
thr <- quantile(abs(ai_xpdf$beta), 0.90, na.rm = TRUE)
ai_xpdf$sign <- ifelse(abs(ai_xpdf$beta) >= thr, "Top 10%", "Other")

# 3) Drop NA rows in plotted columns
plot_df <- subset(ai_xpdf, !is.na(FINNGEN_af_alt) & !is.na(p1))

# 4) Plot
ggscatter(
  plot_df,
  x = "FINNGEN_af_alt",
  y = "p1",
  color = "#146eb4",      # same color for all dots
  add = "reg.line",       # add regression line
  conf.int = TRUE,        # show confidence interval
  add.params = list(color = "#ed1c24", fill = "gray70"),
  alpha = 0.8,
  size = 2
) +
  stat_cor(
    method = "pearson",
    label.x.npc = "left",
    label.y.npc = "top",
    label.sep = "\n"
  ) +
  labs(
    x = "AAF FinnGen",
    y = "AAF 1KGP-Finnish",
    title = "Autoimmune GWAS: FinnGen vs 1KGP-Finnish allele frequencies"
  ) +
  theme_pubr()

#########################################


library(ggpubr)

# 1) Read data
ht_xpdf <- read.table(
  "/projappl/project_2011445/Finngen_GWAS_06-25/selection/xpnsl/Hypothyroidism_AI_common_xpnsl_stat.tsv",
  header = TRUE, sep = "\t", quote = "", comment.char = "", fill = TRUE
)

# 2) Define Top 10% by |beta|
#thr <- quantile(abs(ai_xpdf$beta), 0.90, na.rm = TRUE)
#ht_xpdf$sign <- ifelse(abs(ai_xpdf$beta) >= thr, "Top 10%", "Other")

# 3) Drop NA rows in plotted columns
#plot_df <- subset(ht_xpdf, !is.na(FINNGEN_af_alt) & !is.na(p1))

# 4) Plot
ggscatter(
  ht_xpdf,
  x = "FINNGEN_af_alt",
  y = "p1",
  color = "#146eb4",      # same color for all dots
  add = "reg.line",       # add regression line
  conf.int = TRUE,        # show confidence interval
  add.params = list(color = "#ed1c24", fill = "gray70"),
  alpha = 0.8,
  size = 2
) +
  stat_cor(
    method = "pearson",
    label.x.npc = "left",
    label.y.npc = "top",
    label.sep = "\n"
  ) +
  labs(
    x = "AAF FinnGen",
    y = "AAF 1KGP-Finnish",
    title = "Hypothyroidism GWAS: FinnGen vs 1KGP-Finnish allele frequencies"
  ) +
  theme_pubr()
###########################
