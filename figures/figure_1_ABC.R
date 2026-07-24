library(ggplot2)
library(dplyr)
library(readr)
#install.packages("ggExtra",  lib="/projappl/project_2011445/project_rpackages-4.4.0/", repos="https://cloud.r-project.org")
library(ggExtra, lib.loc="/projappl/project_2011445/project_rpackages-4.4.0/")
library(gridExtra)
library(grid)

#######Figure 1.A###############

# 1) Read
df <- read.table('/projappl/project_2011445/Finngen_GWAS_06-25/Fingenn_UKBB_Qx_06_10_25.tsv',
                 header = TRUE, sep = "\t", check.names = FALSE)

# 2) Labels + types
df <- df %>%
  mutate(
    Y = dplyr::case_when(
      Phenotype == "Random_phenotypes" & Set == "Top10%" ~ "Random (Top10%)",
      Phenotype == "Random_phenotypes" & Set == "Total"  ~ "Random (Total)",
      TRUE ~ Phenotype
    ),
    Type = case_when(
      Phenotype == "Random_phenotypes" ~ "Random (mean ± SE)",
      Set == "Top10%" ~ "Top 10% β SNPs",
      TRUE ~ "Total SNPs"
    )
  )

# 3) Order diseases by Top10% Qx (desc); keep Random rows at top
order_real <- df %>%
  filter(Phenotype != "Random_phenotypes", Set == "Top10%") %>%
  arrange(desc(Qx)) %>%
  pull(Phenotype)

y_levels <- c("Random (Top10%)", "Random (Total)", order_real)
df <- df %>% mutate(Y = factor(Y, levels = y_levels))

# 4) Plot params
threshold <- 3.83

# 5) Build plot
p1 <- ggplot() +
  # threshold
  geom_vline(xintercept = threshold, linetype = "dashed", color = "grey30") +
  
  # Random rows: mean ± SE horizontal bars + center point
  geom_errorbarh(
    data = df %>% filter(grepl("^Random", Y)),
    aes(y = Y, xmin = Qx - SE, xmax = Qx + SE),
    height = 0.2, color = "grey40", linewidth = 0.7
  ) +
  geom_point(
    data = df %>% filter(grepl("^Random", Y)),
    aes(x = Qx, y = Y),
    color = "grey40", size = 2.5
  ) +
  
  # Total SNPs: open blue circle
  geom_point(
    data = df %>% filter(Set == "Total", Phenotype != "Random_phenotypes"),
    aes(x = Qx, y = Y, color = "Total SNPs", fill = "Total SNPs"),
    shape = 21, stroke = 1, size = 3
  ) +
  # Top 10%: filled red circle
  geom_point(
    data = df %>% filter(Set == "Top10%", Phenotype != "Random_phenotypes"),
    aes(x = Qx, y = Y, color = "Top 10% β SNPs", fill = "Top 10% β SNPs"),
    shape = 21, stroke = 1, size = 3
  ) +
  
  # Legend colors (same breaks for color & fill so a single legend shows)
  scale_color_manual(
    name = NULL,
    breaks = c("Total SNPs", "Top 10% β SNPs"),
    values = c("Total SNPs" = "#146eb4", "Top 10% β SNPs" = "#ed1c24")
  ) +
  scale_fill_manual(
    name = NULL,
    breaks = c("Total SNPs", "Top 10% β SNPs"),
    values = c("Total SNPs" = "white",     # open
               "Top 10% β SNPs" = "#ed1c24") # filled
  ) +
  
  labs(
    x = "Polygenic divergence (Qx) Score",
    y = "Phenotypes"
  ) +
  theme_bw(base_size = 15) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(size = 0.2, colour = "grey85"),
    legend.position = c(0.97, 0.97),           # top-right
    legend.justification = c("right", "top"),
    legend.background = element_rect(fill = "white", color = "grey80"),
    legend.key = element_blank(),
    legend.text = element_text(size = 10)
  )

p1

# Save (optional)
ggsave("/projappl/project_2011445/Finngen_GWAS_06-25/Figure1A_Qx_topright.png", p, width = 7.5, height = 6.5, dpi = 300)
ggsave("/projappl/project_2011445/Finngen_GWAS_06-25/Figure1A_Qx_topright.pdf",  p, width = 7.5, height = 6.5)

#######Figure 1.B###############
ai_df <- read.table(
  "/projappl/project_2011445/Finngen_GWAS_06-25/candidates/lists/Autoimmune_Diseases_common.tsv",
  header = TRUE, sep = "\t", quote = "", comment.char = "", fill = TRUE
)

# ---- base scatter ----
thr <- quantile(abs(ai_df$beta), 0.90, na.rm = TRUE)
ai_df$sign <- ifelse(ai_df$beta <= thr, "Other", "Top 10%")

# Basic scatter with guide lines
p <- ggplot(ai_df, aes(x = beta, y = FINNGEN_af_alt, colour = sign)) +
  geom_hline(yintercept = 0.5, linetype = "dotted", colour="grey40") +
  geom_vline(xintercept = 0, linetype = "dashed", colour="grey40") +
  geom_point(alpha = 0.6, size = 2.1) +
  scale_colour_manual(values = c("Other" = "#146eb4", "Top 10%" = "#ed1c24")) +
  labs(
    x = "Effect size (β)",
    y = "Alternate allele frequency",
    colour = NULL
  ) +
  theme_bw(base_size = 15) +
  theme(
    legend.position = c(0.98, 0.98),
    legend.justification = c("right", "top"),
    legend.background = element_rect(fill = "white", colour = "grey85")
  )

# Add marginal densities (for β and allele frequency)
p_marg <- ggMarginal(
  p,
  type = "density",          # can use "histogram" if preferred
  groupFill = TRUE,          # separate densities by β sign
  groupColour = TRUE,
  size = 5
)

p_marg

#######Figure 1.BC###############
ht_df <- read.table(
  "//projappl/project_2011445/Finngen_GWAS_06-25/candidates/lists/Hypothyroidism_AI_common.tsv",
  header = TRUE, sep = "\t", quote = "", comment.char = "", fill = TRUE
)

# ---- base scatter ----
thr <- quantile(abs(ht_df$beta), 0.90, na.rm = TRUE)
ht_df$sign <- ifelse(ht_df$beta <= thr, "Other", "Top 10%")

# Basic scatter with guide lines
p2 <- ggplot(ht_df, aes(x = beta, y = FINNGEN_af_alt, colour = sign)) +
  geom_hline(yintercept = 0.5, linetype = "dotted", colour="grey40") +
  geom_vline(xintercept = 0, linetype = "dashed", colour="grey40") +
  geom_point(alpha = 0.6, size = 2.1) +
  scale_colour_manual(values = c("Other" = "#146eb4", "Top 10%" = "#ed1c24")) +
  labs(
    x = "Effect size (β)",
    y = "Alternate allele frequency",
    colour = NULL
  ) +
  theme_bw(base_size = 15) +
  theme(
    legend.position = c(0.98, 0.98),
    legend.justification = c("right", "top"),
    legend.background = element_rect(fill = "white", colour = "grey85")
  )

# Add marginal densities (for β and allele frequency)
p_marg2 <- ggMarginal(
  p2,
  type = "density",          # can use "histogram" if preferred
  groupFill = TRUE,          # separate densities by β sign
  groupColour = TRUE,
  size = 5
)

p_marg2




right_col <- arrangeGrob(p_marg, p_marg2, ncol = 1, heights = c(1, 1))
combined  <- arrangeGrob(p1, right_col, ncol = 2, widths = c(1.1, 1))

# Draw to screen
grid::grid.newpage(); grid::grid.draw(combined)

# Save combined figure
ggsave("/projappl/project_2011445/Finngen_GWAS_06-25/Figure1_ABC_combined.png",
       combined, width = 11, height = 6.5, dpi = 300)
ggsave("/projappl/project_2011445/Finngen_GWAS_06-25/Figure1_ABC_combined.pdf",
       combined, width = 11, height = 6.5)

































