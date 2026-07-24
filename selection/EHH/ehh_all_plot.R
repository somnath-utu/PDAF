library(reshape2)
library(ggplot2)

# Directory
ehh_dir <- "/projappl/project_2011445/Finngen_GWAS_06-25/selection/ehh/ehh_results/"
out_dir <- paste0(ehh_dir, "plots/")
dir.create(out_dir, showWarnings = FALSE)

# Files
files <- list.files(ehh_dir, pattern = "\\.ehh\\..*\\.out$", full.names = TRUE)

# Correct colors (matching data)
ehh_colors <- c("derived" = "red", "ancEHH" = "blue", "EHH" = "gray50")

for (file in files) {
  
  fname <- basename(file)
  name <- sub("\\.ehh.*", "", fname)
  
  cat("Plotting:", name, "\n")
  
  # Read
  ehh_data <- read.table(file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  
  # Rename derEHH to derived for plotting
  colnames(ehh_data)[colnames(ehh_data) == "derEHH"] <- "derived"
  
  # Choose x-axis: pdist or gdist
  x_axis <- "pdist"  # Change to "gdist" if needed
  ehh_data$pdist <- ehh_data$pdist / 1e6
  
  # Reshape data to long format
  ehh_long <- melt(ehh_data, id.vars = x_axis, 
                   measure.vars = c("derived", "ancEHH", "EHH"),
                   variable.name = "Type", value.name = "EHH_Value")
  
  # Rename labels for nicer legend
  ehh_long$Type <- factor(ehh_long$Type,
                          levels = c("derived", "ancEHH", "EHH"),
                          labels = c("Alternate Allle", "Reference Allele", "EHH"))
  
  # Plot
  p <- ggplot(ehh_long, aes(x = pdist, y = EHH_Value, color = Type)) +
    geom_line(linewidth = 1) +
    scale_color_manual(values = c("Alternate Allle" = "red",
                                  "Reference Allele" = "blue",
                                  "EHH" = "gray50")) +
    labs(x = "Distance from SNP (Mb)",
         y = "EHH",
         title = paste("EHH Decay -", name)) +
    theme_minimal() +
    theme(text = element_text(size = 14))
  
  # Save
  ggsave(filename = paste0(out_dir, name, ".png"),
         plot = p, width = 6, height = 5, dpi = 300)
}