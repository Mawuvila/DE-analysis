# DE-analysis
Analyzing DEGs from an EdgeR output 
# Load libraries
install.packages("ggplot2")
install.packages("dplyr")
install.packages("ggrepel")
library(ggplot2)
library(dplyr)
library(ggrepel)

# Set working directory

setwd("C:\\Users\\path.to.your.folder")

# Read differential expression file

deg <- read.table("GSE137721_DE_CochWT-CochKI.txt",
                  header = TRUE,
                  sep = "\t",
                  stringsAsFactors = FALSE)
head(deg)
str(deg)
colnames(deg)

# Remove NA values
deg <- deg %>% filter(!is.na(padj))




##############################################################
# Create volcano plot variables
##############################################################
deg <- deg %>%
  mutate(
    negLog10Padj = -log10(padj),
    regulation = case_when(
      padj < 0.05 & log2FoldChange > 0.5 ~ "Up",
      padj < 0.05 & log2FoldChange < -0.5 ~ "Down",
      TRUE ~ "NotSig"
    )
  )

# Volcano plot
volcano <- ggplot(deg, aes(x = log2FoldChange, y = negLog10Padj, color = regulation)) +
  geom_point(alpha = 0.7, size = 2) +
  scale_color_manual(values = c(
    "Up" = "red",
    "Down" = "blue",
    "NotSig" = "grey"
  )) +
  geom_vline(xintercept = c(-0.5,0.5), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  theme_minimal() +
  labs(
    title = "Volcano Plot: CochWT vs CochKI",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-value"
  )

print(volcano)

# Label top genes
topgenes <- deg %>%
  arrange(padj) %>%
  head(10)

volcano +
  geom_text_repel(data = topgenes,
                  aes(label = external_gene_name),
                  size = 4)

# Save plot
ggsave("Volcano_plot_CochWT_vs_CochKI.png",
       width = 8,
       height = 6,
       dpi = 300)


##############################################################
### top DEG
##############################################################
# Load libraries
library(ggplot2)
library(dplyr)


# Get top 10 upregulated genes
top_up <- deg %>%
  arrange(desc(log2FoldChange)) %>%
  head(10)

# Get top 10 downregulated genes
top_down <- deg %>%
  arrange(log2FoldChange) %>%
  head(10)

# Combine datasets
top_genes <- bind_rows(top_up, top_down)

# Order genes for plotting
top_genes$external_gene_name <- factor(
  top_genes$external_gene_name,
  levels = top_genes$external_gene_name[order(top_genes$log2FoldChange)]
)

# Plot bar graph
barplot <- ggplot(top_genes,
                  aes(x = external_gene_name,
                      y = log2FoldChange,
                      fill = log2FoldChange > 0)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  scale_fill_manual(values = c("blue", "red")) +
  theme_minimal() +
  labs(
    title = "Top 10 Upregulated and Downregulated Genes",
    x = "Gene",
    y = "Log2 Fold Change"
  )

print(barplot)

# Save plot
ggsave("Top20_DEG_barplot.png",
       width = 8,
       height = 6,
       dpi = 300)







##############################################################
### This is optional
##############################################################
library(dplyr)
library(pheatmap)

setwd("/Users/Path.to.your.folder")

# Load DE results
deg <- read.table("GSE137721_DE_CochWT-CochKI.txt",
                  header=TRUE,
                  sep="\t")

deg <- deg %>% filter(!is.na(padj))

# Top 10 up and down genes
top_up <- deg %>% arrange(desc(log2FoldChange)) %>% head(10)
top_down <- deg %>% arrange(log2FoldChange) %>% head(10)

top_genes <- bind_rows(top_up, top_down)

gene_list <- top_genes$external_gene_name

# Load normalized expression matrix
expr <- read.table(
  "GSE137721_DESeq2_normalized_RegularizedLogtransformedData.txt",
  header=TRUE,
  sep="\t"
)

# Select genes
expr_subset <- expr %>%
  filter(external_gene_name %in% gene_list)

# Correct sample column names
samples <- c(
  "KI.3065_S4",
  "KI.3066_S5",
  "KI.3069_S6",
  "wt.1063_S3",
  "wt.2044_S1",
  "wt.3051_S2"
)

# Expression matrix
heatmap_matrix <- as.matrix(expr_subset[, samples])

rownames(heatmap_matrix) <- expr_subset$external_gene_name

# Sample annotation
annotation <- data.frame(
  Condition=c("KI","KI","KI","WT","WT","WT")
)

rownames(annotation) <- samples

# Plot heatmap
pheatmap(
  heatmap_matrix,
  scale="row",
  annotation_col=annotation,
  cluster_rows=TRUE,
  cluster_cols=TRUE,
  color=colorRampPalette(c("blue","white","red"))(50),
  main="Top 20 Differentially Expressed Genes"
)
