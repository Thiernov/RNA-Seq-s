# RNA-seq differential expression analysis
#
# Portfolio-safe version.
# This script presents an RNA-seq differential expression workflow using DESeq2.
# The analysis structure was kept unchanged from the working academic script.
# Only comments and display labels were cleaned for public portfolio use.
#
# Confidentiality note:
# Input data are not included because the original files came from an academic project.
# To run the script, place example, simulated or public RNA-seq count files in the data/ folder.
# Do not upload private count tables, metadata files, result objects or laboratory data to GitHub.
#
# Expected input files:
# - data/metadata.tsv
# - compressed count tables in the data/ folder matching the pattern "*tsv.gz"
#
# Main workflow:
# - import count tables and sample metadata
# - create a DESeq2 object
# - filter low-expression genes
# - perform PCA quality control
# - test treatment effects and interaction effects
# - visualize results with volcano plots and normalized-count plots
# - run GO and KEGG enrichment analyses
#
# Dependencies: tidyverse, DESeq2, ExploreModelMatrix, EnhancedVolcano,
# org.Hs.eg.db, AnnotationDbi, ggpubr and clusterProfiler.

# ---- Setup ----
# Configure basic knitting options and avoid conflicts with the dplyr select function.
knitr::opts_chunk$set(warning = FALSE, message = FALSE)
select <- dplyr::select

# ---- Load packages ----
# Load all R packages required for RNA-seq differential expression, annotation, visualization and enrichment analyses.
library(tidyverse)
library(DESeq2)
library(ExploreModelMatrix)
library(EnhancedVolcano)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(ggpubr)
library(clusterProfiler)

# ---- Import count data and metadata ----
# Read the count files and metadata, clean sample names, build the count matrix, and create the initial DESeq2 object.
samples <- list.files("data",
                      pattern = "*tsv.gz",
                      full.names = TRUE)

counts <- read_tsv(file = samples[1]) %>%
  select(Geneid, ends_with('.bam'))

for (sample in samples[-1]){
  tmp <- read_tsv(sample) %>%
    select(ends_with('.bam'))
  counts <- cbind(counts, tmp)}

names(counts) <- sub(pattern = ".bam$", '', names(counts))
names(counts) <- sub(pattern = "../processed_data/bam/", '', names(counts))

count_matrix <- counts %>%
  column_to_rownames(var = "Geneid") %>%
  as.matrix()

metadata <- read_tsv("data/metadata.tsv") %>%
  as.data.frame()

rownames(metadata) <- metadata$sample

metadata <- metadata %>%
  arrange(treatment, condition) %>%
  mutate(name = paste0(substr(treatment, 1, 5), '_', condition, '_', 1:3),
         group = paste0(substr(treatment, 1, 5), '_', condition))

colData <- metadata[colnames(count_matrix), ]

colData$treatment <- as.factor(colData$treatment)
colData$condition <- as.factor(colData$condition)

colData

dds <- DESeqDataSetFromMatrix(countData = count_matrix,
                              colData = colData,
                              design = ~ 1)
head(assay(dds), 3)
dim(dds)

# ---- Filter low-expression genes ----
# Remove genes with no counts or very low expression before fitting the DESeq2 model.
# Remove rows from the matrix where all counts are zero.
dds_wo_filtering <- dds

dds <- dds[rowSums(assay(dds)) > 0, ]

dim(dds)

# Apply a second filtering step based on the smallest experimental group.
# The minimum number of samples is based on the smallest treatment group.
group_variable <- "treatment"
group_values <- colData(dds)[, group_variable, drop = FALSE]
group_counts <- table(group_values)
smallest_group <- min(group_counts)
smallestGroupSize <- as.numeric(smallest_group)

keep <- rowSums(counts(dds) >= 5) >= smallestGroupSize
dds <- dds[keep,]

dim(dds)

dds <- DESeq(dds)

# ---- Check gene types after filtering ----
# Compare gene biotypes before and after filtering to understand which categories were mostly removed.
rownames(dds_wo_filtering) %>%
  as_tibble() %>%
  mutate(genetype = mapIds(org.Hs.eg.db,
                           keys = value,
                           column = "GENETYPE",
                           keytype = "ENSEMBL")) %>%
  pull(genetype) %>% table()

rownames(dds) %>%
  as_tibble() %>%
  mutate(genetype = mapIds(org.Hs.eg.db,
                           keys = value,
                           column = "GENETYPE",
                           keytype = "ENSEMBL")) %>%
  pull(genetype) %>% table()

# ---- Principal component analysis ----
# Transform and visualize the count data with PCA, then set the interaction design for the DESeq2 model.
rld <- rlogTransformation(dds)

pca_data <- plotPCA(rld,
                    intgroup = c("condition", "treatment", "sizeFactor"),
                    returnData = TRUE)
percentVar <- round(100 * attr(pca_data, "percentVar"))
ggplot(pca_data,
       aes(x = PC1, y = PC2,
           color = condition, shape = treatment, size = sizeFactor)) +
  geom_point() +
  xlab(paste0("PC1: ",percentVar[1],"% variance")) +
  ylab(paste0("PC2: ",percentVar[2],"% variance")) +
  theme_bw()

design(dds) <- ~treatment*condition

# Reminder for GitHub: add data/, outputs/, *.rds and *.RData to .gitignore
write_rds(dds, "data/dds.rds")

dds <- DESeq(dds)

# ---- Visualize the model design ----
# Display the experimental design matrix and store the available DESeq2 result names.
vis <- VisualizeDesign(colData(dds), designFormula = design(dds))
vis$plotlist

res_names <- resultsNames(dds)

# ---- Treatment effect in medium 1 ----
# Extract the treatment effect in medium 1 and annotate genes with their official symbols.
# Results table for the treatment effect in medium 1.
result_treatment_medium1 <- results(dds, name = "treatment_treated_vs_control") %>%
  as.data.frame() %>%
  rownames_to_column(var = "ENSEMBL") %>%
  as_tibble() %>%
  mutate(SYMBOL = mapIds(org.Hs.eg.db,
                         keys = ENSEMBL,
                         keytype = "ENSEMBL",
                         column = c("SYMBOL"))) %>%
  arrange(padj)

head(result_treatment_medium1, 3)

# ---- P-value distribution for medium 1 ----
# Plot the p-value histogram to check whether the differential expression test behaves as expected.
hist(result_treatment_medium1$pvalue,
     main = "P-value distribution for the treatment effect in medium 1",
     xlab = "p-value")

# ---- Unfiltered comparison ----
# Run the same contrast without filtering to show why low-expression filtering is important.
design(dds_wo_filtering) <- ~ treatment * condition
dds_wo_filtering <- DESeq(dds_wo_filtering)

test <- results(dds_wo_filtering, name = res_names[2]) %>%
  as.data.frame() %>%
  rownames_to_column(var = "ENSEMBL") %>%
  as_tibble() %>%
  mutate(SYMBOL = mapIds(org.Hs.eg.db,
                         keys = ENSEMBL,
                         keytype = "ENSEMBL",
                         column = c("SYMBOL"))) %>%
  arrange(padj)

hist(test$pvalue,
     main = "P-value distribution before low-expression filtering",
     xlab = "p-value")

# ---- Volcano plot for medium 1 ----
# Visualize significant and strongly regulated genes for the treatment effect in medium 1.
vp_Trt_Med1 <- EnhancedVolcano(result_treatment_medium1, lab = result_treatment_medium1$SYMBOL,
                               x = "log2FoldChange", y = "padj",
                               pCutoff = 0.05, FCcutoff = 1,
                               title = "All_genes_Trt_inMed1",
                               max.overlaps = 20)


vp_Trt_Med1

# ---- Top genes in medium 1 ----
# Plot normalized counts for the top three differentially expressed genes in medium 1.
top_res_Trt_inMed1 <- counts(dds, normalize = TRUE)[head(result_treatment_medium1, 3)$ENSEMBL, ] %>%
  as.data.frame() %>% rownames_to_column(var = "ENSEMBL") %>%
  mutate(SYMBOL = mapIds(org.Hs.eg.db,
                         keys = ENSEMBL,
                         keytype = "ENSEMBL",
                         column = "SYMBOL")) %>%
  pivot_longer(names_to = "sample", values_to = "expression", -c(1,14)) %>%
  full_join(as.data.frame(colData(dds))) %>%
  arrange(group) %>%
  ggplot(aes(x = name,
             y = log2(expression + 1),
             fill = group)) +
  geom_col() +
  facet_wrap(~SYMBOL, scales = "fixed") +
  theme_bw() +
  theme(axis.text.x = element_text(size = 8, angle = 90),
        axis.title.x = element_blank(),
        legend.position = "right",
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 7)) +
  labs(y = "Log2_normalized_counts",
       title = "Top 3 differentially expressed genes",
       fill = "Treatment") +
  scale_fill_manual(values = c("purple","purple4", "orange1", "orange3"))

top_res_Trt_inMed1

# ---- GO enrichment for medium 1 ----
# Prepare gene identifiers, run ORA and GSEA with GO terms, and compare both enrichment outputs.
traitement_medium1 <- result_treatment_medium1

# Add ENTREZID and keep ENSEMBL identifiers in the medium 1 result table.
traitement_medium1 <- traitement_medium1 %>%
  mutate(ENTREZID = mapIds(org.Hs.eg.db, ENSEMBL, "ENTREZID", "ENSEMBL")) %>%
  dplyr::select(ENSEMBL, SYMBOL, ENTREZID, everything()) %>%
  arrange(padj)

# Remove genes without ENTREZID, without adjusted p-values, and duplicate entries.
traitement_medium1 <- traitement_medium1 %>%
  filter(!is.na(ENTREZID),
         !is.na(padj),
         !duplicated(ENTREZID)) %>%
  mutate(ENTREZID = as.character(ENTREZID))

# Keep genes with a significant adjusted p-value.
de_genes <- traitement_medium1$ENTREZID[traitement_medium1$padj < 0.05]

# Run the ORA enrichment analysis.
go_ora <- enrichGO(gene = de_genes,
                   universe = traitement_medium1$ENTREZID,
                   OrgDb = org.Hs.eg.db,
                   ont = "All",
                   readable = TRUE,
                   minGSSize = 100,
                   maxGSSize = 500)

p_ora <- dotplot(go_ora) + ggtitle("Dotplot for ORA analyses")

# Run the GSEA enrichment analysis.
ordered_genes <- abs(traitement_medium1$stat)

names(ordered_genes) <- traitement_medium1$ENTREZID

ordered_genes <- sort(ordered_genes, decreasing = TRUE)

go_gsea <- gseGO(gene = ordered_genes,
                 OrgDb = org.Hs.eg.db,
                 ont = "All",
                 minGSSize = 100,
                 maxGSSize = 500,
                 eps = 1e-50,
                 scoreType = "pos")

p_gsea <- dotplot(go_gsea) + ggtitle("Dotplot for GSEA analyses")

ggarrange(p_gsea, p_ora, nrow = 1, common.legend = TRUE, legend = "right")

# ---- Gene-concept network for medium 1 ----
# Draw a category-gene network to show which genes connect the main enriched GO terms.
fc <- traitement_medium1$log2FoldChange
names(fc) <- traitement_medium1$ENTREZID

p_cnet <- cnetplot(go_ora,
                   showCategory = c("response to bacterium",
                                    "mononuclear cell differentiation",
                                    "response to molecule of bacterial origin"),
                   foldChange = fc,
                   circular = FALSE,
                   colorEdge = TRUE)
p_cnet

# ---- Highlight a GO gene set in medium 1 ----
# Highlight genes from the bacterial-origin response gene set directly on the volcano plot.
GO_0002237 <- AnnotationDbi::select(org.Hs.eg.db,
                                    keys = "GO:0002237",
                                    columns = c("ENTREZID", "SYMBOL"),
                                    keytype = "GOALL") %>%
  as_tibble %>%
  filter(!duplicated(ENTREZID)) |>
  pull(SYMBOL)

point_special <- traitement_medium1 |>
  filter(SYMBOL %in% 	GO_0002237)

traitement_medium1 |>
  ggplot(aes(x = log2FoldChange,
             y = -log10(padj),
             color = padj < 0.05 & abs(log2FoldChange) > 1)) +
  scale_colour_manual(values = c("grey20", "red")) +
  geom_point(size = 0.5,
             color = "black") +
  geom_point(data = point_special,
             aes(x = log2FoldChange,
                 y = -log10(padj)),
             color = "red",
             size = 3) +
  geom_text(data = point_special, aes(label = SYMBOL),
            check_overlap = TRUE,
            position = position_jitter(5)) +
  geom_hline(yintercept = -log10(0.05)) +
  geom_vline(xintercept = 1) +
  geom_vline(xintercept = -1) +
  labs(title = "Volcano plot highlighting genes from a selected GO gene set") +
  theme_bw() +
  theme(legend.position = "bottom")

# ---- Treatment effect in medium 2 ----
# Extract the treatment effect in medium 2 using the interaction-aware contrast and annotate the genes.
result_treatment_medium2 <- results(dds, contrast = list(c("treatment_treated_vs_control", "conditionmedium2.treatmenttreated"))) %>%
  as.data.frame() %>%
  rownames_to_column(var = "ENSEMBL") %>%
  as_tibble() %>%
  mutate(SYMBOL = mapIds(org.Hs.eg.db,
                         keys = ENSEMBL,
                         keytype = "ENSEMBL",
                         column = c("SYMBOL"))) %>%
  mutate(GENETYPE = mapIds(org.Hs.eg.db,
                           keys = ENSEMBL,
                           keytype = "ENSEMBL",
                           column = c("GENETYPE"))) %>%
  arrange(padj)

head(result_treatment_medium2)

# ---- P-value distribution for medium 2 ----
# Plot the p-value histogram for the treatment effect in medium 2.
hist(result_treatment_medium2$pvalue,
     main = "P-value distribution for the treatment effect in medium 2",
     xlab = "p-value")

# ---- Volcano plot for medium 2 ----
# Visualize the treatment effect in medium 2 with a volcano plot.
vp_Trt_Med2 <- EnhancedVolcano(result_treatment_medium2, lab = result_treatment_medium2$SYMBOL,
                               x = "log2FoldChange", y = "padj",
                               pCutoff = 0.05, FCcutoff = 1,
                               title = "All_genes_Trt_inMed2")

vp_Trt_Med2

# ---- Summary counts for medium 2 ----
# Count total, significant, up-regulated and down-regulated genes for the medium 2 comparison.
n_tot <- nrow(result_treatment_medium2)
n_sign <- result_treatment_medium2 %>%
  dplyr::filter(padj < 0.05) %>%
  nrow
n_up <- result_treatment_medium2 %>%
  dplyr::filter(log2FoldChange > 1) %>%
  dplyr::filter(padj < 0.05) %>%
  nrow
n_down <- result_treatment_medium2 %>%
  dplyr::filter(log2FoldChange < -1) %>%
  dplyr::filter(padj < 0.05) %>%
  nrow

numbers <- c(n_tot, n_sign, n_up, n_down)
names(numbers) <- c("n_tot","n_sign", "n_up", "n_down")
numbers

# ---- Top genes in medium 2 ----
# Plot normalized counts for the top three differentially expressed genes in medium 2.
top_res_Trt_inMed2 <- counts(dds, normalize = TRUE)[head(result_treatment_medium2, 3)$ENSEMBL, ] %>%
  as.data.frame() %>% rownames_to_column(var = "ENSEMBL") %>%
  mutate(SYMBOL = mapIds(org.Hs.eg.db,
                         keys = ENSEMBL,
                         keytype = "ENSEMBL",
                         column = "SYMBOL")) %>%
  pivot_longer(names_to = "sample", values_to = "expression", -c(1,14)) %>%
  full_join(as.data.frame(colData(dds))) %>%
  group_by(treatment, condition) %>%
  mutate(name = paste0(substr(treatment, 1, 5), '_', condition, '_', 1:3)) %>%
  mutate(group = paste0(treatment, '_', condition)) %>%
  ggplot(aes(x = name,
             y = log2(expression + 1),
             fill = group)) +
  geom_col() +
  facet_wrap(~SYMBOL, scales = "free") +
  theme_bw() +
  theme(axis.text.x = element_text(size = 8, angle = 90),
        axis.title.x = element_blank(),
        legend.position = "right",
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 7)) +
  labs(y = "Log2_normalized_counts",
       title = "Top 3 differentially expressed genes",
       fill = "group") +
  scale_fill_manual(values = c("purple","purple4", "orange", "orange3"))


top_res_Trt_inMed2

# ---- GO enrichment for medium 2 ----
# Prepare gene identifiers and run ORA and GSEA to identify pathways affected by treatment in medium 2.
res_md2 <- result_treatment_medium2

res_md2 <- res_md2 %>%
  mutate(ENTREZID = mapIds(org.Hs.eg.db, ENSEMBL, "ENTREZID", "ENSEMBL")) %>%
  dplyr::select(ENSEMBL, SYMBOL, ENTREZID, everything()) %>%
  arrange(padj)

res_md2 <- res_md2 %>%
  filter(!is.na(ENTREZID),
         !is.na(padj),
         !duplicated(ENTREZID)) %>%
  mutate(ENTREZID = as.character(ENTREZID))

# Run the ORA enrichment analysis.
de_genes_md2 <- res_md2$ENTREZID[res_md2$padj < 0.05]

go_ora <- enrichGO(gene = de_genes_md2,
                   universe = res_md2$ENTREZID,
                   OrgDb = org.Hs.eg.db,
                   ont = "All",
                   readable = TRUE)

go_ora <- dotplot(go_ora) + ggtitle("dotplot for ORA")

# Run the GSEA enrichment analysis.
ordered_genes_md2 <- res_md2$stat %>%
  sort(decreasing = TRUE)
names(ordered_genes_md2) <- res_md2$ENTREZID

go_gsea2 <- gseGO(gene = ordered_genes_md2,
                 OrgDb = org.Hs.eg.db,
                 keyType = "ENTREZID",
                 ont = "All",
                 eps = 1e-50)

go_gsea_plot <- dotplot(go_gsea2) + ggtitle("dotplot for GSEA")

ggarrange(go_gsea_plot, go_ora, nrow = 1, common.legend = TRUE, legend = "right")

# ---- GSEA plot for medium 2 ----
# Display the enrichment profile for the highest-ranked GSEA gene set.
gseaplot(go_gsea2, geneSetID = 1)

# ---- Up and down enriched GO terms ----
# Compare the most positively and negatively enriched GO terms using their normalized enrichment scores.
down <- go_gsea2 %>%
  as.tibble() %>%
  arrange(NES) %>%
  head(5)

up <- go_gsea2 %>%
  as.tibble() %>%
  arrange(desc(NES)) %>%
  head(5)

go_data <- rbind(up, down)

ggplot(go_data, showCategory=10,
       aes(NES,
           fct_reorder(Description, NES),
           fill=p.adjust)) +
  geom_col() +
  geom_vline(xintercept=0, linetype="dashed", color="blue",size=1)+
  scale_fill_gradientn(colours=c("#b3eebe","#46bac2", "#371ea3"),
                       guide=guide_colorbar(reverse=TRUE))+
  scale_x_continuous(expand=c(0,0))+
  theme_bw() +
  theme(text=element_text(size=8))+
  xlab("Normalized Enrichment Score") +
  ylab(NULL) +
  ggtitle("Comparison of up and down regulated genes based on the GSEA with GO")

# ---- Interaction effect results ----
# Test the treatment-by-medium interaction and inspect the p-value distribution.
res_interaction <- results(dds, name = res_names[4]) %>%
  as_tibble(rownames = "ENSEMBL") %>%
  mutate(SYMBOL = mapIds(org.Hs.eg.db,
                         keys = ENSEMBL,
                         keytype = "ENSEMBL",
                         column = c("SYMBOL"))) %>%
  mutate(GENETYPE = mapIds(org.Hs.eg.db,
                           keys = ENSEMBL,
                           keytype = "ENSEMBL",
                           column = c("GENETYPE"))) %>%
  arrange(padj)


hist(res_interaction$pvalue,
     main = "P-value distribution for the interaction analysis",
     xlab = "p-value")

# ---- Volcano plot for the interaction ----
# Visualize genes affected by the interaction between treatment and medium.
vp_int <- EnhancedVolcano(res_interaction, lab = res_interaction$SYMBOL,
                                x = "log2FoldChange", y = "padj",
                                pCutoff = 0.05, FCcutoff = 1,
                                title = "All_genes_interaction")
vp_int

# ---- Top interaction genes ----
# Plot normalized counts for the top genes affected by the interaction term.
top_res_int <- counts(dds, normalize = TRUE)[head(res_interaction, 3)$ENSEMBL, ] %>%
  as.data.frame() %>% rownames_to_column(var = "ENSEMBL") %>%
  mutate(SYMBOL = mapIds(org.Hs.eg.db,
                         keys = ENSEMBL,
                         keytype = "ENSEMBL",
                         column = "SYMBOL")) %>%
  pivot_longer(names_to = "sample", values_to = "expression", -c(1,14)) %>%
  full_join(as.data.frame(colData(dds))) %>%
  ggplot(aes(x = name,
             y = log2(expression + 1),
             fill = group)) +
  geom_col() +
  facet_wrap(~SYMBOL, scales = "free") +
  theme_bw() +
  theme(axis.text.x = element_text(size = 8, angle = 90),
        axis.title.x = element_blank(),
        legend.position = "right",
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 7)) +
  labs(y = "Log2_normalized_counts",
       title = "Top 3 differentially expressed genes",
       fill = "Treatment") +
  scale_fill_manual(values = c("purple", "purple4", "orange", "orange3"))

top_res_int

# ---- GO enrichment for the interaction ----
# Run GO ORA and GSEA to identify biological processes linked to the interaction effect.
interaction <- res_interaction

interaction <- interaction %>%
  mutate(
    gene = mapIds(
      x       = org.Hs.eg.db,
      keys    = ENSEMBL,
      column  = "SYMBOL",
      keytype = "ENSEMBL"),
    ENTREZID = mapIds(
      x       = org.Hs.eg.db,
      keys    = ENSEMBL,
      column  = "ENTREZID",
      keytype = "ENSEMBL")) %>%
  filter(!is.na(ENTREZID),
         !is.na(padj)) %>%
  arrange(padj)

de_genes <- interaction %>%
  filter(padj < 0.05) %>%
  pull(ENTREZID)

ego <- enrichGO(gene = de_genes,
                universe = interaction$ENTREZID,
                OrgDb = org.Hs.eg.db,
                ont = "BP",
                minGSSize = 100,
                maxGSSize = 500,
                readable = TRUE)

ego_plot <- dotplot(ego, showCategory = 10) +
  ggtitle("Dot plot ORA interaction")

# Run the GSEA enrichment analysis.
ordered_genes <- interaction$stat %>% abs()

names(ordered_genes) <- interaction$ENTREZID

valid <- !is.na(ordered_genes) & !is.na(names(ordered_genes))
ordered_genes <- ordered_genes[valid]
ordered_genes <- sort(ordered_genes, decreasing = TRUE)
ordered_genes <- ordered_genes[!names(ordered_genes) %>% duplicated()]


go_gsea_res <- gseGO(
  gene      = ordered_genes,
  OrgDb     = org.Hs.eg.db,
  ont       = "BP",
  scoreType = "pos",
  minGSSize = 100,
  maxGSSize = 500)

# Plot the GSEA results.
gseGO_plot <- dotplot(go_gsea_res, showCategory = 10) +
  ggtitle("Dotplot for GSEA interaction")

ggarrange(gseGO_plot, ego_plot, nrow = 1, common.legend = TRUE, legend = "right")

# ---- KEGG enrichment for the interaction ----
# Run KEGG ORA and GSEA to identify pathways linked to the interaction effect.
ekegg <- enrichKEGG(gene = de_genes,
                universe = interaction$ENTREZID,
                organism = "hsa",
                minGSSize = 100,
                maxGSSize = 500)

kegg_plot <- dotplot(ekegg, showCategory = 10) +
  ggtitle("Dotplot KEGG ORA interaction")

# Run the GSEA enrichment analysis.
kegg_gsea <- gseKEGG(
  gene      = ordered_genes,
  organism     = "hsa",
  scoreType = "pos",
  minGSSize = 100,
  maxGSSize = 500)

# Plot the GSEA results.
gseKEGG_plot <- dotplot(kegg_gsea, showCategory = 10) +
  ggtitle("Dotplot for KEGG GSEA interaction")

ggarrange(gseKEGG_plot, kegg_plot, nrow = 1, common.legend = TRUE)

# ---- Session information ----
# Print the R session information to make the analysis easier to reproduce.
sessionInfo()
