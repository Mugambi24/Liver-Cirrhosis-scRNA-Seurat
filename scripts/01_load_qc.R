# Step 1: load the 20 human liver samples of GSE136103, add sample labels,
# compute QC metrics and plot them (no cells are removed yet).
# Run from the project folder:  Rscript scripts/01_load_qc.R
suppressPackageStartupMessages({
  library(Seurat); library(data.table); library(ggplot2); library(patchwork)
})
set.seed(2026)
dir.create("results", showWarnings = FALSE)
dir.create("plots", showWarnings = FALSE)

raw <- "data/raw"
ids <- sub("_barcodes\\.tsv\\.gz$", "", list.files(raw, pattern = "_barcodes\\.tsv\\.gz$"))
cat("Samples found:", length(ids), "\n")

# Sample sheet parsed from the file names, e.g. GSM4041151_healthy1_cd45-A
# GSM | patient | condition | fraction (CD45+ immune / CD45- non-immune) | lane (A/B)
re <- "^(GSM[0-9]+)_((healthy|cirrhotic)[0-9])_cd45([+-])_?([AB]?)$"
stopifnot(all(grepl(re, ids)))
sheet <- data.table(
  file_id   = ids,
  gsm       = sub(re, "\\1", ids),
  patient   = sub(re, "\\2", ids),
  condition = sub(re, "\\3", ids),
  fraction  = paste0("CD45", sub(re, "\\4", ids)),
  lane      = sub(re, "\\5", ids))
sheet[, sample := paste0(patient, "_", fraction, ifelse(lane == "", "", paste0("_", lane)))]
fwrite(sheet, "results/01_sample_sheet.tsv", sep = "\t")
print(sheet[, .(sample, gsm, condition, fraction)])

# Read each sample (10x v2 files: barcodes, genes, matrix) into a Seurat object
objs <- lapply(seq_len(nrow(sheet)), function(i) {
  s <- sheet[i]
  f <- function(x) file.path(raw, paste0(s$file_id, "_", x))
  m <- ReadMtx(mtx = f("matrix.mtx.gz"), cells = f("barcodes.tsv.gz"),
               features = f("genes.tsv.gz"), feature.column = 2)
  o <- CreateSeuratObject(m, project = s$sample, min.cells = 3, min.features = 100)
  o$sample <- s$sample; o$patient <- s$patient
  o$condition <- s$condition; o$fraction <- s$fraction
  cat(sprintf("  %-22s %6d cells\n", s$sample, ncol(o)))
  o
})
liver <- merge(objs[[1]], objs[-1], add.cell.ids = sheet$sample)
liver <- JoinLayers(liver)
rm(objs); invisible(gc())

# QC metrics: genes per cell, UMIs per cell, % mitochondrial reads
liver[["percent.mt"]] <- PercentageFeatureSet(liver, pattern = "^MT-")
md <- as.data.table(liver@meta.data, keep.rownames = "cell")
md[, condition := factor(condition, c("healthy", "cirrhotic"))]

qc <- md[, .(cells = .N,
             median_genes = as.numeric(median(nFeature_RNA)),
             median_UMIs = as.numeric(median(nCount_RNA)),
             median_pct_mt = round(median(percent.mt), 1),
             pct_cells_mt_over_30 = round(100 * mean(percent.mt > 30), 1),
             pct_cells_genes_under_300 = round(100 * mean(nFeature_RNA < 300), 1)),
         by = .(sample, condition, fraction)][order(condition, sample)]
fwrite(qc, "results/01_qc_per_sample.tsv", sep = "\t")
cat("\nCells before QC:", ncol(liver), " Genes:", nrow(liver), "\n\n")
print(qc)

# QC plots: violins per sample with candidate thresholds, and a scatter
v <- function(y, lab, h, logy = FALSE) {
  p <- ggplot(md, aes(sample, .data[[y]], fill = condition)) +
    geom_violin(scale = "width", linewidth = 0.2) +
    geom_hline(yintercept = h, linetype = 2, colour = "red") +
    scale_fill_manual(values = c(healthy = "#4C72B0", cirrhotic = "#C44E52")) +
    labs(x = NULL, y = lab) + theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(angle = 60, hjust = 1))
  if (logy) p <- p + scale_y_log10()
  p
}
p <- v("nFeature_RNA", "Genes per cell", c(300, 6000), TRUE) /
     v("nCount_RNA", "UMIs per cell", 1000, TRUE) /
     v("percent.mt", "% mitochondrial", 30) + plot_layout(guides = "collect")
ggsave("plots/01_qc_violins.png", p, width = 11, height = 10, dpi = 200)

s <- ggplot(md[sample.int(.N, min(.N, 50000))],
            aes(nCount_RNA, nFeature_RNA, colour = pmin(percent.mt, 50))) +
  geom_point(size = 0.2, alpha = 0.5) + scale_x_log10() + scale_y_log10() +
  scale_colour_viridis_c(name = "% mito") +
  geom_hline(yintercept = c(300, 6000), linetype = 2, colour = "red") +
  facet_wrap(~ condition) + labs(x = "UMIs per cell", y = "Genes per cell") +
  theme_bw(base_size = 10)
ggsave("plots/01_qc_scatter.png", s, width = 10, height = 4.5, dpi = 200)

saveRDS(liver, "results/01_liver_raw.rds")
cat("\nSaved results/01_liver_raw.rds\nStep 1 finished:", format(Sys.time()), "\n")
