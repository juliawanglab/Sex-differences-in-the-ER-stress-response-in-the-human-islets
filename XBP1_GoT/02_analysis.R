# Clean up the dataframes
HP23166_0h <- read.table("HP23166_0h_S1_myGoT.summTable.concat.umi_collapsed.txt",header=T,sep="\t")
rownames(HP23166_0h) <- sub(";.*$", "", HP23166_0h$BC)
HP23166_0h_1 <- HP23166_0h[(HP23166_0h$WT.calls!=0)|(HP23166_0h$MUT.calls!=0),]
HP23166_0h_1 <- HP23166_0h_1[,c("WT.calls","MUT.calls")]
write.table(HP23166_0h_1,"XBP1_GoT/HP23166_0h.csv",quote=F,sep=",")

HP23166_12h <- read.table("HP23166_12h_S2_myGoT.summTable.concat.umi_collapsed.txt",header=T,sep="\t")
rownames(HP23166_12h) <- sub(";.*$", "", HP23166_12h$BC)
HP23166_12h_1 <- HP23166_12h[(HP23166_12h$WT.calls!=0)|(HP23166_12h$MUT.calls!=0),]
HP23166_12h_1 <- HP23166_12h_1[,c("WT.calls","MUT.calls")]
write.table(HP23166_12h_1,"XBP1_GoT/HP23166_12h.csv",quote=F,sep=",")

SAMN35848421_0h <- read.table("SAMN35848421_0h_S3_myGoT.summTable.concat.umi_collapsed.txt",header=T,sep="\t")
rownames(SAMN35848421_0h) <- sub(";.*$", "", SAMN35848421_0h$BC)
SAMN35848421_0h_1 <- SAMN35848421_0h[(SAMN35848421_0h$WT.calls!=0)|(SAMN35848421_0h$MUT.calls!=0),]
SAMN35848421_0h_1 <- SAMN35848421_0h_1[,c("WT.calls","MUT.calls")]
write.table(SAMN35848421_0h_1,"XBP1_GoT/SAMN35848421_0h.csv",quote=F,sep=",")

SAMN35848421_12h <- read.table("SAMN35848421_12h_S4_myGoT.summTable.concat.umi_collapsed.txt",header=T,sep="\t")
rownames(SAMN35848421_12h) <- sub(";.*$", "", SAMN35848421_12h$BC)
SAMN35848421_12h_1 <- SAMN35848421_12h[(SAMN35848421_12h$WT.calls!=0)|(SAMN35848421_12h$MUT.calls!=0),]
SAMN35848421_12h_1 <- SAMN35848421_12h_1[,c("WT.calls","MUT.calls")]
write.table(SAMN35848421_12h_1,"XBP1_GoT/SAMN35848421_12h.csv",quote=F,sep=",")

SAMN35848421_48h <- read.table("SAMN35848421_48h_S5_myGoT.summTable.concat.umi_collapsed.txt",header=T,sep="\t")
rownames(SAMN35848421_48h) <- sub(";.*$", "", SAMN35848421_48h$BC)
SAMN35848421_48h_1 <- SAMN35848421_48h[(SAMN35848421_48h$WT.calls!=0)|(SAMN35848421_48h$MUT.calls!=0),]
SAMN35848421_48h_1 <- SAMN35848421_48h_1[,c("WT.calls","MUT.calls")]
write.table(SAMN35848421_48h_1,"XBP1_GoT/SAMN35848421_48h.csv",quote=F,sep=",")

SAMN36705973_0h <- read.table("SAMN36705973_0h_S6_myGoT.summTable.concat.umi_collapsed.txt",header=T,sep="\t")
rownames(SAMN36705973_0h) <- sub(";.*$", "", SAMN36705973_0h$BC)
SAMN36705973_0h_1 <- SAMN36705973_0h[(SAMN36705973_0h$WT.calls!=0)|(SAMN36705973_0h$MUT.calls!=0),]
SAMN36705973_0h_1 <- SAMN36705973_0h_1[,c("WT.calls","MUT.calls")]
write.table(SAMN36705973_0h_1,"XBP1_GoT/SAMN36705973_0h.csv",quote=F,sep=",")

SAMN36705973_12h <- read.table("SAMN36705973_12h_S7_myGoT.summTable.concat.umi_collapsed.txt",header=T,sep="\t")
rownames(SAMN36705973_12h) <- sub(";.*$", "", SAMN36705973_12h$BC)
SAMN36705973_12h_1 <- SAMN36705973_12h[(SAMN36705973_12h$WT.calls!=0)|(SAMN36705973_12h$MUT.calls!=0),]
SAMN36705973_12h_1 <- SAMN36705973_12h_1[,c("WT.calls","MUT.calls")]
write.table(SAMN36705973_12h_1,"XBP1_GoT/SAMN36705973_12h.csv",quote=F,sep=",")

SAMN36705973_48h <- read.table("SAMN36705973_48h_S8_myGoT.summTable.concat.umi_collapsed.txt",header=T,sep="\t")
rownames(SAMN36705973_48h) <- sub(";.*$", "", SAMN36705973_48h$BC)
SAMN36705973_48h_1 <- SAMN36705973_48h[(SAMN36705973_48h$WT.calls!=0)|(SAMN36705973_48h$MUT.calls!=0),]
SAMN36705973_48h_1 <- SAMN36705973_48h_1[,c("WT.calls","MUT.calls")]
write.table(SAMN36705973_48h_1,"XBP1_GoT/SAMN36705973_48h.csv",quote=F,sep=",")

SAMN36823227_0h <- read.table("SAMN36823227_0h_S9_myGoT.summTable.concat.umi_collapsed.txt",header=T,sep="\t")
rownames(SAMN36823227_0h) <- sub(";.*$", "", SAMN36823227_0h$BC)
SAMN36823227_0h_1 <- SAMN36823227_0h[(SAMN36823227_0h$WT.calls!=0)|(SAMN36823227_0h$MUT.calls!=0),]
SAMN36823227_0h_1 <- SAMN36823227_0h_1[,c("WT.calls","MUT.calls")]
write.table(SAMN36823227_0h_1,"XBP1_GoT/SAMN36823227_0h.csv",quote=F,sep=",")

SAMN36823227_12h <- read.table("SAMN36823227_12h_S10_myGoT.summTable.concat.umi_collapsed.txt",header=T,sep="\t")
rownames(SAMN36823227_12h) <- sub(";.*$", "", SAMN36823227_12h$BC)
SAMN36823227_12h_1 <- SAMN36823227_12h[(SAMN36823227_12h$WT.calls!=0)|(SAMN36823227_12h$MUT.calls!=0),]
SAMN36823227_12h_1 <- SAMN36823227_12h_1[,c("WT.calls","MUT.calls")]
write.table(SAMN36823227_12h_1,"XBP1_GoT/SAMN36823227_12h.csv",quote=F,sep=",")

SAMN36823227_48h <- read.table("SAMN36823227_48h_S11_myGoT.summTable.concat.umi_collapsed.txt",header=T,sep="\t")
rownames(SAMN36823227_48h) <- sub(";.*$", "", SAMN36823227_48h$BC)
SAMN36823227_48h_1 <- SAMN36823227_48h[(SAMN36823227_48h$WT.calls!=0)|(SAMN36823227_48h$MUT.calls!=0),]
SAMN36823227_48h_1 <- SAMN36823227_48h_1[,c("WT.calls","MUT.calls")]
write.table(SAMN36823227_48h_1,"XBP1_GoT/SAMN36823227_48h.csv",quote=F,sep=",")

SAMN37871873_0h <- read.table("SAMN37871873_0h_S12_myGoT.summTable.concat.umi_collapsed.txt",header=T,sep="\t")
rownames(SAMN37871873_0h) <- sub(";.*$", "", SAMN37871873_0h$BC)
SAMN37871873_0h_1 <- SAMN37871873_0h[(SAMN37871873_0h$WT.calls!=0)|(SAMN37871873_0h$MUT.calls!=0),]
SAMN37871873_0h_1 <- SAMN37871873_0h_1[,c("WT.calls","MUT.calls")]
write.table(SAMN37871873_0h_1,"XBP1_GoT/SAMN37871873_0h.csv",quote=F,sep=",")

SAMN37871873_12h <- read.table("SAMN37871873_12h_S13_myGoT.summTable.concat.umi_collapsed.txt",header=T,sep="\t")
rownames(SAMN37871873_12h) <- sub(";.*$", "", SAMN37871873_12h$BC)
SAMN37871873_12h_1 <- SAMN37871873_12h[(SAMN37871873_12h$WT.calls!=0)|(SAMN37871873_12h$MUT.calls!=0),]
SAMN37871873_12h_1 <- SAMN37871873_12h_1[,c("WT.calls","MUT.calls")]
write.table(SAMN37871873_12h_1,"XBP1_GoT/SAMN37871873_12h.csv",quote=F,sep=",")

SAMN37871873_48h <- read.table("SAMN37871873_48h_S14_myGoT.summTable.concat.umi_collapsed.txt",header=T,sep="\t")
rownames(SAMN37871873_48h) <- sub(";.*$", "", SAMN37871873_48h$BC)
SAMN37871873_48h_1 <- SAMN37871873_48h[(SAMN37871873_48h$WT.calls!=0)|(SAMN37871873_48h$MUT.calls!=0),]
SAMN37871873_48h_1 <- SAMN37871873_48h_1[,c("WT.calls","MUT.calls")]
write.table(SAMN37871873_48h_1,"XBP1_GoT/SAMN37871873_48h.csv",quote=F,sep=",")

SAMN39523303_0h <- read.table("SAMN39523303_0h_S15_myGoT.summTable.concat.umi_collapsed.txt",header=T,sep="\t")
rownames(SAMN39523303_0h) <- sub(";.*$", "", SAMN39523303_0h$BC)
SAMN39523303_0h_1 <- SAMN39523303_0h[(SAMN39523303_0h$WT.calls!=0)|(SAMN39523303_0h$MUT.calls!=0),]
SAMN39523303_0h_1 <- SAMN39523303_0h_1[,c("WT.calls","MUT.calls")]
write.table(SAMN39523303_0h_1,"XBP1_GoT/SAMN39523303_0h.csv",quote=F,sep=",")

SAMN39523303_12h <- read.table("SAMN39523303_12h_S16_myGoT.summTable.concat.umi_collapsed.txt",header=T,sep="\t")
rownames(SAMN39523303_12h) <- sub(";.*$", "", SAMN39523303_12h$BC)
SAMN39523303_12h_1 <- SAMN39523303_12h[(SAMN39523303_12h$WT.calls!=0)|(SAMN39523303_12h$MUT.calls!=0),]
SAMN39523303_12h_1 <- SAMN39523303_12h_1[,c("WT.calls","MUT.calls")]
write.table(SAMN39523303_12h_1,"XBP1_GoT/SAMN39523303_12h.csv",quote=F,sep=",")

SAMN39523303_48h <- read.table("SAMN39523303_48h_S17_myGoT.summTable.concat.umi_collapsed.txt",header=T,sep="\t")
rownames(SAMN39523303_48h) <- sub(";.*$", "", SAMN39523303_48h$BC)
SAMN39523303_48h_1 <- SAMN39523303_48h[(SAMN39523303_48h$WT.calls!=0)|(SAMN39523303_48h$MUT.calls!=0),]
SAMN39523303_48h_1 <- SAMN39523303_48h_1[,c("WT.calls","MUT.calls")]
write.table(SAMN39523303_48h_1,"XBP1_GoT/SAMN39523303_48h.csv",quote=F,sep=",")


# exporting metadata from the scRNA-seq data
library(Seurat)
ERstress.integrated <- readRDS("ERstress.integrated.rds")
meta.data <- ERstress.integrated@meta.data

# prepare the individual GoT results for merging with meta.data
## Rename rownames based on filename to incorporate sample name and write out new CSVs

# Directory containing the input CSVs
dir_path <- "XBP1_GoT"

# Identify all CSV files
files <- list.files(path = dir_path, pattern = "\\.csv$", full.names = TRUE)

for (f in files) {
  
  # Extract base filename without extension
  base <- sub("\\.csv$", "", basename(f))
  
  # Construct prefix: e.g. "SAMN39523303_48h_Tg_"
  prefix <- paste0(base, "_Tg_")
  
  # Read CSV with rownames in first column
  df <- read.csv(
    f,
    header = TRUE,
    row.names = 1  
    )
  
  # Modify rownames: PREFIX + old_rowname + "-1"
  rownames(df) <- paste0(prefix, rownames(df), "-1")
  
  # Output filename
  out_file <- file.path(
    dir_path,
    paste0(base, "_renamed.csv")
  )
  
  # Write CSV
  write.csv(
    df,
    file = out_file,
    quote = FALSE
  )
}

## append all the files together 
dir_path <- "XBP1_GoT"

# Identify all CSV files
files <- list.files(path = dir_path, pattern = "\\_renamed.csv$", full.names = TRUE)
combined <- data.frame()
for (f in files) {
  df <- read.csv(
    f,
    header = TRUE,
    row.names = 1  
  )
  combined <- rbind(combined,df)
}
write.table(combined,file.path(dir_path,"combined.csv"),quote=F,sep=",")

## put everything together
# Left outer join: keeps all rows from df1 and matching rows from df2 (fills NAs for non-matches)
meta.data$cell <- rownames(meta.data)
combined$cell <- rownames(combined)
merged <- merge(meta.data, combined, by = "cell", all.x = TRUE) # by=0 is shorthand for by="row.names"
rownames(merged) = merged$cell

# compute normalized counts for uXBP1 and sXBP1, using the LogNormalize method as in Seurat
## WT call corresponding to uXBP1, MUT call corresponding to sXBP1
merged$norm.WT.calls <- log1p(merged$WT.calls/merged$nCount_RNA * 10000)
merged$norm.MUT.calls <- log1p(merged$MUT.calls/merged$nCount_RNA * 10000)

merged_1 <- na.omit(merged)
write.table(merged,"meta.data.GoT.merged.csv",quote=F,sep=",")

ERstress.integrated[["uXBP1"]] = merged$WT.calls
ERstress.integrated[["sXBP1"]] = merged$MUT.calls
ERstress.integrated[["norm.uXBP1"]] = merged$norm.WT.calls
ERstress.integrated[["norm.sXBP1"]] = merged$norm.MUT.calls

## filter the Seurat data to retain only those with corresponding to GoT data
ERstress.integrated[["CellName"]] = colnames(ERstress.integrated)
ERstress.integrated.sub <- subset(ERstress.integrated, subset = CellName %in% rownames(merged_1) )


# Merge with pseudotime data
beta <- subset(ERstress.integrated.sub,idents="beta")
beta_sce <- readRDS("beta_sub_sce_filtered_MNN.rds")
pseudotime <- data.frame(colnames(beta_sce),beta_sce$slingPseudotime_1)
common_cells <- intersect(beta$CellName, pseudotime$colnames.beta_sce.)
beta.sub <- subset(beta, subset = CellName %in% common_cells)
rownames(pseudotime) = pseudotime$colnames.beta_sce.
pseudotime.sub <- pseudotime[colnames(beta.sub),]
beta.sub$pseudotime <- pseudotime.sub$beta_sce.slingPseudotime_1

# Extracting INS transcript info
INS_UMI <- FetchData(beta.sub, vars="INS",layer = "counts")
INS_data <- FetchData(beta.sub,vars="INS",layer="data")
INS <- cbind(INS_UMI,INS_data)
colnames(INS) = c("INS","norm.INS")
beta.sub[["INS"]] = INS$INS
beta.sub[["norm.INS"]] = INS$norm.INS



# plotting
library(RColorBrewer)
library(ggplot2)
library(ggpubr)
meta.beta <- beta.sub@meta.data

## QC
meta.beta$GoT_sum <- meta.beta$uXBP1+meta.beta$sXBP1
ggplot(meta.beta, aes(XBP1, GoT_sum)) +
  geom_point( color =  "#1f78b4") +
  geom_smooth(
    method = "lm",
    se = FALSE,
    color = "firebrick",
  ) +
  stat_cor(aes(label = ..r.label..), color = "black", size = 4) +
  stat_regline_equation(aes(label = ..eq.label..), color = "black", size = 4, label.y.npc = 0.9) +
  labs(
    x = "XBP1 expression",
    y = "GoT total counts"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    plot.margin = margin(10, 10, 10, 10)
  )

## boxplot
scales <- brewer.pal(7,"Accent")[1:2]
ggplot(meta.beta, aes(x = condition, y = norm.sXBP1, fill=sex,color=sex)) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.8,
    alpha = 0.75) +
  scale_fill_manual(values = scales)+
  scale_color_manual(values=scales)+
  theme_classic() +
  theme(
    axis.title=element_text(face="bold",size=20),
    axis.text=element_text(face="bold",size=20)
  )


## Plotting regression
scales <- brewer.pal(7,"Accent")[1:2]

ggplot(meta.beta, aes(x = pseudotime, y = norm.uXBP1, color=sex)) +
  geom_smooth() +
  scale_color_manual(values=scales)+
  ylim(0, 2) +
  theme_classic() 

ggplot(meta.beta, aes(x = pseudotime, y = norm.sXBP1, color=sex)) +
  geom_smooth() +
  scale_color_manual(values=scales)+
  ylim(0, 2) +
  theme_classic()

ggplot(meta.beta, aes(x = norm.sXBP1, y = norm.INS, color=sex)) +
  geom_smooth() +
  scale_color_manual(values=scales)+
  theme_classic() 



## Statistical test of transcriptome-wide association with sXBP1, per donor average and shifted
## =====================================================================================
## Panel a: the sXBP1-associated programme is shared between female and male beta cells
##
## Question: in GoT beta cells, does each gene change with sXBP1 in the same way in
## female and male donors?
##
## Steps
##   1. sXBP1 per cell, relative to total UMIs: log1p(sXBP1 / nCount * 1e4)
##      (option: relative to non-INS UMIs, cfg$normalisation = "noINS")
##   2. Within each sample (donor x time point), the slope of every gene's expression on
##      sXBP1, adjusted for sequencing depth; sXBP1 is standardised within the sample,
##      so a slope is the change in log expression per SD of sXBP1
##   3. Per donor: cell-weighted average of its samples (0 h, 12 h, 48 h)
##   4. Remove the global shift of highly expressed genes (median slope within detection deciles)
##   5. Donor-level limma: shared association (average of the sexes) and male minus female
##   6. Plot female vs male mean slopes; annotate agreement statistics
##   7. Optional: the same comparison in bulk islets (thapsigargin time course, 12 donors)
##
## Requirements: SeuratObject (or Seurat), Matrix, limma, ggplot2, ggrepel
## Input: a Seurat object of GoT beta cells with meta.data columns
##        sXBP1, uXBP1, donor, sex ("female"/"male"), sample, condition, nCount_RNA, nFeature_RNA
## =====================================================================================
suppressPackageStartupMessages({ library(SeuratObject); library(Matrix); library(limma); library(ggplot2); library(ggrepel) })

cfg <- list(
  seurat_object = "Beta",                     # name of the Seurat object in your session
  assay         = "RNA",
  conditions    = c("0h_Tg", "12h_Tg", "48h_Tg"),  # samples used for the slopes (0 h included: some cells are already stressed)
  normalisation = "total",                    # "total" (standard: total UMIs) or "noINS" (non-INS UMIs)
  min_pct       = 0.10,                       # genes detected in >= 10% of beta cells
  fdr           = 0.05,
  label_genes   = c("CEBPB", "EIF4EBP1", "DDIT4", "RIMS2", "NRXN1", "PAM"),
  bulk_counts   = NULL,                       # optional: bulk count table (genes x samples "Donor_4h_Tg_1"), e.g. "reads.csv"
  bulk_sex      = NULL,                       # optional: table with columns Donor, Sex, e.g. "qPCR_sXBP1_INS_long_format.csv"
  out_dir       = "panel_a"
)
if (exists("cfg_override")) cfg <- modifyList(cfg, cfg_override)
dir.create(cfg$out_dir, showWarnings = FALSE)
EXCLUDE <- c("XBP1", "XIST", "TSIX", "RPS4Y1", "ZFY", "TBL1Y", "USP9Y", "DDX3Y", "UTY", "NLGN4Y", "KDM5D",
             "EIF1AY", "LINC00278", "TTTY14", "TTTY10", "PRKY", "TXLNGY")   # XBP1 itself and sex-chromosome-limited genes

# -------------------------------------------------------------------------------------
# 1. Counts and per-cell sXBP1
# -------------------------------------------------------------------------------------
seu <- get(cfg$seurat_object)
lyr <- SeuratObject::Layers(seu[[cfg$assay]])
if ("counts" %in% lyr) {
  counts <- SeuratObject::LayerData(seu, assay = cfg$assay, layer = "counts")
} else {                                       # rebuild counts from log-normalised data if needed
  X <- SeuratObject::LayerData(seu, assay = cfg$assay, layer = "data"); dn <- dimnames(X)
  X@x <- expm1(X@x); X <- X %*% Diagonal(x = seu$nCount_RNA / 1e4); X@x <- round(X@x); counts <- drop0(X); dimnames(counts) <- dn
}
meta <- seu@meta.data
meta$INS_counts <- as.numeric(counts["INS", rownames(meta)])
meta$lib_noINS  <- meta$nCount_RNA - meta$INS_counts
meta$lib_use    <- if (cfg$normalisation == "noINS") meta$lib_noINS else meta$nCount_RNA   # library size used for sXBP1 and genes
meta$sX_rel     <- log1p(meta$sXBP1 / meta$lib_use * 1e4)

pct <- Matrix::rowMeans(counts > 0)
genes <- names(pct)[pct >= cfg$min_pct]
counts <- counts[genes, rownames(meta)]
det_bin <- cut(pct[genes], unique(quantile(pct[genes], 0:10 / 10)), include.lowest = TRUE, labels = FALSE)
cat("cells:", ncol(counts), "| genes detected in >=", 100 * cfg$min_pct, "% of cells:", length(genes), "\n")

# -------------------------------------------------------------------------------------
# 2. Within-sample slopes for all genes at once
#    expression = log1p(count / library size * 1e4); both expression and sXBP1 are
#    residualised on log UMIs and log genes per cell; sXBP1 is then scaled to SD 1
# -------------------------------------------------------------------------------------
sample_slopes <- function(C, lib, nf, x) {
  Y  <- log1p(as.matrix(Matrix::t(C)) / lib * 1e4)                 # cells x genes
  Z  <- cbind(1, log(lib) - mean(log(lib)), log(nf) - mean(log(nf)))
  q  <- qr(Z)
  R  <- qr.resid(q, Y)
  xr <- qr.resid(q, x); xr <- (xr - mean(xr)) / sd(xr)
  drop(crossprod(xr, R)) / sum(xr^2)                                # slope per SD of sXBP1
}
tr <- meta[meta$condition %in% cfg$conditions, ]
slopes <- lapply(split(rownames(tr), tr$sample), function(cells) {
  m <- tr[cells, ]
  list(donor = as.character(m$donor[1]), sex = as.character(m$sex[1]), n = nrow(m),
       b = sample_slopes(counts[, cells, drop = FALSE], m$lib_use, m$nFeature_RNA, m$sX_rel))
})
cat("samples:", length(slopes), "| normalisation:", cfg$normalisation, "\n")

# -------------------------------------------------------------------------------------
# 3-4. Donor-level slopes (cell-weighted mean of the donor's samples), global-shift removal
# -------------------------------------------------------------------------------------
donor_info <- unique(meta[meta$condition %in% cfg$conditions, c("donor", "sex")])
donor_info <- donor_info[order(donor_info$sex, donor_info$donor), ]
D <- sapply(as.character(donor_info$donor), function(dn) {
  s <- Filter(function(z) z$donor == dn, slopes); w <- sapply(s, `[[`, "n")
  drop(sapply(s, `[[`, "b") %*% w) / sum(w)
})
rownames(D) <- genes
D <- apply(D, 2, function(v) v - ave(v, det_bin, FUN = median))      # highly expressed genes shift as a group
D <- D[!rownames(D) %in% EXCLUDE, ]

# -------------------------------------------------------------------------------------
# 5. Donor-level moderated t-tests: shared association and sex difference
# -------------------------------------------------------------------------------------
male <- as.integer(donor_info$sex == "male")
design <- cbind(shared = 1, male_minus_female = male - mean(male))
fit <- eBayes(lmFit(D, design))
sh <- topTable(fit, coef = "shared", number = Inf, sort.by = "none")
sx <- topTable(fit, coef = "male_minus_female", number = Inf, sort.by = "none")
res <- data.frame(gene = rownames(D), female_slope = rowMeans(D[, male == 0]), male_slope = rowMeans(D[, male == 1]),
                  shared = sh$logFC, t_shared = sh$t, FDR_shared = sh$adj.P.Val,
                  male_minus_female = sx$logFC, t_sex = sx$t, p_sex = sx$P.Value, FDR_sex = sx$adj.P.Val, D, check.names = FALSE)
res$group <- ifelse(res$FDR_shared < cfg$fdr, ifelse(res$shared > 0, "rises with sXBP1", "falls with sXBP1"), "not significant")
write.csv(res, file.path(cfg$out_dir, "panel_a_gene_slopes.csv"), row.names = FALSE)

# -------------------------------------------------------------------------------------
# 6. Agreement statistics
# -------------------------------------------------------------------------------------
sig <- res$FDR_shared < cfg$fdr
pa_slope <- function(x, y) { e <- eigen(cov(cbind(x, y)))$vectors[, 1]; e[2] / e[1] }   # principal-axis slope
stats <- list(
  donors          = sprintf("%d female, %d male", sum(male == 0), sum(male == 1)),
  genes_tested    = nrow(res),
  sig_genes       = sum(sig),
  sig_up          = sum(sig & res$shared > 0),
  sig_down        = sum(sig & res$shared < 0),
  pct_same_sign   = 100 * mean(sign(res$female_slope[sig]) == sign(res$male_slope[sig])),
  r_sig           = cor(res$female_slope[sig], res$male_slope[sig]),
  r_all           = cor(res$female_slope, res$male_slope),
  axis_slope_all  = pa_slope(res$female_slope, res$male_slope),
  sex_diff_fdr05  = sum(res$FDR_sex < 0.05),
  sex_diff_fdr10  = sum(res$FDR_sex < 0.10)
)


# -------------------------------------------------------------------------------------
# 7. Plot
# -------------------------------------------------------------------------------------
cols <- c("rises with sXBP1" = "#C0392B", "falls with sXBP1" = "#2C6FB7", "not significant" = "grey85")
lims <- c(-0.16, 0.13)
lab <- res[res$gene %in% cfg$label_genes, ]
note <- ""
p <- ggplot(res, aes(female_slope, male_slope)) +
  geom_point(data = res[!sig, ], colour = "grey85", size = 0.3) +
  geom_point(data = res[sig, ], aes(colour = group), size = 0.5, alpha = 0.8) +
  geom_abline(linetype = "dashed", linewidth = 0.3) + geom_hline(yintercept = 0, linewidth = 0.2) + geom_vline(xintercept = 0, linewidth = 0.2) +
  geom_text_repel(data = lab, aes(label = gene), size = 2.3, fontface = "italic", min.segment.length = 0, segment.size = 0.2, max.overlaps = Inf) +
  annotate("text", x = lims[1], y = lims[2], hjust = 0, vjust = 1, size = 2.2, lineheight = 0.95, label = note) +
  scale_colour_manual(values = cols, name = sprintf("FDR < %.2f", cfg$fdr)) +
  coord_equal(xlim = lims, ylim = lims) +
  labs(x = "Female slope (mean of 3 donors)", y = "Male slope (mean of 3 donors)",
       title = "a  The sXBP1 programme is shared\nbetween sexes (GoT, beta cells)") +
  theme_classic(base_size = 8) +
  theme(plot.title = element_text(face = "bold", size = 8.5), legend.position = c(0.82, 0.12), legend.key.size = unit(3, "mm"),
        legend.title = element_text(size = 6.5), legend.text = element_text(size = 6.5), axis.text = element_text(colour = "black"))
ggsave(file.path(cfg$out_dir, "panel_a_shared_programme.pdf"), p, width = 3.4, height = 3.4)
ggsave(file.path(cfg$out_dir, "panel_a_shared_programme.png"), p, width = 3.4, height = 3.4, dpi = 300)
cat("written to", normalizePath(cfg$out_dir), "\n")



		   
## =====================================================================================
## Panel b: UPR and associated programmes rise, stimulus-secretion coupling falls with sXBP1,
##          in both sexes
##
## Input : the gene table from panel_a_shared_programme.R (panel_a/panel_a_gene_slopes.csv),
##         which holds each donor's corrected slope for every gene
## Steps
##   1. Gene sets: MSigDB Hallmark, Reactome, GO BP/CC/MF (via msigdbr, or a CSV)
##   2. Programme score per donor = mean slope of its member genes
##      (sets of 10-500 tested genes; the four GO UPR/ISR sets are kept with >= 5 genes)
##   3. Donor-level limma: shared association (mean of 6 donors) and male - female difference;
##      Benjamini-Hochberg FDR within each collection (Hallmark, Reactome, GO BP, GO CC, GO MF)
##   4. Dumbbell plot of the selected programmes, grouped by theme: female and male mean slopes
##      (% change in expression per SD of sXBP1), donors as faint dots, shared FDR as stars
##
## Requirements: limma, ggplot2; msigdbr (optional if you supply cfg$gene_sets_csv)
## =====================================================================================
suppressPackageStartupMessages({ library(limma); library(ggplot2) })

cfg <- list(
  gene_slopes   = "panel_a/panel_a_gene_slopes.csv",
  donor_sex     = c(HP23166 = "female", SAMN36705973 = "female", SAMN36823227 = "female",
                    SAMN35848421 = "male", SAMN37871873 = "male", SAMN39523303 = "male"),
  gene_sets_csv = NULL,             # optional: long table with columns collection, gs_name, gene (otherwise msigdbr)
  programmes = list(                # set name = c(label, group); shown top to bottom
    REACTOME_IRE1ALPHA_ACTIVATES_CHAPERONES      = c("IRE1alpha activates chaperones",   "UPR branches\n(Reactome)"),
    REACTOME_PERK_REGULATES_GENE_EXPRESSION      = c("PERK regulates gene expression",    "UPR branches\n(Reactome)"),
    REACTOME_ATF6_ATF6_ALPHA_ACTIVATES_CHAPERONES = c("ATF6 activates chaperones",       "UPR branches\n(Reactome)"),
    HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY     = c("Antioxidant response",        "Proteostasis\nand redox"),
    GOCC_PROTEASOME_COMPLEX                      = c("Proteasome",                  "Proteostasis\nand redox"),
    GOBP_MITOCHONDRIAL_TRANSLATION               = c("Mitochondrial translation",   "Proteostasis\nand redox"),
    GOCC_VOLTAGE_GATED_CALCIUM_CHANNEL_COMPLEX   = c("Voltage-gated Ca2+ channels", "Stimulus-\nsecretion\ncoupling"),
    REACTOME_REGULATION_OF_INSULIN_SECRETION     = c("Regulation of insulin secretion", "Stimulus-\nsecretion\ncoupling"),
    GOBP_REGULATION_OF_CAMP_PKA_SIGNAL_TRANSDUCTION   = c("cAMP-mediated signalling",    "Stimulus-\nsecretion\ncoupling"),
    REACTOME_PKA_MEDIATED_PHOSPHORYLATION_OF_CREB = c("PKA-CREB signalling",        "Stimulus-\nsecretion\ncoupling"),
    GOCC_PRESYNAPTIC_ACTIVE_ZONE                 = c("Exocytic active zone",        "Stimulus-\nsecretion\ncoupling")),
  prespecified  = c("GOBP_INTEGRATED_STRESS_RESPONSE_SIGNALING", "GOBP_PERK_MEDIATED_UNFOLDED_PROTEIN_RESPONSE",
                    "GOBP_IRE1_MEDIATED_UNFOLDED_PROTEIN_RESPONSE", "GOBP_ATF6_MEDIATED_UNFOLDED_PROTEIN_RESPONSE"),   # kept with >= 5 genes
  out_dir       = "panel_b"
)
if (exists("cfg_override")) cfg <- modifyList(cfg, cfg_override)
dir.create(cfg$out_dir, showWarnings = FALSE)

# -------------------------------------------------------------------------------------
# 1. Donor slopes and gene sets
# -------------------------------------------------------------------------------------
gt <- read.csv(cfg$gene_slopes, check.names = FALSE)
donors <- names(cfg$donor_sex); stopifnot(all(donors %in% names(gt)))
D <- as.matrix(gt[, donors]); rownames(D) <- gt$gene
male <- as.integer(cfg$donor_sex[donors] == "male")

get_gene_sets <- function() {
  if (!is.null(cfg$gene_sets_csv)) { x <- read.csv(cfg$gene_sets_csv); return(split(x$gene, paste(x$collection, x$gs_name, sep = "|"))) }
  if (!requireNamespace("msigdbr", quietly = TRUE)) stop("install msigdbr or provide cfg$gene_sets_csv")
  new_api <- "collection" %in% names(formals(msigdbr::msigdbr))               # msigdbr >= 10 renamed its arguments
  grab <- function(cat, sub = NULL) {
    x <- if (new_api) msigdbr::msigdbr(species = "Homo sapiens", collection = cat, subcollection = sub)
    else msigdbr::msigdbr(species = "Homo sapiens", category = cat, subcategory = sub)
    split(x$gene_symbol, paste(ifelse(is.null(sub), "Hallmark", sub), x$gs_name, sep = "|"))
  }
  c(grab("H"), grab("C2", "CP:REACTOME"), grab("C5", "GO:BP"), grab("C5", "GO:CC"), grab("C5", "GO:MF"))
}
gene_sets <- get_gene_sets()

# -------------------------------------------------------------------------------------
# 2. Programme score per donor = mean slope of member genes
# -------------------------------------------------------------------------------------
keep <- sapply(names(gene_sets), function(s) { n <- length(intersect(gene_sets[[s]], rownames(D)))
if (sub("^[^|]*\\|", "", s) %in% cfg$prespecified) n >= 5 else n >= 10 && n <= 500 })
sets <- gene_sets[keep]
S <- t(sapply(sets, function(g) colMeans(D[intersect(g, rownames(D)), , drop = FALSE])))
n_genes <- sapply(sets, function(g) length(intersect(g, rownames(D))))

# -------------------------------------------------------------------------------------
# 3. Donor-level limma: shared association and sex difference; BH within collection
# -------------------------------------------------------------------------------------
fit <- eBayes(lmFit(S, cbind(shared = 1, male_minus_female = male - mean(male))))
sh <- topTable(fit, coef = "shared", number = Inf, sort.by = "none")
sx <- topTable(fit, coef = "male_minus_female", number = Inf, sort.by = "none")
collection <- sub("\\|.*", "", rownames(S))
res <- data.frame(collection = collection, set = sub("^[^|]*\\|", "", rownames(S)), n_genes = n_genes,
                  female_slope = rowMeans(S[, male == 0, drop = FALSE]), male_slope = rowMeans(S[, male == 1, drop = FALSE]),
                  shared = sh$logFC, t_shared = sh$t, p_shared = sh$P.Value,
                  FDR_shared = ave(sh$P.Value, collection, FUN = function(p) p.adjust(p, "BH")),
                  male_minus_female = sx$logFC, t_sex = sx$t, p_sex = sx$P.Value,
                  FDR_sex = ave(sx$P.Value, collection, FUN = function(p) p.adjust(p, "BH")),
                  S, check.names = FALSE, row.names = NULL)
write.csv(res, file.path(cfg$out_dir, "panel_b_all_programmes.csv"), row.names = FALSE)
cat(sprintf("programmes tested: %d | FDR_shared < 0.05: %d | FDR_sex < 0.1: %d | p_sex < 0.05: %d\n",
            nrow(res), sum(res$FDR_shared < 0.05), sum(res$FDR_sex < 0.1), sum(res$p_sex < 0.05)))

# -------------------------------------------------------------------------------------
# 4. Dumbbell plot (effect sizes, % change in expression per SD of sXBP1)
# -------------------------------------------------------------------------------------
pm <- do.call(rbind, cfg$programmes); colnames(pm) <- c("label", "group")
sel <- res[match(rownames(pm), res$set), ]
if (any(is.na(sel$set))) stop("programmes not found: ", paste(rownames(pm)[is.na(sel$set)], collapse = ", "))
sel$label <- factor(pm[, "label"], levels = rev(pm[, "label"]))
sel$group <- factor(pm[, "group"], levels = unique(pm[, "group"]))
sel$stars <- as.character(cut(sel$FDR_shared, c(-Inf, 0.001, 0.01, 0.05, Inf), labels = c("***", "**", "*", "ns")))
write.csv(sel, file.path(cfg$out_dir, "panel_b_selected_programmes.csv"), row.names = FALSE)
print(data.frame(programme = pm[, "label"], female = round(100 * sel$female_slope, 2), male = round(100 * sel$male_slope, 2),
                 FDR_shared = signif(sel$FDR_shared, 2), p_sex = round(sel$p_sex, 2)), row.names = FALSE)
dd <- do.call(rbind, lapply(seq_len(nrow(sel)), function(i) data.frame(label = sel$label[i], group = sel$group[i], donor = donors,
                                                                       sex = unname(cfg$donor_sex[donors]), value = 100 * unlist(sel[i, donors]))))
xr <- range(c(100 * sel$female_slope, 100 * sel$male_slope, dd$value)); xs <- xr[2] + 0.08 * diff(xr)
p <- ggplot(sel, aes(y = label)) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_point(data = dd, aes(x = value, colour = sex), size =1.5, alpha = 0.35) +
  geom_segment(aes(x = 100 * female_slope, xend = 100 * male_slope, yend = label), colour = "grey65", linewidth = 1.4) +
  geom_point(aes(x = 100 * female_slope, colour = "female"), size = 3) +
  geom_point(aes(x = 100 * male_slope, colour = "male"), size = 3) +
  geom_text(aes(x = xs, label = stars), size = 2.4, hjust = 0) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = c(female = "#4DAF4A", male = "#8E7CC3"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.03, 0.12))) +
  labs(x = "Change in expression per SD of sXBP1 (%)\nlarge: sex mean; small: donor; stars: shared FDR", y = NULL,
       title = "b  UPR and associated programmes up, stimulus-secretion coupling down, in both sexes") +
  theme_classic(base_size = 8) +
  theme(plot.title = element_text(face = "bold", size = 8.5), plot.title.position = "plot", axis.text = element_text(colour = "black"),
        strip.text.y = element_text(angle = 0, hjust = 0, face = "bold", size = 7), strip.background = element_rect(fill = "grey93", colour = NA),
        panel.spacing.y = unit(2, "mm"), legend.position = "top", legend.key.size = unit(3, "mm"), legend.text = element_text(size = 7))
h <- 1.3 + 0.19 * nrow(sel)
ggsave(file.path(cfg$out_dir, "panel_b_programmes.pdf"), p, width = 5.2, height = h)
ggsave(file.path(cfg$out_dir, "panel_b_programmes.png"), p, width = 5.2, height = h, dpi = 300)
cat("written to", normalizePath(cfg$out_dir), "\n")


		  


