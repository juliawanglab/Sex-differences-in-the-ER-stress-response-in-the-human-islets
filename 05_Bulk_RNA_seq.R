# Tg treatment RNA-seq
## Differential expression analysis to identify genes whose expression changes with time, combined females and males
library(edgeR)
library(limma)
library(variancePartition)
library(BiocParallel)

dge <- DGEList(counts = output)

keep <- filterByExpr(dge, group = metadata$TimePoint)
dge <- dge[keep, , keep.lib.sizes = FALSE]

dge <- calcNormFactors(dge)

form <- ~ Sex + TimePoint + (1 | Donor)

times <- c("4h", "12h", "24h", "48h")


# voom
#--------------------------------------------------
# Metadata setup
#--------------------------------------------------


metadata <- metadata[colnames(output), , drop = FALSE]

stopifnot(
  identical(rownames(metadata), colnames(output))
)

metadata$TimePoint <- factor(
  metadata$TimePoint,
  levels = c("0h", "4h", "12h", "24h", "48h")
)

metadata$Sex <- factor(metadata$Sex)
metadata$Donor <- factor(metadata$Donor)

times <- c("4h", "12h", "24h", "48h")


#--------------------------------------------------
# edgeR preprocessing
#--------------------------------------------------

dge <- DGEList(counts = output)

keep <- filterByExpr(
  dge,
  group = metadata$TimePoint
)

dge <- dge[
  keep,
  ,
  keep.lib.sizes = FALSE
]

dge <- calcNormFactors(dge)


#--------------------------------------------------
# dream model
#--------------------------------------------------

form <- ~ Sex + TimePoint + (1 | Donor)

param <- SnowParam(
  workers = 4,
  type = "SOCK",
  progressbar = TRUE
)

vobj <- voomWithDreamWeights(
  dge,
  form,
  metadata,
  BPPARAM = param
)

fit <- dream(
  vobj,
  form,
  metadata,
  BPPARAM = param
)

fit <- variancePartition::eBayes(fit)

res <- list()

for (tm in times) {
  
  # time vs baseline
  name <- paste0(tm, "_vs_0h")
  
  res[[name]] <- variancePartition::topTable(
    fit,
    coef = paste0("TimePoint", tm),
    number = Inf,
    sort.by = "P",
    adjust.method = "BH"
  )
  
}


# Identifying all genes that change at one or more time points
time_coef <- paste0(
  "TimePoint",
  times
)


res_Time_all <- variancePartition::topTable(
  fit,
  coef = time_coef,
  number = Inf,
  sort.by = "P",
  adjust.method = "BH"
)

# only dynamic genes by selecting those genes with |logFC| > 1 and adj.P.Val < 0.05
genes <- c()
for (nm in names(res)) {
  genes <- c(genes,
             rownames(res[[nm]][ (res[[nm]]$adj.P.Val < 0.05) ,])
  )
}

genes <- rownames(res_Time_all[res_Time_all$adj.P.Val < 0.05,])

# construct log2FC matrix
mat <- res_Time_all[genes,1:4]


## Differential expression, with linear mixed effect model and donor as random effect, sex and time point interactions
library(edgeR)
library(limma)
library(variancePartition)
library(BiocParallel)

dge <- DGEList(counts = output)

keep <- filterByExpr(dge, group = metadata$TimePoint)
dge <- dge[keep, , keep.lib.sizes = FALSE]

dge <- calcNormFactors(dge)

form <- ~ Sex * TimePoint + (1 | Donor)

times <- c("4h", "12h", "24h", "48h")

# Fixed-effect design matrix
X <- model.matrix(
  ~ Sex * TimePoint,
  data = metadata
)

# Initialize contrast matrix
L <- matrix(
  0,
  nrow = ncol(X),
  ncol = length(times),
  dimnames = list(
    colnames(X),
    paste0("Male_", times, "_vs_0h")
  )
)

# Male response = Female response + Interaction
for (tm in times) {
  
  time_coef <- paste0("TimePoint", tm)
  
  interaction_coef <- paste0(
    "SexMale:TimePoint", tm
  )
  
  contrast_name <- paste0(
    "Male_", tm, "_vs_0h"
  )
  
  stopifnot(all(
    c(time_coef, interaction_coef) %in% rownames(L)
  ))
  
  L[time_coef, contrast_name] <- 1
  
  L[interaction_coef, contrast_name] <- 1
}

# voom
param <- SnowParam(
  workers = 4,
  type = "SOCK",
  progressbar = TRUE
)

vobj <- voomWithDreamWeights(
  dge,
  form,
  metadata,
  BPPARAM = param
)

fit <- dream(
  vobj,
  form,
  metadata,
  L = L,
  BPPARAM = param
)

fit <- variancePartition::eBayes(fit)


res <- list()

for (tm in times) {
  
  # Female: time vs baseline
  name_F <- paste0("Female_", tm, "_vs_0h")
  
  res[[name_F]] <- variancePartition::topTable(
    fit,
    coef = paste0("TimePoint", tm),
    number = Inf,
    sort.by = "P",
    adjust.method = "BH"
  )
  
  # Male: time vs baseline
  name_M <- paste0("Male_", tm, "_vs_0h")
  
  res[[name_M]] <- variancePartition::topTable(
    fit,
    coef = name_M,
    number = Inf,
    sort.by = "P",
    adjust.method = "BH"
  )
  
  # Male response minus female response
  name_diff <- paste0(
    "Male_minus_Female_", tm, "_response"
  )
  
  res[[name_diff]] <- variancePartition::topTable(
    fit,
    coef = paste0("SexMale:TimePoint", tm),
    number = Inf,
    sort.by = "P",
    adjust.method = "BH"
  )
}








# IXA4 treatment RNA-seq 
## GWAS file preparation
## =====================================================================================
## T2D signals and their nearest gene, named as in the counting annotation (Ensembl 104)
##   1. Suzuki et al. 2024, Nature 627, 347-357, "Genetic drivers of heterogeneity in type 2 diabetes
##      pathophysiology". Supplementary Tables, file 41586_2024_7019_MOESM3_ESM.xlsx
##      (https://www.nature.com/articles/s41586-024-07019-6 -> Supplementary information).
##      Sheet ST6: index SNV, GRCh37 position and hard cluster assignment of the 1,289 signals.
##   2. GRCh37 gene coordinates (Ensembl 75) from the annotables package
##      (https://github.com/stephenturner/annotables), because ST6 positions are GRCh37.
##   3. gene_lengths_ensembl104.csv (from gene_lengths_from_gtf.R): the gene IDs and names of the GTF used for
##      counting. The nearest gene is carried over by its Ensembl gene ID, so genes renamed since Ensembl 75
##      (e.g. ERO1LB -> ERO1B) keep matching the count matrix.
## Output
##   signal_to_nearest_gene.csv   one row per signal
## Requirements: readxl, data.table; annotables (optional: without it the GRCh37 table is downloaded from GitHub)
## =====================================================================================
library(readxl); library(data.table)
xlsx        <- "./Trimmed/41586_2024_7019_MOESM3_ESM.xlsx"
gene_table  <- "./Trimmed/gene_lengths_ensembl104.csv"
chroms <- c(1:22, "X", "Y")

get_grch37 <- function() {
  if (requireNamespace("annotables", quietly = TRUE)) return(as.data.frame(annotables::grch37))
  f <- tempfile(fileext = ".rda")
  download.file("https://raw.githubusercontent.com/stephenturner/annotables/master/data/grch37.rda", f, mode = "wb")
  e <- new.env(); load(f, envir = e); as.data.frame(e$grch37)
}

## 1. Signals and hard clusters (ST6). Locus and chromosome are merged cells: fill them down.
st6 <- read_excel(xlsx, sheet = "ST6", skip = 4, col_names = c("locus", "chr", "snv", "pos", "cluster", "dist_centroid"))
st6 <- as.data.frame(st6[!is.na(st6$snv) & !is.na(st6$pos), ])
fill_down <- function(x) { for (i in seq_along(x)[-1]) if (is.na(x[i])) x[i] <- x[i - 1]; x }
st6$locus <- trimws(fill_down(st6$locus)); st6$chr <- as.character(fill_down(st6$chr)); st6$pos <- as.numeric(st6$pos)
cat(nrow(st6), "signals\n"); print(table(st6$cluster))

## 2. Nearest protein-coding gene on GRCh37 (distance 0 = SNV inside the gene)
g37 <- get_grch37()
pc <- unique(g37[g37$biotype == "protein_coding" & g37$chr %in% chroms & !is.na(g37$symbol) & g37$symbol != "",
                 c("ensgene", "symbol", "chr", "start", "end")])
near <- do.call(rbind, lapply(seq_len(nrow(st6)), function(i) {
  x <- pc[pc$chr == st6$chr[i], ]
  dd <- pmax(0, x$start - st6$pos[i], st6$pos[i] - x$end)
  j <- which.min(dd)
  data.frame(id = x$ensgene[j], gene37 = x$symbol[j], distance = dd[j])
}))

## 3. Name in the counting annotation (Ensembl 104), matched by gene ID
g104 <- fread(gene_table)
near$gene104 <- g104$gene_name[match(near$id, g104$gene_id)]
cat(sprintf("nearest genes: %d | ID found in Ensembl 104: %d | renamed since Ensembl 75: %d | ID not in Ensembl 104 (Ensembl 75 name kept): %d\n",
            length(unique(near$id)), length(unique(near$id[!is.na(near$gene104)])),
            length(unique(near$id[!is.na(near$gene104) & near$gene104 != near$gene37])), length(unique(near$id[is.na(near$gene104)]))))
near$gene104[is.na(near$gene104)] <- near$gene37[is.na(near$gene104)]

out <- data.frame(st6$locus, st6$snv, st6$chr, st6$pos, st6$cluster, near$gene37, near$id, near$gene104, near$distance)
names(out) <- c("locus (Suzuki et al. ST6)", "index SNV", "chromosome", "position (GRCh37)", "cluster (hard assignment)",
                "nearest protein-coding gene (Ensembl 75)", "Ensembl gene ID", "gene name (Ensembl 104)", "distance to gene (bp; 0 = inside gene)")
# write.csv(out, "./Trimmed/signal_to_nearest_gene.csv", row.names = FALSE)
cat("written: signal_to_nearest_gene.csv\n")



## Testing for IXA4 repression near T2D signals
## =====================================================================================
## Panel J: In stressed islets, IXA4 represses genes nearest to T2D signals,
##          most strongly for beta cell +PI (clusters: Suzuki et al. 2024, Nature)
##
## Inputs
##   reads.csv                   bulk islet RNA-seq counts (genes x samples; adapter-trimmed reads, STAR with
##                               Homo_sapiens.GRCh38.104.chr.gtf; rows = Ensembl 104 gene names, the gene ID when unnamed)
##   sample_info_final.csv       per sample: donor, cond, status (Normal / T2D)
##   signal_to_nearest_gene.csv  T2D signals (Suzuki et al. ST6) with hard cluster assignment and nearest
##                               protein-coding gene, named as in Ensembl 104 (panel_d_prepare_inputs.R)
##   gene_lengths_ensembl104.csv genomic span of every gene in the same GTF (gene_lengths_from_gtf.R)
## Steps
##   1. limma-voom in the non-diabetic donors that received vehicle, Tg, IXA4 and Tg+IXA4:
##        expression ~ treatment + donor,   with Tg as the reference treatment
##      The "Tg+IXA4" coefficient is the IXA4 effect in stressed islets: Tg+IXA4 minus Tg, within donor.
##      Vehicle and IXA4-alone samples do not enter this estimate; they add degrees of freedom for the
##      donor effects and the gene-wise variances.
##      Library sizes: TMM-scaled read depth (the standard edgeR / limma-voom normalisation).
##   2. Gene sets: the nearest protein-coding gene of every signal, per cluster. Seven clusters;
##      liver/lipid metabolism has 3 signals and is left out (cfg$min_signals). A gene near signals in
##      two clusters is kept in both clusters.
##   3. Matched permutation test: mean moderated t of a cluster's genes minus the mean of random
##      gene sets drawn with the same expression x genomic-length make-up (5 x 5 bins);
##      two-sided p, Benjamini-Hochberg FDR across the seven clusters
##   4. Specificity: beta cell +PI genes vs adiposity / insulin-resistance cluster genes. A gene near
##      signals on both sides cannot separate them, so it is set aside for this comparison only and
##      listed in panel_d_shared_genes.csv
##   5. Plot: observed difference (point) against the 95% range of matched random sets (grey bar)
##
## Requirements: limma, edgeR, ggplot2
## =====================================================================================
suppressPackageStartupMessages({ library(limma); library(edgeR); library(ggplot2) })

cfg <- list(
  counts       = "./Trimmed/reads.csv",
  sample_info  = "./Trimmed/sample_info_final.csv",
  signals      = "./Trimmed/signal_to_nearest_gene.csv",
  gene_lengths = "./Trimmed/gene_lengths_ensembl104.csv",  # from gene_lengths_from_gtf.R
  length_col   = "genomic_span",                 # length used for matching (or "exon_union_length")
  status_keep  = "Normal",                       # non-diabetic donors only
  treatments   = c("Vehicle", "Tg", "IXA4", "Tg+IXA4"),   # samples in the model (donors need all of them)
  reference    = "Tg",                           # comparison: test vs reference
  test         = "Tg+IXA4",
  covariates   = NULL,                           # e.g. "frac_assigned" to adjust for library quality
  norm         = "TMM",                          # "TMM" or "depth" (raw read depth, no composition scaling)
  min_cpm      = 1, min_samples = 6,             # expression filter
  min_signals  = 10,                             # clusters with fewer signals are left out
  clusters = list(                               # cluster = group; shown top to bottom
    "Beta cell +PI"      = "Beta cell &\nglycaemic",
    "Beta cell -PI"      = "Beta cell &\nglycaemic",
    "Residual glycaemic" = "Beta cell &\nglycaemic",
    "Obesity"            = "Adiposity &\ninsulin\nresistance",
    "Lipodystrophy"      = "Adiposity &\ninsulin\nresistance",
    "Metabolic syndrome" = "Adiposity &\ninsulin\nresistance",
    "Body fat"           = "Adiposity &\ninsulin\nresistance"),
  specificity  = list(test = c("Beta cell +PI", "Beta cell -PI", "Residual glycaemic"),
                      reference = c("Obesity", "Lipodystrophy", "Metabolic syndrome", "Body fat"),
                      show = "Beta cell +PI"),   # the comparison printed on the panel (NULL to hide)
  n_bins       = 5,
  n_perm       = 10000,
  seed         = 281,
  out_dir      = "Trimmed"
)
if (exists("cfg_override")) cfg <- modifyList(cfg, cfg_override)
dir.create(cfg$out_dir, showWarnings = FALSE)
set.seed(cfg$seed)

# -------------------------------------------------------------------------------------
# 1. limma-voom: Tg+IXA4 vs Tg within donor, non-diabetic donors
# -------------------------------------------------------------------------------------
counts <- read.csv(cfg$counts, row.names = 1, check.names = FALSE)
counts <- as.matrix(counts[, sapply(counts, is.numeric)])                         # drops annotation columns such as hgnc_symbol
info <- read.csv(cfg$sample_info, row.names = 1, check.names = FALSE)[colnames(counts), ]
full <- names(which(tapply(info$cond, info$donor, function(x) all(cfg$treatments %in% x))))    # donors with every treatment
full <- full[info$status[match(full, info$donor)] %in% cfg$status_keep]
k <- info$donor %in% full & info$cond %in% cfg$treatments
cc <- counts[, k]; inf <- info[k, ]
inf$donor <- factor(inf$donor)
inf$treatment <- relevel(factor(inf$cond, levels = cfg$treatments), ref = cfg$reference)

dge <- DGEList(cc)
keep <- rowSums(cpm(dge) > cfg$min_cpm) >= cfg$min_samples
dge <- dge[keep, , keep.lib.sizes = FALSE]
if (cfg$norm == "TMM") dge <- calcNormFactors(dge)                  # "depth": library size = total reads
form <- paste("~ treatment + donor", paste(c("", cfg$covariates), collapse = " + "))
form <- sub(" \\+ $", "", form)
for (v in cfg$covariates) inf[[v]] <- scale(inf[[v]])[, 1]
design <- model.matrix(as.formula(form), data = inf)
coef_name <- paste0("treatment", cfg$test)
fit <- eBayes(lmFit(voom(dge, design), design))
de <- topTable(fit, coef = coef_name, number = Inf, sort.by = "none")
de$gene <- rownames(de)
#write.csv(de, file.path(cfg$out_dir, "IXA4_in_Tg_limma.csv"), row.names = FALSE)
cat(sprintf("model %s | %d donors x %d treatments | %d genes | %s vs %s, FDR < 0.05: %d\n", form, length(full),
            length(cfg$treatments), nrow(de), cfg$test, cfg$reference, sum(de$adj.P.Val < 0.05)))

# -------------------------------------------------------------------------------------
# 2. Gene sets: nearest protein-coding gene per signal, per cluster
# -------------------------------------------------------------------------------------
sig <- read.csv(cfg$signals, check.names = FALSE)
sig <- data.frame(snv = sig[["index SNV"]], cluster = trimws(sig[["cluster (hard assignment)"]]),
                  gene = trimws(sig[["gene name (Ensembl 104)"]]))
n_signals <- table(sig$cluster)
cat("signals per cluster:\n"); print(n_signals)
cl <- names(cfg$clusters)
if (length(miss <- setdiff(cl, names(n_signals)))) stop("clusters not found: ", paste(miss, collapse = ", "))
cl <- cl[n_signals[cl] >= cfg$min_signals]
sets <- lapply(setNames(cl, cl), function(x) unique(sig$gene[sig$cluster == x]))

# expression x genomic-length bins
sp <- read.csv(cfg$gene_lengths)
span <- tapply(sp[[cfg$length_col]], sp$gene_name, max)                          # a name shared by several gene IDs: longest
d <- de[de$gene %in% names(span), c("gene", "AveExpr", "t")]
d$log_span <- log10(span[d$gene])
qbin <- function(x, n) ceiling(n * rank(x, ties.method = "first") / length(x))
d$bin <- paste(qbin(d$AveExpr, cfg$n_bins), qbin(d$log_span, cfg$n_bins), sep = "_")
pools <- split(seq_len(nrow(d)), d$bin)
cat(sprintf("%d of %d expressed genes have a genomic span\n", nrow(d), nrow(de)))

# -------------------------------------------------------------------------------------
# 3. Matched permutation test
# -------------------------------------------------------------------------------------
draw <- function(cnt) unlist(lapply(names(cnt), function(b) { p <- pools[[b]]; p[sample.int(length(p), cnt[[b]])] }))
perm_test <- function(genes) {
  idx <- which(d$gene %in% genes); cnt <- table(d$bin[idx])
  obs <- mean(d$t[idx])
  null <- replicate(cfg$n_perm, mean(d$t[draw(cnt)]))
  dev <- null - mean(null)
  data.frame(n_genes = length(idx), mean_t = obs, null_mean_t = mean(null), difference = obs - mean(null),
             null_lo = unname(quantile(dev, 0.025)), null_hi = unname(quantile(dev, 0.975)),
             p = (sum(abs(dev) >= abs(obs - mean(null))) + 1) / (cfg$n_perm + 1))
}
res <- do.call(rbind, lapply(cl, function(x) cbind(cluster = x, n_signals = as.integer(n_signals[x]), perm_test(sets[[x]]))))
res$FDR <- p.adjust(res$p, "BH")
res$group <- unlist(cfg$clusters[res$cluster])
write.csv(res, file.path(cfg$out_dir, "panel_d_T2D_cluster_tests.csv"), row.names = FALSE)
print(transform(res[, c("cluster", "n_signals", "n_genes", "difference", "null_lo", "null_hi", "p", "FDR")],
                difference = round(difference, 3), null_lo = round(null_lo, 3), null_hi = round(null_hi, 3),
                p = signif(p, 2), FDR = signif(FDR, 2)), row.names = FALSE)

# -------------------------------------------------------------------------------------
# 4. Specificity: each beta-cell / glycaemic cluster vs the adiposity / insulin-resistance clusters
# -------------------------------------------------------------------------------------
spec <- NULL
if (!is.null(cfg$specificity)) {
  ref_cl <- intersect(cfg$specificity$reference, cl)
  ref_genes <- unique(unlist(sets[ref_cl]))
  spec <- do.call(rbind, lapply(intersect(cfg$specificity$test, cl), function(x) {
    a <- setdiff(sets[[x]], ref_genes); b <- setdiff(ref_genes, sets[[x]])          # genes on both sides are set aside
    pool <- d[d$gene %in% c(a, b), ]; lab <- pool$gene %in% a
    obs <- mean(pool$t[lab]) - mean(pool$t[!lab])
    null <- replicate(cfg$n_perm, { l <- ave(lab, pool$bin, FUN = function(z) z[sample.int(length(z))]); mean(pool$t[l]) - mean(pool$t[!l]) })
    adj <- obs - mean(null)                                                           # difference beyond what bin make-up predicts
    data.frame(cluster = x, reference = paste(ref_cl, collapse = ", "), n_shared_set_aside = length(intersect(sets[[x]], ref_genes)),
               n_cluster = sum(lab), n_reference = sum(!lab), mean_t_cluster = mean(pool$t[lab]), mean_t_reference = mean(pool$t[!lab]),
               difference = obs, expected = mean(null), difference_adjusted = adj,
               p_two_sided = (sum(abs(null - mean(null)) >= abs(adj)) + 1) / (cfg$n_perm + 1))
  }))
  write.csv(spec, file.path(cfg$out_dir, "panel_d_specificity.csv"), row.names = FALSE)
  print(data.frame(spec[, c("cluster", "n_shared_set_aside", "n_cluster", "n_reference")],
                   round(spec[, c("mean_t_cluster", "mean_t_reference", "difference_adjusted")], 3), p = signif(spec$p_two_sided, 2)), row.names = FALSE)
  
  # genes near signals in a beta-cell / glycaemic cluster AND an adiposity / insulin-resistance cluster
  shared <- unique(unlist(lapply(intersect(cfg$specificity$test, cl), function(x) intersect(sets[[x]], ref_genes))))
  sh <- do.call(rbind, lapply(shared, function(g) data.frame(gene = g,
                                                             clusters = paste(names(which(sapply(sets, function(s) g %in% s))), collapse = "; "),
                                                             signals = paste(sprintf("%s (%s)", sig$snv[sig$gene == g], sig$cluster[sig$gene == g]), collapse = "; "),
                                                             t = if (g %in% de$gene) de[g, "t"] else NA, logFC = if (g %in% de$gene) de[g, "logFC"] else NA)))
  write.csv(sh[order(sh$t), ], file.path(cfg$out_dir, "panel_d_shared_genes.csv"), row.names = FALSE)
  
  # sensitivity: adiposity / insulin-resistance clusters without the genes they share with the beta-cell / glycaemic clusters
  test_genes <- unique(unlist(sets[intersect(cfg$specificity$test, cl)]))
  excl <- do.call(rbind, lapply(ref_cl, function(x) cbind(cluster = x, n_removed = length(intersect(sets[[x]], test_genes)),
                                                          perm_test(setdiff(sets[[x]], test_genes)))))
  write.csv(excl, file.path(cfg$out_dir, "panel_d_adiposity_clusters_without_shared_genes.csv"), row.names = FALSE)
  print(transform(excl[, c("cluster", "n_removed", "n_genes", "difference", "p")], difference = round(difference, 3), p = signif(p, 2)), row.names = FALSE)
}

# -------------------------------------------------------------------------------------
# 5. Plot
# -------------------------------------------------------------------------------------
res$label <- factor(res$cluster, levels = rev(cl))
res$group <- factor(res$group, levels = unique(unlist(cfg$clusters)))
res$sig <- ifelse(res$FDR < 0.05, "FDR < 0.05", "not significant")
fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))
res$txt <- sprintf("n = %d", res$n_genes)
xr <- range(c(res$difference, res$null_lo, res$null_hi)); xt <- xr[2] + 0.06 * diff(xr)
bar_note <- "grey bar: 95% range of random gene sets matched for expression and genomic length; clusters: Suzuki et al. 2024"
p <- ggplot(res, aes(y = label)) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_segment(aes(x = null_lo, xend = null_hi, yend = label), colour = "grey85", linewidth = 3.2) +
  geom_point(aes(x = difference, shape = sig), colour = "black", size = 2.3, stroke = 0.7) +
  geom_text(aes(x = xt, label = txt, fontface = ifelse(FDR < 0.05, "bold", "plain")), size = 2.3, hjust = 0) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  scale_shape_manual(values = c("FDR < 0.05" = 16, "not significant" = 1), name = NULL) +
  scale_x_continuous(breaks = function(l) pretty(xr, 4), expand = expansion(mult = c(0.04, 0.42))) +
  labs(x = "IXA4 effect in thapsigargin-stressed islets (Tg+IXA4 vs Tg, mean moderated t):\ngenes nearest to cluster signals minus matched random genes",
       y = NULL, caption = bar_note,
       title = NULL) +
  theme_classic(base_size = 8) +
  theme(plot.title = element_text(face = "bold", size = 8.5), plot.title.position = "plot", axis.text = element_text(colour = "black"),
        strip.text.y = element_text(angle = 0, hjust = 0, face = "bold", size = 7), strip.background = element_rect(fill = "grey93", colour = NA),
        panel.spacing.y = unit(2, "mm"), legend.position = "top", legend.key.size = unit(3, "mm"), legend.text = element_text(size = 7),
        plot.caption = element_text(size = 6.5, colour = "grey30", hjust = 0), plot.caption.position = "plot")
if (!is.null(spec) && !is.null(cfg$specificity$show)) {
  s <- spec[spec$cluster == cfg$specificity$show, ]
  note <- sprintf("%s genes vs adiposity / insulin-resistance cluster genes: more repressed (difference %.2f t, p = %.3f)",
                  s$cluster, s$difference_adjusted, s$p_two_sided)
  p <- p + labs(caption = paste0(note, "\n", bar_note))
}
h <- 1.8 + 0.22 * nrow(res)
