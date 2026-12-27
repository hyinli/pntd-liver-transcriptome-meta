# T7: alternative DE methods and outlier-excluded DE for the 5 infection datasets
suppressPackageStartupMessages({ library(limma); library(DESeq2) })
.__args <- commandArgs(trailingOnly = FALSE)
.__file <- sub("^--file=", "", grep("^--file=", .__args, value = TRUE)[1])
S1 <- Sys.getenv("PNTD_ROOT", unset = normalizePath(file.path(dirname(.__file), "..", ".."), mustWork = FALSE))
GD <- file.path(S1, "geo_data")
DE <- file.path(S1, "de")
OUT <- file.path(S1, "de_t7")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
INF <- c("GSE101656", "GSE25713", "GSE59276", "GSE24376", "GSE184297")

groups_all <- read.delim(file.path(S1, "sample_groups.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
qc <- read.csv(file.path(S1, "qc_summary.csv"), check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")

load_one <- function(gse) {
  mp <- file.path(GD, gse, "matrix_mouse.tsv")
  expr <- as.matrix(read.delim(mp, check.names = FALSE, row.names = 1, stringsAsFactors = FALSE))
  storage.mode(expr) <- "double"
  g <- groups_all[groups_all$GSE == gse, ]
  g <- g[g$group %in% c("control", "infected"), ]
  g <- g[seq_len(min(nrow(g), ncol(expr))), ]
  keep_idx <- as.integer(g$col_index) + 1
  expr <- expr[, keep_idx, drop = FALSE]
  cn <- as.character(g$col_index)
  colnames(expr) <- cn
  grp <- g$group
  batch <- as.factor(g$batch)
  counts <- NULL
  if (gse == "GSE101656") {
    cp <- file.path(GD, gse, "matrix_count_gene.tsv")
    if (file.exists(cp)) {
      counts <- as.matrix(read.delim(cp, check.names = FALSE, row.names = 1, stringsAsFactors = FALSE))
      common <- intersect(rownames(expr), rownames(counts))
      expr <- expr[common, , drop = FALSE]; counts <- counts[common, , drop = FALSE]
      counts <- counts[, keep_idx, drop = FALSE]; colnames(counts) <- cn
    }
  }
  list(expr = expr, counts = counts, cn = cn, grp = grp, batch = batch, title = g$title)
}

fit_limma <- function(X, cn, grp, batch, gse, use_voom = FALSE) {
  cc <- cn[grp == "infected"]; ct <- cn[grp == "control"]
  X <- X[, c(cc, ct), drop = FALSE]
  grp2 <- factor(c(rep("CASE", length(cc)), rep("CTRL", length(ct))), levels = c("CTRL", "CASE"))
  mod <- model.matrix(~ grp2)
  b <- batch[c(cc, ct)]
  if ((gse == "GSE24376" || gse == "GSE101656") && length(unique(b)) > 1 && length(unique(b)) < length(cn)) {
    names(b) <- c(cc, ct); mod <- model.matrix(~ grp2 + b)
  }
  if (use_voom) v <- voom(as.matrix(X), mod, plot = FALSE) else v <- as.matrix(X)
  fit <- eBayes(lmFit(v, mod))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none", adjust.method = "BH")
  se <- ifelse(abs(tt$t) > 1e-8, abs(tt$logFC / tt$t), NA)
  data.frame(gene = rownames(tt), logFC = tt$logFC, P.Value = tt$P.Value,
             adj.P.Val = tt$adj.P.Val, se = se, n_case = length(cc), n_ctrl = length(ct),
             stringsAsFactors = FALSE)
}

fit_welch <- function(X, cn, grp) {
  cc <- cn[grp == "infected"]; ct <- cn[grp == "control"]
  a <- X[, cc, drop = FALSE]; b <- X[, ct, drop = FALSE]
  m1 <- rowMeans(a); m2 <- rowMeans(b)
  v1 <- apply(a, 1, var); v2 <- apply(b, 1, var)
  n1 <- length(cc); n2 <- length(ct)
  se <- sqrt(v1 / n1 + v2 / n2)
  df <- (v1 / n1 + v2 / n2)^2 / (v1^2 / (n1^2 * (n1 - 1)) + v2^2 / (n2^2 * (n2 - 1)) + 1e-12)
  t <- (m1 - m2) / (se + 1e-12)
  p <- 2 * pt(-abs(t), df)
  data.frame(gene = rownames(X), logFC = m1 - m2, P.Value = p, adj.P.Val = p.adjust(p, "BH"),
             se = se, n_case = n1, n_ctrl = n2, stringsAsFactors = FALSE)
}

save_de <- function(res, gse, scen) {
  write.table(res, file.path(OUT, paste0(gse, "__overall_", scen, ".tsv")),
              sep = "\t", row.names = FALSE, quote = FALSE)
  cat(sprintf("  %-12s %-12s genes=%d case=%d ctrl=%d sig=%d\n",
              gse, scen, nrow(res), res$n_case[1], res$n_ctrl[1], sum(res$adj.P.Val < 0.05, na.rm = TRUE)), flush = TRUE)
}

# 1) Welch t-test (no eBayes, no batch covariate) on all 5 datasets
for (gse in INF) {
  o <- load_one(gse)
  X <- o$expr
  if (gse == "GSE101656" && !is.null(o$counts)) {
    lib <- colSums(o$counts)
    X <- log2(sweep(o$counts, 2, lib, "/") * 1e6 + 1)
  }
  save_de(fit_welch(X, o$cn, o$grp), gse, "welch")
}

# 2) DESeq2 on GSE101656 raw counts (batch covariate)
{
  o <- load_one("GSE101656")
  counts <- round(o$counts)
  keep <- rowSums(counts >= 10) >= 3
  counts <- counts[keep, , drop = FALSE]
  grp2 <- factor(ifelse(o$grp == "infected", "CASE", "CTRL"), levels = c("CTRL", "CASE"))
  b <- o$batch
  colData <- data.frame(grp2 = grp2, batch = b, row.names = colnames(counts))
  dds <- DESeqDataSetFromMatrix(countData = counts, colData = colData, design = ~ batch + grp2)
  dds <- DESeq(dds, quiet = TRUE)
  res <- as.data.frame(results(dds, contrast = c("grp2", "CASE", "CTRL")))
  out <- data.frame(gene = rownames(res), logFC = res$log2FoldChange,
                    P.Value = res$pvalue, adj.P.Val = res$padj, se = res$lfcSE,
                    n_case = sum(o$grp == "infected"), n_ctrl = sum(o$grp == "control"),
                    stringsAsFactors = FALSE)
  out <- out[!is.na(out$logFC) & !is.na(out$se) & out$se > 0, ]
  save_de(out, "GSE101656", "deseq2")
}

# 3) Exclude QC outliers, re-run limma only where each group retains >= 3 samples
for (gse in INF) {
  o <- load_one(gse)
  qq <- qc[qc$GSE == gse, ]
  bad <- qq$title[!is.na(qq$outlier) & as.logical(qq$outlier)]
  keep <- !(o$title %in% bad)
  grp <- o$grp[keep]; cn <- o$cn[keep]; batch <- o$batch[keep]
  n_case <- sum(grp == "infected"); n_ctrl <- sum(grp == "control")
  if (n_case < 3 || n_ctrl < 3) {
    cat(sprintf("  %-12s no_outlier SKIP (case=%d ctrl=%d after outlier removal)\n", gse, n_case, n_ctrl), flush = TRUE)
    next
  }
  X <- o$expr[, keep, drop = FALSE]
  use_voom <- FALSE
  if (gse == "GSE101656" && !is.null(o$counts)) {
    X <- o$counts[, keep, drop = FALSE]; use_voom <- TRUE
  }
  save_de(fit_limma(X, cn, grp, batch, gse, use_voom), gse, "no_outlier")
}
cat("T7 alternative DE DONE\n", flush = TRUE)
