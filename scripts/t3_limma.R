# T3: per-dataset differential expression (limma / limma-voom), mouse ortholog space
suppressPackageStartupMessages({
  library(limma)
})
.__args <- commandArgs(trailingOnly = FALSE)
.__file <- sub("^--file=", "", grep("^--file=", .__args, value = TRUE)[1])
S1 <- Sys.getenv("PNTD_ROOT", unset = normalizePath(file.path(dirname(.__file), "..", ".."), mustWork = FALSE))
GD <- file.path(S1, "geo_data")
DE <- file.path(S1, "de")
dir.create(DE, showWarnings = FALSE, recursive = TRUE)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) stop("usage: Rscript t3_limma.R GSE101656 ...")

groups_all <- read.delim(file.path(S1, "sample_groups.tsv"), check.names = FALSE, stringsAsFactors = FALSE)

fit_one <- function(gse, design, case_cols, ctrl_cols, label, use_voom = FALSE, counts = NULL) {
  X <- if (use_voom) counts else expr
  X <- X[, c(case_cols, ctrl_cols), drop = FALSE]
  grp <- factor(c(rep("CASE", length(case_cols)), rep("CTRL", length(ctrl_cols))), levels = c("CTRL", "CASE"))
  mod <- model.matrix(~ grp)
  if (use_voom) {
    v <- voom(as.matrix(X), mod, plot = FALSE)
    fit <- lmFit(v, mod)
  } else {
    fit <- lmFit(as.matrix(X), mod)
  }
  fit <- eBayes(fit)
  tt <- topTable(fit, coef = "grpCASE", number = Inf, sort.by = "none", adjust.method = "BH")
  se <- ifelse(abs(tt$t) > 1e-8, abs(tt$logFC / tt$t), NA)
  data.frame(gene = rownames(tt), logFC = tt$logFC, AveExpr = tt$AveExpr,
             t = tt$t, P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val, se = se,
             n_case = length(case_cols), n_ctrl = length(ctrl_cols),
             case = label, ctrl = "control", dataset = gse, stringsAsFactors = FALSE)
}

write_de <- function(res, gse, label) {
  if (is.null(res)) return(invisible(NULL))
  write.table(res, file.path(DE, paste0(gse, "__", label, ".tsv")),
              sep = "\t", row.names = FALSE, quote = FALSE)
  cat(sprintf("  DE %-12s %-16s genes=%d case=%d ctrl=%d sig=%d\n",
              gse, label, nrow(res), res$n_case[1], res$n_ctrl[1], sum(res$adj.P.Val < 0.05, na.rm = TRUE)), flush = TRUE)
}

for (gse in args) {
  mp <- file.path(GD, gse, "matrix_mouse.tsv")
  if (!file.exists(mp)) { cat("SKIP", gse, "no mouse matrix\n", flush = TRUE); next }
  expr <- read.delim(mp, check.names = FALSE, row.names = 1, stringsAsFactors = FALSE)
  expr <- as.matrix(expr)
  storage.mode(expr) <- "double"
  # Deviation 2026-12-26: GSE55434 series matrix is linear intensity (p50=254.8, max=119700);
  # apply pre-registered log2 transformation for microarray intensity before limma.
  if (gse == "GSE55434") expr <- log2(pmax(expr, 0) + 1)
  g <- groups_all[groups_all$GSE == gse, ]
  g <- g[g$group != "EXCLUDE" & g$group != "UNKNOWN", ]
  g <- g[seq_len(min(nrow(g), ncol(expr))), ]
  cn <- as.character(g$col_index)
  keep_idx <- as.integer(g$col_index) + 1
  expr <- expr[, keep_idx, drop = FALSE]
  colnames(expr) <- cn
  grp <- g$group; tp <- g$timepoint; bat <- g$batch
  use_voom <- FALSE; counts <- NULL
  if (gse == "GSE101656") {
    cp <- file.path(GD, gse, "matrix_count_gene.tsv")
    if (file.exists(cp)) {
      counts <- as.matrix(read.delim(cp, check.names = FALSE, row.names = 1, stringsAsFactors = FALSE))
      common <- intersect(rownames(expr), rownames(counts))
      expr <- expr[common, , drop = FALSE]; counts <- counts[common, , drop = FALSE]
      counts <- counts[, keep_idx, drop = FALSE]
      colnames(counts) <- cn
      use_voom <- TRUE
    }
  }
  cat("==", gse, "matrix", nrow(expr), "x", ncol(expr), "voom", use_voom, "\n", flush = TRUE)
  # batch covariate if present
  batch_term <- NULL
  if (gse == "GSE24376" || gse == "GSE101656") {
    b <- as.factor(bat)
    if (length(unique(b)) > 1 && length(unique(b)) < length(cn)) {
      batch_term <- b
      names(batch_term) <- cn
    }
  }
  fit_with_batch <- function(case_cols, ctrl_cols, label) {
    X <- if (use_voom) counts else expr
    X <- X[, c(case_cols, ctrl_cols), drop = FALSE]
    grp2 <- factor(c(rep("CASE", length(case_cols)), rep("CTRL", length(ctrl_cols))),
                   levels = c("CTRL", "CASE"))
    mod <- model.matrix(~ grp2)
    if (!is.null(batch_term)) {
      b2 <- batch_term[c(case_cols, ctrl_cols)]
      if (length(unique(b2)) > 1) mod <- model.matrix(~ grp2 + b2)
    }
    if (use_voom) {
      v <- voom(as.matrix(X), mod, plot = FALSE)
      fit <- lmFit(v, mod)
    } else {
      fit <- lmFit(as.matrix(X), mod)
    }
    fit <- eBayes(fit)
    tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none", adjust.method = "BH")
    se <- ifelse(abs(tt$t) > 1e-8, abs(tt$logFC / tt$t), NA)
    data.frame(gene = rownames(tt), logFC = tt$logFC, AveExpr = tt$AveExpr,
               t = tt$t, P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val, se = se,
               n_case = length(case_cols), n_ctrl = length(ctrl_cols),
               case = label, ctrl = "control", dataset = gse, stringsAsFactors = FALSE)
  }
  if (all(grp %in% c("control", "infected"))) {
    cc <- cn[grp == "infected"]; ct <- cn[grp == "control"]
    write_de(fit_with_batch(cc, ct, "overall"), gse, "overall")
    tps <- sort(unique(tp[grp == "infected"]))
    base <- ct[tp[grp == "control"] == tps[1] | tp[grp == "control"] == "0w" | tp[grp == "control"] == "0d"]
    if (length(base) == 0) base <- ct
    for (t in tps) {
      cs <- cn[grp == "infected" & tp == t]
      ct_t <- cn[grp == "control" & tp == t]
      ref <- if (length(ct_t) >= 2) ct_t else base
      if (length(cs) >= 2 && length(ref) >= 2)
        write_de(fit_with_batch(cs, ref, paste0("t_", t)), gse, paste0("t_", t))
    }
  } else if (all(grp %in% c("control", "phx", "sham"))) {
    ref_all <- cn[grp %in% c("control", "sham")]
    for (t in sort(unique(tp[grp == "phx"]))) {
      cs <- cn[grp == "phx" & tp == t]
      rf <- cn[grp %in% c("control", "sham") & tp == t]
      if (length(rf) < 2) rf <- ref_all
      if (length(cs) >= 2 && length(rf) >= 2)
        write_de(fit_with_batch(cs, rf, paste0("phx_", t)), gse, paste0("phx_", t))
    }
  } else if (any(grp %in% c("ccl4", "bdl"))) {
    ct <- cn[grp == "control"]
    for (tr in c("ccl4", "bdl")) {
      cs <- cn[grp == tr]
      if (length(cs) >= 2 && length(ct) >= 2)
        write_de(fit_with_batch(cs, ct, tr), gse, tr)
      for (t in sort(unique(tp[grp == tr]))) {
        cs_t <- cn[grp == tr & tp == t]
        if (length(cs_t) >= 2 && length(ct) >= 2)
          write_de(fit_with_batch(cs_t, ct, paste0(tr, "_", t)), gse, paste0(tr, "_", t))
      }
    }
  } else if (all(grp %in% c("tumor", "normal"))) {
    cs <- cn[grp == "tumor"]; ct <- cn[grp == "normal"]
    if (length(cs) >= 2 && length(ct) >= 2)
      write_de(fit_with_batch(cs, ct, "tumor_vs_normal"), gse, "tumor_vs_normal")
  } else {
    cat("  UNHANDLED groups:", paste(unique(grp), collapse = ","), "\n", flush = TRUE)
  }
}
