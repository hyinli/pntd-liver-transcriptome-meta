# T3: ssGSEA signature scoring + Hedges g effect sizes + expression-matched null sets
suppressPackageStartupMessages({
  library(GSVA)
})
.__args <- commandArgs(trailingOnly = FALSE)
.__file <- sub("^--file=", "", grep("^--file=", .__args, value = TRUE)[1])
S1 <- Sys.getenv("PNTD_ROOT", unset = normalizePath(file.path(dirname(.__file), "..", ".."), mustWork = FALSE))
GD <- file.path(S1, "geo_data")
OUT <- file.path(S1, "score")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) stop("usage: Rscript t3_ssgsea.R GSE101656 ...")
library(jsonlite)
sets <- fromJSON(file.path(S1, "signature_sets.json"))
groups_all <- read.delim(file.path(S1, "sample_groups.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
N_NULL <- 1000
set.seed(20261226)

hedges_g <- function(x, case_idx, ctrl_idx) {
  a <- x[case_idx]; b <- x[ctrl_idx]
  n1 <- length(a); n2 <- length(b)
  if (n1 < 2 || n2 < 2) return(c(NA, NA))
  s <- sqrt(((n1 - 1) * var(a) + (n2 - 1) * var(b)) / (n1 + n2 - 2))
  if (!is.finite(s) || s <= 1e-12) return(c(NA, NA))
  J <- 1 - 3 / (4 * (n1 + n2) - 9)
  g <- (mean(a) - mean(b)) / s * J
  se <- sqrt((n1 + n2) / (n1 * n2) + g^2 / (2 * (n1 + n2)))
  c(g, se)
}

comparisons <- function(grp, tp, cn) {
  out <- list()
  if (all(grp %in% c("control", "infected"))) {
    out[["overall"]] <- list(case = which(grp == "infected"), ctrl = which(grp == "control"))
    tps <- sort(unique(tp[grp == "infected"]))
    base <- which(grp == "control" & (tp == tps[1] | tp == "0w" | tp == "0d"))
    if (length(base) == 0) base <- which(grp == "control")
    for (t in tps) {
      cs <- which(grp == "infected" & tp == t)
      ct_t <- which(grp == "control" & tp == t)
      ref <- if (length(ct_t) >= 2) ct_t else base
      if (length(cs) >= 2 && length(ref) >= 2) out[[paste0("t_", t)]] <- list(case = cs, ctrl = ref)
    }
  } else if (all(grp %in% c("control", "phx", "sham"))) {
    ref_all <- which(grp %in% c("control", "sham"))
    for (t in sort(unique(tp[grp == "phx"]))) {
      cs <- which(grp == "phx" & tp == t)
      rf <- which(grp %in% c("control", "sham") & tp == t)
      if (length(rf) < 2) rf <- ref_all
      if (length(cs) >= 2 && length(rf) >= 2) out[[paste0("phx_", t)]] <- list(case = cs, ctrl = rf)
    }
  } else if (any(grp %in% c("ccl4", "bdl"))) {
    for (tr in c("ccl4", "bdl")) {
      cs <- which(grp == tr); ct <- which(grp == "control")
      if (length(cs) >= 2 && length(ct) >= 2) out[[tr]] <- list(case = cs, ctrl = ct)
      for (t in sort(unique(tp[grp == tr]))) {
        cs_t <- which(grp == tr & tp == t)
        if (length(cs_t) >= 2 && length(ct) >= 2) out[[paste0(tr, "_", t)]] <- list(case = cs_t, ctrl = ct)
      }
    }
  } else if (all(grp %in% c("tumor", "normal"))) {
    out[["tumor_vs_normal"]] <- list(case = which(grp == "tumor"), ctrl = which(grp == "normal"))
  }
  out
}

# Cell-type marker proxies (reference: canonical mouse liver markers; no matched scRNA deconvolution)
ct_sets <- list(
  Hepatocyte = c("Alb","Ttr","Apoa1","Apob","Cyp2e1","Asgr1","Hamp","Serpina1a"),
  Kupffer = c("Adgre1","Csf1r","Clec4f","Timd4","Marco","Lyz2"),
  Stellate = c("Acta2","Col1a1","Col3a1","Lrat","Rgs5","Des","Pdgfrb"),
  Endothelial = c("Pecam1","Cd34","Kdr","Tie1","Emcn","Flt1"),
  Cholangiocyte = c("Krt19","Krt7","Spp1","Sox9","Cftr","Onecut1"),
  Tcell = c("Cd3e","Cd3d","Trbc2","Cd8a","Cd4","Ptprc")
)
all_scores <- list(); all_eff <- list(); all_null <- list(); all_ct <- list()

for (gse in args) {
  mp <- file.path(GD, gse, "matrix_mouse.tsv")
  if (!file.exists(mp)) next
  expr <- as.matrix(read.delim(mp, check.names = FALSE, row.names = 1, stringsAsFactors = FALSE))
  storage.mode(expr) <- "double"
  expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]
  expr <- expr[rowSums(is.na(expr)) < ncol(expr) / 2, , drop = FALSE]
  # Deviation 2026-12-26: GSVA ssgsea returns NaN on any NA; drop incomplete rows
  # (GSE24376 merges two platforms with 75851 structural NAs; 2089 complete genes remain).
  expr <- expr[complete.cases(expr), , drop = FALSE]
  g <- groups_all[groups_all$GSE == gse, ]
  g <- g[g$group != "EXCLUDE" & g$group != "UNKNOWN", ]
  g <- g[seq_len(min(nrow(g), ncol(expr))), ]
  keep_cols <- as.character(g$col_index)
  keep_idx <- as.integer(g$col_index) + 1
  expr <- expr[, keep_idx, drop = FALSE]
  colnames(expr) <- keep_cols
  # drop constant rows (ssGSEA requires variation)
  sdv <- apply(expr, 1, sd, na.rm = TRUE)
  expr <- expr[is.finite(sdv) & sdv > 1e-6, , drop = FALSE]
  if (nrow(expr) < 500) { cat("SKIP", gse, "too few genes", nrow(expr), "\n", flush = TRUE); next }
  rownames(g) <- as.character(g$col_index)
  keep <- intersect(rownames(g), colnames(expr))
  expr <- expr[, keep, drop = FALSE]; g <- g[keep, , drop = FALSE]
  gn <- rownames(expr)
  # real sets
  real <- lapply(sets, function(s) intersect(s, gn))
  real <- real[lengths(real) >= 10]
  if (length(real) == 0) next
  # expression-matched null sets (decile stratification by baseline mean)
  bm <- rowMeans(expr, na.rm = TRUE)
  dec <- cut(bm, breaks = unique(quantile(bm, probs = seq(0, 1, 0.1), na.rm = TRUE)),
             labels = FALSE, include.lowest = TRUE)
  dec[is.na(dec)] <- 1
  idx_by_dec <- split(seq_along(gn), dec)
  null_list <- vector("list", N_NULL)
  for (i in seq_len(N_NULL)) {
    k <- 200
    picked <- integer(0)
    while (length(picked) < k) {
      ds <- sample(seq_along(idx_by_dec), min(10, length(idx_by_dec)))
      for (dd in ds) {
        pool <- idx_by_dec[[dd]]
        if (length(pool) > 0) picked <- c(picked, sample(pool, 1))
        if (length(picked) >= k) break
      }
    }
    null_list[[i]] <- gn[unique(picked)[seq_len(k)]]
  }
  names(null_list) <- paste0("NULL_", seq_len(N_NULL))
  ct_real <- lapply(ct_sets, function(s) intersect(s, gn))
  ct_real <- ct_real[lengths(ct_real) >= 3]
  all_sets <- c(real, ct_real, null_list)
  cat("==", gse, "genes", nrow(expr), "samples", ncol(expr), "sets", length(all_sets), flush = TRUE)
  t0 <- proc.time()[3]
  sc <- tryCatch(
    gsva(expr, all_sets, method = "ssgsea", kcdf = "none", ssgsea.norm = TRUE, verbose = FALSE),
    error = function(e) { cat("  GSVA ERR", conditionMessage(e), "\n", flush = TRUE); NULL })
  if (is.null(sc)) next
  cat("   gsva sec", round(proc.time()[3] - t0, 1), flush = TRUE)
  real_names <- names(real); null_names <- names(null_list); ct_names <- names(ct_real)
  for (s in ct_names) {
    v <- as.numeric(sc[s, ])
    z <- (v - mean(v)) / (sd(v) + 1e-12)
    all_ct[[length(all_ct) + 1]] <- data.frame(dataset = gse, sample = colnames(expr),
      group = g$group, timepoint = g$timepoint, celltype = s, score = v, z = z, stringsAsFactors = FALSE)
  }
  # z-score within dataset for real signatures
  for (s in real_names) {
    v <- as.numeric(sc[s, ])
    z <- (v - mean(v)) / (sd(v) + 1e-12)
    all_scores[[length(all_scores) + 1]] <- data.frame(dataset = gse, sample = colnames(expr),
      group = g$group, timepoint = g$timepoint, signature = s, score = v, z = z, stringsAsFactors = FALSE)
  }
  comps <- comparisons(g$group, g$timepoint, colnames(expr))
  for (cn in names(comps)) {
    ci <- comps[[cn]]$case; bi <- comps[[cn]]$ctrl
    for (s in real_names) {
      v <- as.numeric(sc[s, ])
      gg <- hedges_g(v, ci, bi)
      all_eff[[length(all_eff) + 1]] <- data.frame(dataset = gse, comparison = cn, signature = s,
        g = gg[1], se = gg[2], n_case = length(ci), n_ctrl = length(bi), stringsAsFactors = FALSE)
    }
    for (s in null_names) {
      v <- as.numeric(sc[s, ])
      gg <- hedges_g(v, ci, bi)
      all_null[[length(all_null) + 1]] <- data.frame(dataset = gse, comparison = cn, null_id = s,
        g = gg[1], se = gg[2], stringsAsFactors = FALSE)
    }
  }
}
write_merged <- function(df, fname) {
  p <- file.path(OUT, fname)
  if (length(args) == 1 && file.exists(p)) {
    old <- read.delim(p, check.names = FALSE, stringsAsFactors = FALSE)
    old <- old[old$dataset != args[1], , drop = FALSE]
    df <- rbind(old, df)
  }
  write.table(df, p, sep = "\t", row.names = FALSE, quote = FALSE)
}
write_merged(do.call(rbind, all_scores), "signature_scores.tsv")
write_merged(do.call(rbind, all_eff), "signature_effects.tsv")
write_merged(do.call(rbind, all_null), "null_effects.tsv")
write_merged(do.call(rbind, all_ct), "celltype_scores.tsv")
cat("DONE effects", length(all_eff), "nulls", length(all_null), "\n", flush = TRUE)
