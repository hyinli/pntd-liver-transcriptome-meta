# T7: signature-size sensitivity (top 100 / top 300) on the 5 infection datasets
suppressPackageStartupMessages({ library(GSVA); library(jsonlite) })
.__args <- commandArgs(trailingOnly = FALSE)
.__file <- sub("^--file=", "", grep("^--file=", .__args, value = TRUE)[1])
S1 <- Sys.getenv("PNTD_ROOT", unset = normalizePath(file.path(dirname(.__file), "..", ".."), mustWork = FALSE))
GD <- file.path(S1, "geo_data")
OUT <- file.path(S1, "score")
INF <- c("GSE101656", "GSE25713", "GSE59276", "GSE24376", "GSE184297")
groups_all <- read.delim(file.path(S1, "sample_groups.tsv"), check.names = FALSE, stringsAsFactors = FALSE)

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

for (top_n in c(100, 300)) {
  sets <- fromJSON(file.path(S1, sprintf("signature_sets_t7_%d.json", top_n)))
  rows <- list()
  for (gse in INF) {
    mp <- file.path(GD, gse, "matrix_mouse.tsv")
    expr <- as.matrix(read.delim(mp, check.names = FALSE, row.names = 1, stringsAsFactors = FALSE))
    storage.mode(expr) <- "double"
    expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]
    expr <- expr[complete.cases(expr), , drop = FALSE]
    g <- groups_all[groups_all$GSE == gse, ]
    g <- g[g$group %in% c("control", "infected"), ]
    g <- g[seq_len(min(nrow(g), ncol(expr))), ]
    keep_cols <- as.character(g$col_index)
    keep_idx <- as.integer(g$col_index) + 1
    expr <- expr[, keep_idx, drop = FALSE]; colnames(expr) <- keep_cols
    sdv <- apply(expr, 1, sd, na.rm = TRUE)
    expr <- expr[is.finite(sdv) & sdv > 1e-6, , drop = FALSE]
    rownames(g) <- as.character(g$col_index)
    keep <- intersect(rownames(g), colnames(expr))
    expr <- expr[, keep, drop = FALSE]; g <- g[keep, , drop = FALSE]
    real <- lapply(sets, function(s) intersect(s, rownames(expr)))
    real <- real[lengths(real) >= 10]
    sc <- gsva(expr, real, method = "ssgsea", kcdf = "none", ssgsea.norm = TRUE, verbose = FALSE)
    ci <- which(g$group == "infected"); bi <- which(g$group == "control")
    for (s in names(real)) {
      gg <- hedges_g(as.numeric(sc[s, ]), ci, bi)
      rows[[length(rows) + 1]] <- data.frame(dataset = gse, comparison = "overall", signature = s,
        g = gg[1], se = gg[2], n_case = length(ci), n_ctrl = length(bi), stringsAsFactors = FALSE)
    }
  }
  df <- do.call(rbind, rows)
  write.table(df, file.path(OUT, sprintf("signature_effects_t7_%d.tsv", top_n)),
              sep = "\t", row.names = FALSE, quote = FALSE)
  cat("TOP", top_n, "effects", nrow(df), "\n", flush = TRUE)
}
