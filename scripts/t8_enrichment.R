# T8 enrichment: GO BP and KEGG for the 484 cross-infection consensus genes (mouse space)
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(ggplot2)
})
.__args <- commandArgs(trailingOnly = FALSE)
.__file <- sub("^--file=", "", grep("^--file=", .__args, value = TRUE)[1])
S1 <- Sys.getenv("PNTD_ROOT", unset = normalizePath(file.path(dirname(.__file), "..", ".."), mustWork = FALSE))
g <- read.delim(file.path(S1, "gene_meta.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
cons <- g[g$q_BH < 0.05 & g$n_consistent == 5, ]
universe <- unique(g$gene)

sets <- list(
  ALL = cons$gene,
  UP = cons$gene[cons$logFC > 0],
  DOWN = cons$gene[cons$logFC < 0]
)
cat("sizes", paste(names(sets), lengths(sets), sep = "=", collapse = " "), "\n", flush = TRUE)

write_set <- function(df, name) {
  if (is.null(df) || nrow(df) == 0) return(invisible(NULL))
  out <- data.frame(set = name, term = df$Description, geneID = df$geneID,
                    Count = df$Count, geneRatio = df$GeneRatio,
                    pvalue = df$pvalue, qvalue = df$qvalue, stringsAsFactors = FALSE)
  write.table(out, file.path(S1, paste0("enrichment_", name, ".tsv")),
              sep = "\t", row.names = FALSE, quote = FALSE)
}

go_rows <- list(); kegg_rows <- list()
for (nm in names(sets)) {
  genes <- sets[[nm]]
  if (length(genes) < 5) next
  eg <- bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)
  bg <- bitr(universe, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)
  go <- enrichGO(gene = eg$ENTREZID, universe = bg$ENTREZID, OrgDb = org.Mm.eg.db,
                 keyType = "ENTREZID", ont = "BP", pAdjustMethod = "BH",
                 pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = TRUE)
  kegg <- enrichKEGG(gene = eg$ENTREZID, universe = bg$ENTREZID, organism = "mmu",
                     pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05)
  if (!is.null(kegg)) kegg <- setReadable(kegg, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
  cat(nm, "mapped", nrow(eg), "GO terms", if (is.null(go)) 0 else nrow(go),
      "KEGG", if (is.null(kegg)) 0 else nrow(kegg), "\n", flush = TRUE)
  write_set(as.data.frame(go), paste0("go_", nm))
  write_set(as.data.frame(kegg), paste0("kegg_", nm))
  if (!is.null(go)) {
    d <- as.data.frame(go)
    d$set <- nm
    go_rows[[length(go_rows) + 1]] <- d
  }
  if (!is.null(kegg)) {
    d <- as.data.frame(kegg)
    d$set <- nm
    kegg_rows[[length(kegg_rows) + 1]] <- d
  }
}
all_go <- if (length(go_rows)) do.call(rbind, go_rows) else data.frame()
all_kegg <- if (length(kegg_rows)) do.call(rbind, kegg_rows) else data.frame()

# Dot plot: top 12 terms per set (GO), top 10 per set (KEGG)
mk_plot <- function(df, ntop, title, fname) {
  if (is.null(df) || nrow(df) == 0) return(invisible(NULL))
  pick <- function(d) head(d[order(d$qvalue, -d$Count), ], ntop)
  d <- do.call(rbind, lapply(split(df, df$set), pick))
  if (nrow(d) == 0) return(invisible(NULL))
  d$term <- factor(d$Description, levels = unique(d$Description))
  d$set <- factor(d$set, levels = c("UP", "DOWN", "ALL"))
  p <- ggplot(d, aes(x = Count, y = term, color = qvalue, shape = set)) +
    geom_point(size = 3) +
    scale_color_gradient(low = "#C0392B", high = "#F5B7B1") +
    facet_wrap(~ set, scales = "free_y", ncol = 1) +
    theme_bw(base_size = 9) + labs(x = "Gene count", y = "", color = "BH q", title = title) +
    theme(strip.background = element_rect(fill = "grey92"))
  ggsave(file.path(S1, fname), p, width = 10, height = 3.2 + 1.8 * length(unique(d$set)), dpi = 300)
  ggsave(file.path(S1, sub("\\.png$", ".pdf", fname)), p, width = 10, height = 3.2 + 1.8 * length(unique(d$set)))
  ggsave(file.path(S1, sub("\\.png$", ".eps", fname)), p, width = 10, height = 3.2 + 1.8 * length(unique(d$set)))
  ggsave(file.path(S1, sub("\\.png$", ".tiff", fname)), p, width = 10, height = 3.2 + 1.8 * length(unique(d$set)), dpi = 300, compression = "lzw")
}
mk_plot(all_go, 12, "GO biological process: 484-gene consensus (mouse)", "fig4_enrichment_go.png")
mk_plot(all_kegg, 10, "KEGG pathways: 484-gene consensus (mouse)", "fig5_enrichment_kegg.png")

cat("ENRICHMENT DONE\n", flush = TRUE)
