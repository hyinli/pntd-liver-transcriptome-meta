# T4: forest plots for signature effects (dataset-level + pooled)
suppressPackageStartupMessages({ library(ggplot2) })
.__args <- commandArgs(trailingOnly = FALSE)
.__file <- sub("^--file=", "", grep("^--file=", .__args, value = TRUE)[1])
S1 <- Sys.getenv("PNTD_ROOT", unset = normalizePath(file.path(dirname(.__file), "..", ".."), mustWork = FALSE))
eff <- read.delim(file.path(S1, "score/signature_effects.tsv"), check.names = FALSE)
meta <- read.delim(file.path(S1, "meta_primary.tsv"), check.names = FALSE)
sp <- c(GSE101656="Schistosoma", GSE25713="Schistosoma", GSE59276="Schistosoma",
        GSE24376="Echinococcus", GSE184297="Echinococcus")
e <- eff[eff$dataset %in% names(sp) & eff$comparison == "overall", ]
e$species <- sp[e$dataset]
e$lo <- e$g - 1.96 * e$se; e$hi <- e$g + 1.96 * e$se
m <- meta[meta$analysis == "primary_overall", ]
m$lo <- m$ci_lo; m$hi <- m$ci_hi
# build plot rows: datasets then pooled ALL then species pools
mk <- function(sig) {
  d <- e[e$signature == sig, c("dataset", "species", "g", "lo", "hi")]
  d$label <- paste0(d$dataset, " (", d$species, ")")
  d$type <- "dataset"; d$signature <- sig
  p <- m[m$signature == sig, c("label", "g", "lo", "hi")]
  p$type <- ifelse(p$label == "ALL", "pooled", "subgroup")
  p$species <- ifelse(p$label == "Schistosoma", "Schistosoma",
                      ifelse(p$label == "Echinococcus", "Echinococcus", "ALL"))
  p$signature <- sig
  rbind(d[, c("label", "species", "g", "lo", "hi", "type", "signature")],
        p[, c("label", "species", "g", "lo", "hi", "type", "signature")])
}
all <- do.call(rbind, lapply(unique(e$signature), mk))
all$signature <- factor(all$signature, levels = unique(e$signature))
all$ord <- seq_len(nrow(all))
cols <- c(Schistosoma="#C0392B", Echinococcus="#2471A3", ALL="#222222")
p <- ggplot(all, aes(x = ord, y = g, ymin = lo, ymax = hi, color = species)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_errorbar(width = 0.2, linewidth = 0.7) +
  geom_point(aes(shape = type, size = type)) +
  scale_shape_manual(values = c(dataset = 16, pooled = 18, subgroup = 17)) +
  scale_size_manual(values = c(dataset = 2.4, pooled = 4.2, subgroup = 3.2)) +
  scale_color_manual(values = cols) +
  facet_wrap(~ signature, scales = "free_y", ncol = 2) +
  scale_x_continuous(breaks = all$ord, labels = all$label) +
  coord_flip() + theme_bw(base_size = 9) +
  labs(x = "Label", y = "Hedges g (95% CI)", color = "Species / Pool",
       title = "Infection vs control: ssGSEA signature effects (primary overall comparison)") +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), strip.background = element_rect(fill = "grey92"))
ggsave(file.path(S1, "forest_signatures.png"), p, width = 13, height = 11, dpi = 300)
ggsave(file.path(S1, "forest_signatures.pdf"), p, width = 13, height = 11)
ggsave(file.path(S1, "forest_signatures.eps"), p, width = 13, height = 11)
ggsave(file.path(S1, "forest_signatures.tiff"), p, width = 13, height = 11, dpi = 300, compression = "lzw")
cat("FOREST DONE\n", flush = TRUE)
