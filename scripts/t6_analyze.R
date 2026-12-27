# T6: association of the 484-gene infection-consistent signature with human tumor cohorts
# Descriptive association only; no causal interpretation.
suppressPackageStartupMessages({ library(GSVA); library(survival); library(jsonlite) })
.__args <- commandArgs(trailingOnly = FALSE)
.__file <- sub("^--file=", "", grep("^--file=", .__args, value = TRUE)[1])
S1 <- Sys.getenv("PNTD_ROOT", unset = normalizePath(file.path(dirname(.__file), "..", ".."), mustWork = FALSE))
GD <- file.path(S1, "geo_data")
CL <- file.path(S1, "t6_clinical")
sig <- fromJSON(file.path(S1, "t6_human_sig.json"))
gm <- read.delim(file.path(S1, "t6_484_orthologs.tsv"), check.names = FALSE)
gm$dir <- ifelse(gm$logFC > 0, "up", "down")
set.seed(20261227)

hedges_g <- function(a, b) {
  a <- a[is.finite(a)]; b <- b[is.finite(b)]
  n1 <- length(a); n2 <- length(b)
  if (n1 < 2 || n2 < 2) return(c(NA, NA))
  s <- sqrt(((n1 - 1) * var(a) + (n2 - 1) * var(b)) / (n1 + n2 - 2))
  if (!is.finite(s) || s <= 1e-12) return(c(NA, NA))
  J <- 1 - 3 / (4 * (n1 + n2) - 9)
  g <- (mean(a) - mean(b)) / s * J
  se <- sqrt((n1 + n2) / (n1 * n2) + g^2 / (2 * (n1 + n2)))
  c(g, se)
}

score_meanz <- function(expr, up, dn) {
  Z <- t(scale(t(expr)))
  colnames(Z) <- colnames(expr)
  up <- intersect(up, rownames(Z)); dn <- intersect(dn, rownames(Z))
  colMeans(Z[up, , drop = FALSE]) - colMeans(Z[dn, , drop = FALSE])
}

uni_cox <- function(score, time, event, adj = NULL) {
  d <- data.frame(score = as.numeric(score), time = as.numeric(time), event = as.numeric(event))
  if (!is.null(adj)) {
    a <- as.data.frame(lapply(adj, as.numeric))
    rownames(a) <- NULL
    d <- cbind(d, a)
  }
  d <- d[complete.cases(d) & !is.na(d$time) & d$time > 0, , drop = FALSE]
  if (nrow(d) < 20 || sum(d$event) < 5) return(NULL)
  f <- as.formula(paste("Surv(time, event) ~ score",
                        if (!is.null(adj)) paste("+", paste(colnames(adj), collapse = "+")) else ""))
  fit <- tryCatch(coxph(f, data = d), error = function(e) { cat("  COX ERR:", conditionMessage(e), "\n", flush = TRUE); NULL })
  if (is.null(fit)) return(NULL)
  s <- summary(fit)$coefficients["score", ]
  c(HR = as.numeric(exp(s[1])), lo = as.numeric(exp(s[1] - 1.96 * s[3])),
    hi = as.numeric(exp(s[1] + 1.96 * s[3])), se = as.numeric(s[3]), z = as.numeric(s[4]),
    p = as.numeric(s[5]), n = nrow(d), events = sum(d$event))
}

COHORTS <- c("TCGA_LIHC", "TCGA_CHOL", "GSE76427", "GSE36376", "GSE14520")
all_scores <- list(); assoc <- list(); cox <- list(); genecox <- list(); nullres <- list()

for (coh in COHORTS) {
  mp <- file.path(GD, coh, "matrix_gene.tsv")
  if (!file.exists(mp)) next
  expr <- as.matrix(read.delim(mp, check.names = FALSE, row.names = 1, stringsAsFactors = FALSE))
  storage.mode(expr) <- "double"
  expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]
  expr <- expr[rowSums(is.na(expr)) == 0, , drop = FALSE]
  sdv <- apply(expr, 1, sd)
  expr <- expr[is.finite(sdv) & sdv > 1e-6, , drop = FALSE]
  up <- intersect(sig$up, rownames(expr)); dn <- intersect(sig$down, rownames(expr))
  cat("==", coh, "genes", nrow(expr), "samples", ncol(expr), "sig_up", length(up), "sig_dn", length(dn), "\n", flush = TRUE)
  if (length(up) < 20 || length(dn) < 50) next
  gsets <- list(UP = up, DOWN = dn)
  sc <- gsva(expr, gsets, method = "ssgsea", kcdf = "none", ssgsea.norm = TRUE, verbose = FALSE)
  s_ss <- as.numeric(sc["UP", ] - sc["DOWN", ])
  s_z <- score_meanz(expr, up, dn)
  md <- read.delim(file.path(GD, coh, "sample_metadata.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
  grp <- if (grepl("^TCGA", coh)) ifelse(substr(colnames(expr), 14, 15) == "01", "tumor", "normal") else md$characteristics
  grp <- ifelse(grepl("tumor", grp, ignore.case = TRUE), "tumor",
                ifelse(grepl("non-tumor|normal", grp, ignore.case = TRUE), "normal", "other"))
  z_ss <- (s_ss - mean(s_ss)) / (sd(s_ss) + 1e-12)
  z_z <- (s_z - mean(s_z)) / (sd(s_z) + 1e-12)
  all_scores[[length(all_scores) + 1]] <- data.frame(cohort = coh, sample = colnames(expr), group = grp,
                                                     score_ssgsea = s_ss, z_ssgsea = z_ss,
                                                     score_meanz = s_z, z_meanz = z_z, stringsAsFactors = FALSE)
  # tumor vs normal (descriptive)
  if (sum(grp == "tumor") >= 10 && sum(grp == "normal") >= 5) {
    gg <- hedges_g(s_ss[grp == "tumor"], s_ss[grp == "normal"])
    assoc[[length(assoc) + 1]] <- data.frame(cohort = coh, test = "tumor_vs_normal", n_tumor = sum(grp == "tumor"),
                                             n_ctrl = sum(grp == "normal"), g = gg[1], p = NA, stringsAsFactors = FALSE)
  }
  # clinical alignment
  cp <- file.path(CL, paste0(coh, ".tsv"))
  if (!file.exists(cp)) next
  clin <- read.delim(cp, check.names = FALSE, stringsAsFactors = FALSE)
  if (grepl("^TCGA", coh)) {
    clin$matrix_sample <- clin$sample
  } else {
    m <- match(clin$sample, md$title)
    clin$matrix_sample <- ifelse(is.na(m), NA, colnames(expr)[as.integer(md$sample_index[m]) + 1])
  }
  clin <- clin[!is.na(clin$matrix_sample) & clin$matrix_sample %in% colnames(expr), ]
  clin <- clin[grepl("tumor", grp[match(clin$matrix_sample, colnames(expr))]), ]
  clin$score <- z_ss[match(clin$matrix_sample, colnames(expr))]
  clin$score_z <- z_z[match(clin$matrix_sample, colnames(expr))]
  clin$gender_male <- if ("gender" %in% colnames(clin))
    ifelse(clin$gender %in% c("male", "1", "MALE"), 1, ifelse(clin$gender %in% c("female", "2", "FEMALE"), 0, NA)) else NA
  if (!is.null(clin$stage_early)) {
    a <- clin$score[clin$stage_early == 1]; b <- clin$score[clin$stage_early == 0]
    if (length(a) >= 5 && length(b) >= 5) {
      pt <- tryCatch(wilcox.test(a, b)$p.value, error = function(e) NA)
      assoc[[length(assoc) + 1]] <- data.frame(cohort = coh, test = "stage_early_vs_late",
        n_tumor = length(a), n_ctrl = length(b), g = hedges_g(a, b)[1], p = pt, stringsAsFactors = FALSE)
    }
  }
  if (coh %in% c("TCGA_LIHC", "TCGA_CHOL")) {
    a <- clin$score[is.finite(clin$grade_num) & clin$grade_num <= 2]
    b <- clin$score[is.finite(clin$grade_num) & clin$grade_num > 2]
    if (length(a) >= 5 && length(b) >= 5) {
      pt <- tryCatch(wilcox.test(a, b)$p.value, error = function(e) NA)
      assoc[[length(assoc) + 1]] <- data.frame(cohort = coh, test = "grade_G12_vs_G34",
        n_tumor = length(a), n_ctrl = length(b), g = hedges_g(a, b)[1], p = pt, stringsAsFactors = FALSE)
    }
  }
  if (coh == "GSE76427") {
    a <- clin$score[clin$bclc == "A"]; b <- clin$score[clin$bclc %in% c("B", "C")]
    if (length(a) >= 5 && length(b) >= 5) {
      pt <- tryCatch(wilcox.test(a, b)$p.value, error = function(e) NA)
      assoc[[length(assoc) + 1]] <- data.frame(cohort = coh, test = "bclc_A_vs_BC",
        n_tumor = length(a), n_ctrl = length(b), g = hedges_g(a, b)[1], p = pt, stringsAsFactors = FALSE)
    }
  }
  # OS Cox
  if (all(c("os_days", "os_event") %in% colnames(clin))) {
    adj <- clin[, intersect(c("age", "gender_male", "stage_early"), colnames(clin)), drop = FALSE]
    names(adj) <- c("age", "gender_male", "stage_early")[seq_len(ncol(adj))]
    u <- uni_cox(clin$score, clin$os_days, clin$os_event)
    m <- uni_cox(clin$score, clin$os_days, clin$os_event, adj)
    if (!is.null(u)) cox[[length(cox) + 1]] <- data.frame(cohort = coh, model = "univariate_OS", t(u), stringsAsFactors = FALSE)
    if (!is.null(m)) cox[[length(cox) + 1]] <- data.frame(cohort = coh, model = "multivariate_OS", t(m), stringsAsFactors = FALSE)
    # gene-level Cox (451 genes, univariate)
    tt <- clin$os_days; ee <- clin$os_event
    gres <- list()
    common <- intersect(gm$human_symbol, rownames(expr))
    for (g in common) {
      v <- as.numeric(expr[g, clin$matrix_sample])
      z <- (v - mean(v)) / (sd(v) + 1e-12)
      r <- uni_cox(z, tt, ee)
      if (!is.null(r)) gres[[g]] <- c(r["HR"], r["z"], r["p"], gm$logFC[match(g, gm$human_symbol)])
    }
    if (length(gres) > 0) {
      gd <- as.data.frame(do.call(rbind, gres)); names(gd) <- c("HR", "z", "p", "inf_logFC")
      gd$gene <- rownames(gd); gd$cohort <- coh; gd$q_BH <- p.adjust(gd$p, "BH")
      genecox[[length(genecox) + 1]] <- gd
    }
    # expression-matched null (1000 sets, mean-z score, same OS & stage tests)
    bm <- rowMeans(expr, na.rm = TRUE)
    br <- cut(bm, breaks = unique(quantile(bm, probs = seq(0, 1, 0.1), na.rm = TRUE)), labels = FALSE, include.lowest = TRUE)
    br[is.na(br)] <- 1
    idx <- split(seq_len(nrow(expr)), br)
    Z <- t(scale(t(expr))); colnames(Z) <- colnames(expr)
    nup <- length(up); ndn <- length(dn)
    nz <- numeric(1000); nst <- numeric(1000)
    for (i in 1:1000) {
      ds <- sample(seq_along(idx))
      pick <- function(k) {
        out <- integer(0)
        while (length(out) < k) {
          for (dd in ds) { p <- idx[[dd]]; if (length(p) > 0) out <- c(out, sample(p, 1)); if (length(out) >= k) break }
        }
        unique(out)[seq_len(k)]
      }
      su <- colMeans(Z[pick(nup), , drop = FALSE]); sd_ <- colMeans(Z[pick(ndn), , drop = FALSE])
      sv <- su - sd_
      sn <- (sv - mean(sv)) / (sd(sv) + 1e-12)
      rc <- uni_cox(sn[match(clin$matrix_sample, colnames(expr))], clin$os_days, clin$os_event)
      nz[i] <- if (is.null(rc)) NA else rc["z"]
      if (!is.null(clin$stage_early)) {
        aa <- sn[match(clin$matrix_sample[clin$stage_early == 1], colnames(expr))]
        bb <- sn[match(clin$matrix_sample[clin$stage_early == 0], colnames(expr))]
        nst[i] <- hedges_g(aa, bb)[1]
      }
    }
    obs_cox <- uni_cox(clin$score_z, clin$os_days, clin$os_event)["z"]
    # use s_z-based observation to match null mean-z score
    o_st <- if (!is.null(clin$stage_early)) hedges_g(clin$score_z[clin$stage_early == 1], clin$score_z[clin$stage_early == 0])[1] else NA
    nullres[[length(nullres) + 1]] <- data.frame(cohort = coh,
      obs_cox_z = as.numeric(obs_cox),
      null_cox_z_mean = as.numeric(mean(as.numeric(nz), na.rm = TRUE)),
      null_cox_z_sd = as.numeric(sd(as.numeric(nz), na.rm = TRUE)),
      emp_p_cox = as.numeric(mean(abs(as.numeric(nz)) >= abs(as.numeric(obs_cox)), na.rm = TRUE)),
      obs_stage_g = as.numeric(o_st),
      null_stage_g_mean = as.numeric(mean(as.numeric(nst), na.rm = TRUE)),
      null_stage_g_sd = as.numeric(sd(as.numeric(nst), na.rm = TRUE)),
      emp_p_stage = as.numeric(if (is.finite(o_st)) mean(abs(as.numeric(nst)) >= abs(as.numeric(o_st)), na.rm = TRUE) else NA),
      stringsAsFactors = FALSE)
    cat("  OS Cox uni HR", round(u["HR"], 3), "p", signif(u["p"], 3),
        "| multi HR", if (!is.null(m)) round(m["HR"], 3) else NA,
        "| null emp_p", round(mean(abs(nz) >= abs(obs_cox), na.rm = TRUE), 4), "\n", flush = TRUE)
  }
}

write.table(do.call(rbind, all_scores), file.path(S1, "t6_scores.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(do.call(rbind, assoc), file.path(S1, "t6_associations.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(do.call(rbind, cox), file.path(S1, "t6_cox.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(do.call(rbind, genecox), file.path(S1, "t6_gene_cox.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(do.call(rbind, nullres), file.path(S1, "t6_null.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
cat("T6 DONE\n", flush = TRUE)
