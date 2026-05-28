#!/usr/bin/env Rscript
# Step 2 V5-class (limma): Pseudobulk DEG following Pineda et al. Cell 2024
#
# Key differences from run_edger_deg.R:
#   - Sum counts ÷ n_cells → mean counts → logCPM (not raw counts + edgeR)
#   - Gene filter: ≥10% cells express gene (not 5%)
#   - min group n: ≥4 per group (not 3)
#   - SVA: regress out from expression (removeBatchEffect), not covariate
#   - limma + eBayes (trend=TRUE, robust=TRUE) (not edgeR QLF)
#   - Extra output: zscore_lfc (per-condition Z score of logFC)
#
# Usage:
#   Rscript run_limma_deg_v5_class.R \
#     results/pseudobulk_expr_v5_class.parquet \
#     results/pseudobulk_meta_v5_class.parquet \
#     results/deg_limma_v5_class.csv \
#     AD,ALS,HD,MS,PD,FTD \
#     brain_region_level3 \
#     results/pseudobulk_nnonzero_v5_class.parquet

suppressPackageStartupMessages({
  library(limma)
  library(sva)
  library(dplyr)
  library(readr)
  library(arrow)
})

# ── Parameters ────────────────────────────────────────────────────────────────
args       <- commandArgs(trailingOnly = TRUE)
expr_file  <- if (length(args) >= 1) args[1] else "results/pseudobulk_expr_v5_class.parquet"
meta_file  <- if (length(args) >= 2) args[2] else "results/pseudobulk_meta_v5_class.parquet"
out_merged <- if (length(args) >= 3) args[3] else "results/deg_limma_v5_class.csv"
diseases   <- if (length(args) >= 4) strsplit(args[4], ",")[[1]] else
                c("AD", "ALS", "HD", "MS", "PD", "FTD")
region_col <- if (length(args) >= 5) args[5] else "brain_region_level3"
nz_file    <- if (length(args) >= 6) args[6] else "results/pseudobulk_nnonzero_v5_class.parquet"

min_group_n     <- 4     # ≥4 disease AND ≥4 healthy (Pineda et al.)
DETECT_THRESH   <- 0.10  # ≥10% cells express gene
MIN_N_FOR_SVA   <- 12
SV_CAP_FACTOR   <- 5
MAX_CTRL_RATIO  <- 3
HEALTHY         <- "Healthy"
EXCLUDE_REGIONS <- c("Frontal Lobe", "Mixed", "Cerebral Cortex")
MIN_CELLS       <- 20    # exclude pseudobulk samples with <20 cells (Pineda et al.)

out_stem <- sub("\\.csv$", "", basename(out_merged))
out_dir  <- file.path(dirname(out_merged),
                      paste0("per_disease_region_celltype_", out_stem))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat(sprintf("\n%s\n", strrep("=", 70)))
cat("Step 2 V5-class: limma + SVA regress-out (Pineda et al. method)\n")
cat(sprintf("%s\n", strrep("=", 70)))
cat(sprintf("  expr     : %s\n", expr_file))
cat(sprintf("  meta     : %s\n", meta_file))
cat(sprintf("  diseases : %s\n", paste(diseases, collapse = ", ")))
cat(sprintf("  SVA: n >= %d, cap = floor(n/%d), regress-out mode\n",
            MIN_N_FOR_SVA, SV_CAP_FACTOR))

# ── Load data ─────────────────────────────────────────────────────────────────
cat("\n[1/3] Loading data...\n")

read_pq <- function(path) {
  df <- as.data.frame(read_parquet(path))
  df
}

expr_df    <- read_pq(expr_file)
gene_names <- expr_df[[1]]
expr       <- as.matrix(expr_df[, -1])
rownames(expr) <- gene_names
storage.mode(expr) <- "double"
cat(sprintf("  expr: %d genes × %d samples\n", nrow(expr), ncol(expr)))

meta <- read_pq(meta_file)
rownames(meta) <- meta$Pseudobulk_id
cat(sprintf("  meta: %d samples\n", nrow(meta)))

nz_df  <- read_pq(nz_file)
nz_mat <- as.matrix(nz_df[, -1])
rownames(nz_mat) <- nz_df[[1]]

common_ids <- intersect(colnames(expr), rownames(meta))
expr   <- expr[, common_ids, drop = FALSE]
nz_mat <- nz_mat[, common_ids, drop = FALSE]
meta   <- meta[common_ids, , drop = FALSE]
cat(sprintf("  Aligned: %d shared samples\n", length(common_ids)))

# ── Filter low-cell pseudobulk samples ───────────────────────────────────────
keep_cells <- meta$n_cells >= MIN_CELLS
n_removed  <- sum(!keep_cells)
if (n_removed > 0) {
  cat(sprintf("  Removed %d samples with n_cells < %d\n", n_removed, MIN_CELLS))
  keep_ids <- rownames(meta)[keep_cells]
  expr   <- expr[, keep_ids, drop = FALSE]
  nz_mat <- nz_mat[, keep_ids, drop = FALSE]
  meta   <- meta[keep_ids, , drop = FALSE]
  cat(sprintf("  Remaining: %d samples\n", nrow(meta)))
}

# ── Healthy matching ──────────────────────────────────────────────────────────
healthy_for_disease <- function(meta, disease) {
  pat    <- paste0("(^|/)", disease, "(/|$)")
  is_hlt <- meta$Disease_consistent == HEALTHY
  src    <- gsub(" ", "", as.character(meta$source_Studies))
  src[is.na(src)] <- ""
  is_hlt & grepl(pat, src, perl = TRUE)
}

# Extended matching: source_Studies match OR same Pubmed_id as disease samples
# in the given region × cell_type (study-internal controls).
healthy_for_disease_ext <- function(meta, disease, region, cell_type, region_col) {
  source_match <- healthy_for_disease(meta, disease)
  in_rc  <- meta$cell_type == cell_type & meta[[region_col]] == region
  dis_pubs <- unique(meta$Pubmed_id[
    meta$Disease_consistent == disease & in_rc
  ])
  is_hlt <- meta$Disease_consistent == HEALTHY
  pub_match <- is_hlt & (meta$Pubmed_id %in% dis_pubs)
  source_match | pub_match
}

make_dummies <- function(x, prefix) {
  x <- as.character(x)
  x[is.na(x) | x == "nan" | x == ""] <- "Unknown"
  lev <- sort(unique(x))
  if (length(lev) <= 1) return(matrix(nrow = length(x), ncol = 0))
  mat <- model.matrix(~ factor(x, levels = lev))[, -1, drop = FALSE]
  colnames(mat) <- paste0(prefix, lev[-1])
  mat
}

# ── Per-condition limma ───────────────────────────────────────────────────────
run_one_condition <- function(expr, meta, disease, region, cell_type,
                              region_col, nz_mat) {

  in_rc        <- meta$cell_type == cell_type & meta[[region_col]] == region
  is_dis       <- meta$Disease_consistent == disease

  # Primary: source_Studies-based matching
  is_hlt_match <- healthy_for_disease(meta, disease)
  n_dis        <- sum(is_dis & in_rc)
  n_hlt_match  <- sum(is_hlt_match & in_rc)

  if (n_dis < min_group_n) return(NULL)

  MIN_MATCHED_HLT <- 3L

  # Fallback: if source_Studies match < 3, try study-internal healthy (same Pubmed_id)
  hlt_source <- "matched"
  if (n_hlt_match < MIN_MATCHED_HLT) {
    is_hlt_match <- healthy_for_disease_ext(meta, disease, region, cell_type, region_col)
    n_hlt_match  <- sum(is_hlt_match & in_rc)
    hlt_source   <- "pub_fallback"
  }

  if (n_hlt_match < MIN_MATCHED_HLT) return(NULL)

  is_hlt_used <- is_hlt_match & in_rc
  hlt_source  <- hlt_source

  n_hlt <- sum(is_hlt_used)
  if (n_hlt < MIN_MATCHED_HLT) return(NULL)

  # 3x cap on healthy
  if (n_hlt > n_dis * MAX_CTRL_RATIO) {
    hlt_cap     <- n_dis * MAX_CTRL_RATIO
    hlt_ids_all <- rownames(meta)[is_hlt_used]
    matched_ids <- rownames(meta)[is_hlt_match & in_rc]
    matched_keep <- intersect(matched_ids, hlt_ids_all)
    remaining   <- setdiff(hlt_ids_all, matched_keep)
    n_fill      <- max(0, hlt_cap - length(matched_keep))
    set.seed(42)
    filled      <- if (n_fill > 0 && length(remaining) > 0)
                     sample(remaining, min(n_fill, length(remaining))) else character(0)
    hlt_ids_sel <- c(matched_keep, filled)
    is_hlt_used <- rownames(meta) %in% hlt_ids_sel
    n_hlt       <- length(hlt_ids_sel)
    hlt_source  <- paste0(hlt_source, "_capped")
  }

  mask    <- in_rc & (is_dis | is_hlt_used)
  m       <- meta[mask, , drop = FALSE]
  counts  <- expr[, rownames(m), drop = FALSE]
  nz_sub  <- nz_mat[, rownames(m), drop = FALSE]
  n_total <- ncol(counts)
  n_dis   <- sum(m$Disease_consistent == disease)
  n_hlt   <- sum(m$Disease_consistent == HEALTHY)

  disease_vec <- ifelse(m$Disease_consistent == disease, "disease", "healthy")
  disease_fac <- factor(disease_vec, levels = c("healthy", "disease"))

  # ── Sum → mean (÷ n_cells) → logCPM ─────────────────────────────────────
  n_cells_vec <- m$n_cells
  # mean counts: divide each sample's counts by its n_cells
  mean_counts <- sweep(counts, 2, n_cells_vec, "/")

  # library-size normalization → logCPM
  lib_sizes <- colSums(mean_counts)
  logcpm    <- log2(sweep(mean_counts, 2, lib_sizes, "/") * 1e6 + 0.5)

  # ── Gene filter: ≥10% detection in disease OR healthy ────────────────────
  dis_ids <- rownames(m)[disease_fac == "disease"]
  hlt_ids <- rownames(m)[disease_fac == "healthy"]
  n_cells_dis <- sum(n_cells_vec[disease_fac == "disease"])
  n_cells_hlt <- sum(n_cells_vec[disease_fac == "healthy"])

  detect_dis <- rowSums(nz_sub[rownames(logcpm), dis_ids, drop = FALSE]) / n_cells_dis
  detect_hlt <- rowSums(nz_sub[rownames(logcpm), hlt_ids, drop = FALSE]) / n_cells_hlt
  keep_genes <- (detect_dis >= DETECT_THRESH) | (detect_hlt >= DETECT_THRESH)
  logcpm     <- logcpm[keep_genes, , drop = FALSE]
  if (nrow(logcpm) == 0) return(NULL)

  # ── SVA: ~Group only (Pineda et al. approach) ────────────────────────────
  # SVA sees ~disease only → captures ALL confounders (sex, age, batch, unknown)
  # removeBatchEffect removes SVs + known Pubmed_id batch → limma runs ~Group only
  n_sv_used <- 0L
  sv_note   <- "none"
  expr_clean <- logcpm

  mod1_sva <- model.matrix(~ disease_fac)
  mod0_sva <- matrix(1, n_total, 1)

  # Known batch: Pubmed_id dummies
  # Only apply if ≥2 studies appear in BOTH disease AND healthy groups.
  # When disease is concentrated in 1 study, batch and disease are aliased
  # → skip pubmed correction to avoid overcorrection.
  dis_pub    <- unique(m$Pubmed_id[disease_fac == "disease"])
  hlt_pub    <- unique(m$Pubmed_id[disease_fac == "healthy"])
  shared_pub <- intersect(dis_pub, hlt_pub)
  if (length(shared_pub) >= 2) {
    pubmed_mat <- make_dummies(m$Pubmed_id, prefix = "Pub_")
  } else {
    pubmed_mat <- matrix(nrow = n_total, ncol = 0)
  }

  if (n_total >= MIN_N_FOR_SVA) {
    n_sv_est <- tryCatch(num.sv(logcpm, mod1_sva, method = "leek"),
                         error = function(e) 0L)
    n_sv_cap <- floor(n_total / SV_CAP_FACTOR)
    n_sv     <- min(n_sv_est, n_sv_cap)

    if (n_sv > 0) {
      sv_obj <- tryCatch(sva(logcpm, mod1_sva, mod0_sva, n.sv = n_sv),
                         error = function(e) NULL)
      if (!is.null(sv_obj) && !is.null(sv_obj$sv)) {
        sv_mat    <- sv_obj$sv
        n_sv_used <- ncol(sv_mat)
        sv_note   <- sprintf("cap%d(est%d)_grouponly+pubmed", n_sv_cap, n_sv_est)

        covars <- if (ncol(pubmed_mat) > 0) cbind(sv_mat, pubmed_mat) else sv_mat
        expr_clean <- removeBatchEffect(logcpm,
                                        covariates = covars,
                                        design     = mod1_sva)
      } else if (ncol(pubmed_mat) > 0) {
        sv_note    <- sprintf("cap%d(est%d)_pubmed_only", n_sv_cap, n_sv_est)
        expr_clean <- removeBatchEffect(logcpm,
                                        covariates = pubmed_mat,
                                        design     = mod1_sva)
      }
    } else {
      # n_sv=0 but may still have multi-study batch
      if (ncol(pubmed_mat) > 0) {
        sv_note    <- sprintf("cap%d(est0)_pubmed_only", n_sv_cap)
        expr_clean <- removeBatchEffect(logcpm,
                                        covariates = pubmed_mat,
                                        design     = mod1_sva)
      } else {
        sv_note <- sprintf("cap%d(est0)_grouponly", n_sv_cap)
      }
    }
  } else {
    # n_total < MIN_N_FOR_SVA: skip SVA but still apply pubmed correction
    if (ncol(pubmed_mat) > 0) {
      sv_note    <- sprintf("skipped(n=%d<%d)_pubmed_only", n_total, MIN_N_FOR_SVA)
      expr_clean <- removeBatchEffect(logcpm,
                                      covariates = pubmed_mat,
                                      design     = mod1_sva)
    } else {
      sv_note <- sprintf("skipped(n=%d<%d)", n_total, MIN_N_FOR_SVA)
    }
  }

  # ── limma: ~Group only (Pineda et al. approach) ───────────────────────────
  design_simple <- model.matrix(~ disease_fac)
  colnames(design_simple)[2] <- "Disease"

  fit  <- tryCatch(lmFit(expr_clean, design_simple), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  fit  <- tryCatch(eBayes(fit, trend = TRUE, robust = TRUE), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  tt   <- topTable(fit, coef = "Disease", n = Inf, sort.by = "none")

  # ── Z score of logFC (per-condition, center=0) ───────────────────────────
  lfc_sd      <- sd(tt$logFC, na.rm = TRUE)
  zscore_lfc  <- if (lfc_sd > 0) tt$logFC / lfc_sd else rep(0, nrow(tt))

  result <- data.frame(
    gene           = rownames(tt),
    logfoldchanges = tt$logFC,
    zscore_lfc     = zscore_lfc,
    stat           = tt$t,
    pvals          = tt$P.Value,
    pvals_adj      = tt$adj.P.Val,
    baseMean       = rowMeans(expr_clean),
    n_sv_used      = n_sv_used,
    sv_note        = sv_note,
    n_samples      = n_total,
    n_disease      = n_dis,
    n_healthy      = n_hlt,
    healthy_source = hlt_source,
    disease        = disease,
    region         = region,
    cell_type      = cell_type,
    stringsAsFactors = FALSE
  )
  result
}

# ── Loop over conditions ──────────────────────────────────────────────────────
cat("\n[2/3] Running limma per condition...\n")

all_results <- list()
status_ok   <- 0L
status_skip <- 0L

for (disease in diseases) {
  dis_pubs_all <- unique(meta$Pubmed_id[meta$Disease_consistent == disease])
  dis_mask <- meta$Disease_consistent == disease |
              healthy_for_disease(meta, disease) |
              (meta$Disease_consistent == HEALTHY & meta$Pubmed_id %in% dis_pubs_all)
  dis_meta <- meta[dis_mask, , drop = FALSE]
  # Note: the broad dis_mask includes study-internal healthy as candidates.
  # run_one_condition applies pub_match only as fallback when source_match < MIN_MATCHED_HLT.
  regions  <- sort(setdiff(
    unique(na.omit(dis_meta[[region_col]][dis_meta$Disease_consistent == disease])),
    EXCLUDE_REGIONS
  ))

  for (region in regions) {
    reg_mask   <- dis_meta[[region_col]] == region
    cell_types <- sort(unique(na.omit(
      dis_meta$cell_type[dis_meta$Disease_consistent == disease & reg_mask]
    )))

    for (ct in cell_types) {
      res <- tryCatch(
        run_one_condition(expr, meta, disease, region, ct, region_col, nz_mat),
        error = function(e) { message("ERROR: ", conditionMessage(e)); NULL }
      )

      if (!is.null(res) && nrow(res) > 0) {
        n_sig    <- sum(res$pvals_adj < 0.05, na.rm = TRUE)
        n_sig_z  <- sum(res$pvals_adj < 0.05 & abs(res$zscore_lfc) > 1, na.rm = TRUE)
        cat(sprintf(
          "  ✓ %s | %s | %s | n=%d+%d [%s] | sv=%d(%s) | FDR<0.05=%d | +|Z|>1=%d\n",
          disease, region, ct,
          res$n_disease[1], res$n_healthy[1], res$healthy_source[1],
          res$n_sv_used[1], res$sv_note[1],
          n_sig, n_sig_z
        ))

        safe_region <- gsub("[/ ]", "_", region)
        safe_ct     <- gsub("[/ ]", "_", ct)
        out_file    <- file.path(out_dir,
                        sprintf("deg_%s_%s_%s.csv", disease, safe_region, safe_ct))
        write_csv(res, out_file)

        all_results[[length(all_results) + 1]] <- res
        status_ok <- status_ok + 1L
      } else {
        status_skip <- status_skip + 1L
      }
    }
  }
}

# ── Save merged ───────────────────────────────────────────────────────────────
cat(sprintf("\n[3/3] Saving results...\n"))
cat(sprintf("  Done: %d, Skipped: %d\n", status_ok, status_skip))

if (length(all_results) > 0) {
  combined <- bind_rows(all_results)
  write_csv(combined, out_merged)

  n_sig   <- sum(combined$pvals_adj < 0.05, na.rm = TRUE)
  n_sig_z <- sum(combined$pvals_adj < 0.05 & abs(combined$zscore_lfc) > 1, na.rm = TRUE)

  cat(sprintf("\n%s\n", strrep("=", 70)))
  cat(sprintf("✓ Results saved: %s\n", out_merged))
  cat(sprintf("  Total rows       : %d\n", nrow(combined)))
  cat(sprintf("  Sig FDR<0.05     : %d\n", n_sig))
  cat(sprintf("  Sig FDR<0.05+|Z|>1 : %d\n", n_sig_z))
  cat(sprintf("%s\n", strrep("=", 70)))

  cat("\nBy disease:\n")
  for (d in diseases) {
    sub <- combined[combined$disease == d, ]
    if (nrow(sub) == 0) next
    n1 <- sum(sub$pvals_adj < 0.05, na.rm = TRUE)
    n2 <- sum(sub$pvals_adj < 0.05 & abs(sub$zscore_lfc) > 1, na.rm = TRUE)
    cat(sprintf("  %-6s: %d FDR<0.05  |  %d FDR<0.05+|Z|>1\n", d, n1, n2))
  }
}

cat(sprintf("\n%s\n", strrep("=", 70)))
cat("Done.\n")
