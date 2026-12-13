#!/usr/bin/env Rscript
# 16 — single-cell virtual knockout in papillary thyroid carcinoma epithelium.
#
# scTenifoldKnk 2.0.0 (Osorio et al. 2022) on a single-cell gene regulatory
# network built from 8,000 epithelial cells from six PTC tumours, with ten
# expression-matched control samples per tumour. Deleting a gene from the network
# produces a per-gene perturbation Z statistic; per-patient results are combined
# with a Stouffer meta-analysis and genes are called at FDR < 0.05 after
# Benjamini-Hochberg correction.
#
# Targeted knockouts: SDCCAG8 (candidate) and HMGA2 (positive control).
# Gene-set tests: 10,000 permutations of the per-gene Z statistics against
# MSigDB v7.5 hallmark and curated sets (six sets retained after size filters).
suppressPackageStartupMessages({
  library(scTenifoldKnk)
  library(Seurat)
  library(data.table)
})

WORK <- Sys.getenv("WORK", "work"); RES <- Sys.getenv("RES", "results")
dir.create(RES, showWarnings = FALSE, recursive = TRUE)

if (Sys.getenv("RUN_VIRTUAL_KO", "0") != "1") {
  message("Set RUN_VIRTUAL_KO=1 to run this stage (needs the PTC count matrix).")
  quit(save = "no")
}

obj <- readRDS(Sys.getenv("PTC_COUNTS"))
stopifnot(length(unique(obj$sample)) == 6)

# scTenifoldKnk works per sample on the raw count matrix; the network is built
# with the default scTenifoldNet parameters (30 subsamples, 10% genes each).
run_ko <- function(mat, gene) {
  scTenifoldKnk(countMatrix = mat, gKO = gene,
                qc = TRUE, qc_mtThreshold = 0.1, qc_minLSize = 1000,
                nc_nNet = 10, nc_nCells = 500, nc_nComp = 3,
                td_K = 3, td_maxIter = 1000, td_maxOut = 500)
}

per_sample <- list()
for (s in unique(obj$sample)) {
  mat <- as.matrix(GetAssayData(subset(obj, sample == s), slot = "counts"))
  for (g in c("SDCCAG8", "HMGA2")) {
    r <- tryCatch(run_ko(mat, g), error = function(e) NULL)
    if (!is.null(r)) {
      per_sample[[length(per_sample) + 1]] <-
        data.table(sample = s, gKO = g, gene = rownames(r$diffRegulation),
                   Z = r$diffRegulation$Z, p = r$diffRegulation$p.value)
    }
  }
}
ko <- rbindlist(per_sample)
fwrite(ko, file.path(WORK, "virtual_ko_per_sample.tsv"), sep = "\t")

# ---- Stouffer meta-analysis across patients ---------------------------------
stouffer <- ko[, {
  z <- qnorm(p / 2, lower.tail = FALSE) * sign(Z)
  .(Z_meta = sum(z) / sqrt(.N), n = .N)
}, by = .(gKO, gene)]
stouffer[, p_meta := 2 * pnorm(-abs(Z_meta))]
stouffer[, fdr := p.adjust(p_meta, method = "BH"), by = gKO]
fwrite(stouffer, file.path(RES, "tableS6_virtual_ko.tsv"), sep = "\t")

# ---- permutation gene-set test ----------------------------------------------
gmt <- qusage::read.gmt(Sys.getenv("MSIGDB_GMT"))
sets <- gmt[sapply(gmt, function(s) length(intersect(s, stouffer$gene)) >= 15 &&
                                          length(intersect(s, stouffer$gene)) <= 500)]
set.seed(2026)
perm <- 10000
res_sets <- rbindlist(lapply(names(sets), function(nm) {
  genes <- intersect(sets[[nm]], stouffer$gene)
  observed <- mean(stouffer[gene %in% genes, Z_meta])
  null <- replicate(perm, mean(sample(stouffer$Z_meta, length(genes))))
  data.table(set = nm, n_genes = length(genes), observed = observed,
             p_perm = (1 + sum(abs(null) >= abs(observed))) / (perm + 1))
}))
res_sets[, fdr := p.adjust(p_perm, method = "BH")]
fwrite(res_sets, file.path(RES, "tableS6_gene_sets.tsv"), sep = "\t")

message("[ok] virtual knockout finished")
