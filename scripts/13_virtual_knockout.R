# 13 — single-cell virtual knockout (scTenifoldKnk).
#
# ma_step_tenifoldknk() is the OmicsGWAS wrapper around scTenifoldKnk 2.0.0:
# it builds one network per sample, deletes the target gene in silico, and
# returns the per-gene perturbation statistic. SDCCAG8 is knocked out in every
# sample; HMGA2 is the positive control; 1,696 genes pass the expression
# filter. The per-sample results are then combined with a Stouffer
# meta-analysis and a 10,000-permutation gene-set test.
source("scripts/_common.R")

ko_dir <- file.path(RES, "virtual_ko")
dir.create(ko_dir, showWarnings = FALSE, recursive = TRUE)

single <- readRDS(PTC_SINGLE_RDS)

## --- per-sample knockout -------------------------------------------------
for (gene in KO_GENES) {
  f <- file.path(ko_dir, sprintf("knockout_%s.rds", gene))
  if (guard(f)) {
    res <- ma_step_tenifoldknk(
      single_data  = single,
      genes        = gene,
      out_dir      = ko_dir,
      celltype     = PTC_CELLTYPE,     # tumour epithelium
      celltype_col = "cell_type",
      assay        = "RNA",
      nfeatures    = 6000,
      max_cells    = 3000,
      nc_nNet      = 10
    )
    saveRDS(res, f)
  }
}

## --- Stouffer meta-analysis across samples ------------------------------
sample_files <- list.files(ko_dir, pattern = "^perturbation_.*\\.rds$", full.names = TRUE)
if (length(sample_files) > 0 && guard(file.path(ko_dir, "stouffer_meta.tsv"))) {
  meta <- data.table::rbindlist(lapply(sample_files, function(f) {
    d <- readRDS(f)
    data.table(gene = rownames(d), z = d$Z, sample = basename(f))
  }))
  stouffer <- meta[, .(z_meta = sum(z) / sqrt(.N)), by = gene]
  data.table::fwrite(stouffer, file.path(ko_dir, "stouffer_meta.tsv"), sep = "\t")
}

## --- gene-set permutation test ------------------------------------------
# MSigDB C2 gene sets are read from the GMT file in config/config.R; the
# permutation test is run locally because OmicsGWAS has no wrapper for it.
if (file.exists(file.path(ko_dir, "stouffer_meta.tsv")) && guard(file.path(ko_dir, "geneset_test.tsv"))) {
  st <- data.table::fread(file.path(ko_dir, "stouffer_meta.tsv"))

  read_gmt <- function(path) {
    lines <- readLines(path, warn = FALSE)
    parts <- strsplit(lines, "\t")
    sets  <- lapply(parts, function(p) p[-c(1, 2)])
    names(sets) <- vapply(parts, `[`, character(1), 1)
    sets
  }
  gmt <- read_gmt(MSIGDB_GMT_C2)
  genesets <- lapply(gmt, function(g) intersect(g, st$gene))
  genesets <- genesets[lengths(genesets) >= 15]

  test <- data.table::rbindlist(lapply(names(genesets), function(gs) {
    inside  <- st[gene %in% genesets[[gs]], z_meta]
    outside <- st[!gene %in% genesets[[gs]], z_meta]
    obs <- mean(inside) - mean(outside)
    null <- replicate(10000, {
      idx <- sample(nrow(st), length(inside))
      mean(st$z_meta[idx]) - mean(st$z_meta[-idx])
    })
    data.table(geneset = gs, n_genes = length(inside),
               delta_z = obs, p_perm = (sum(abs(null) >= abs(obs)) + 1) / 10001)
  }))
  test[, p_adj := stats::p.adjust(p_perm, "BH")]
  data.table::fwrite(test[order(p_perm)], file.path(ko_dir, "geneset_test.tsv"), sep = "\t")
}

log_step("stage 13 done: virtual knockout results in ", ko_dir)
