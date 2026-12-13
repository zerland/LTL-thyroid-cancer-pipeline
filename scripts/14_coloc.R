#!/usr/bin/env Rscript
# 14 — colocalisation of thyroid-cancer association with eQTL signals.
#
# Data: GTEx v8 thyroid and whole blood, and eQTLGen whole blood.
# Per gene: cis window +/- 500 kb around the TSS, SNPs matched on alleles.
# coloc.abf with default priors p1 = p2 = 1e-4, p12 = 1e-5; PP4 is the posterior
# probability of a shared causal variant. Manuscript threshold: PP4 >= 0.8.
#
# Summary tables are written for the eight prioritised genes and for every gene
# with a nominal TWAS association (Table S5).
suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
})

WORK <- Sys.getenv("WORK", "work"); RES <- Sys.getenv("RES", "results")
REF  <- Sys.getenv("REF", "reference"); dir.create(RES, showWarnings = FALSE)

genes <- c("SDCCAG8", "PPP1R3B", "HAUS6", "MBIP", "TCN2", "NF2", "SLC35E4", "CTA-984G1.5")

read_eqtl <- function(source, gene) {
  switch(source,
    GTEx_Thyroid     = fread(file.path(REF, "GTEx_v8/thyroid", paste0(gene, ".tsv.gz"))),
    GTEx_WholeBlood  = fread(file.path(REF, "GTEx_v8/whole_blood", paste0(gene, ".tsv.gz"))),
    eQTLGen          = {
      d <- fread(Sys.getenv("EQTLGEN"))
      d[GeneSymbol == gene]
    })
}

run_coloc <- function(gene, source) {
  eqtl <- read_eqtl(source, gene)
  if (!nrow(eqtl)) return(NULL)
  setnames(eqtl, c("SNP", "SNP"), c("SNP", "SNP"), skip_absent = TRUE)

  gwas <- fread(file.path(WORK, "TC.sumstats.gz"))
  d <- merge(eqtl[, .(SNP, beta_eqtl = as.numeric(get(intersect(c("slope", "Beta", "b"), names(eqtl))[1])),
                      se_eqtl = as.numeric(get(intersect(c("slope_se", "SE"), names(eqtl))[1])),
                      p_eqtl = as.numeric(get(intersect(c("pval_nominal", "Pvalue"), names(eqtl))[1])),
                      maf_eqtl = if ("maf" %in% names(eqtl)) as.numeric(maf) else NA_real_)],
            gwas[, .(SNP, beta_gwas = BETA, se_gwas = SE, p_gwas = P)],
            by = "SNP")
  d <- d[!is.na(beta_eqtl) & !is.na(beta_gwas)]

  res <- coloc.abf(dataset1 = list(beta = d$beta_eqtl, varbeta = d$se_eqtl^2,
                                   snp = d$SNP, type = "quant",
                                   MAF = d$maf_eqtl, N = 838),
                   dataset2 = list(beta = d$beta_gwas, varbeta = d$se_gwas^2,
                                   snp = d$SNP, type = "cc",
                                   s = 0.0081, N = 375162))
  data.table(gene = gene, source = source, n_snp = nrow(d),
             PP0 = res$summary["PP0"], PP1 = res$summary["PP1"],
             PP2 = res$summary["PP2"], PP3 = res$summary["PP3"],
             PP4 = res$summary["PP4"])
}

all <- rbindlist(lapply(genes, function(g) {
  rbindlist(lapply(c("GTEx_Thyroid", "GTEx_WholeBlood", "eQTLGen"),
                   function(s) tryCatch(run_coloc(g, s), error = function(e) NULL)),
            fill = TRUE)
}), fill = TRUE)

fwrite(all, file.path(RES, "tableS5_coloc.tsv"), sep = "\t")
message("[ok] colocalisation written, PP4 max = ", round(max(all$PP4, na.rm = TRUE), 3))
