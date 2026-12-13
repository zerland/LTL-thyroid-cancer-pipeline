# Reference data layout

The scripts expect this directory tree (nothing here is committed):

```
reference/
├── eur_w_ld_chr/                 # 1.l2.ldscore.gz … 22.l2.ldscore.gz
├── w_hm3.snplist
├── 1000G_EUR_Phase3_plink/
│   ├── 1000G.EUR.QC.{bed,bim,fam}   per chromosome (1..22)
│   ├── 1000G.EUR.QC.@.run4.ld
│   └── 1000G.EUR.QC.prune_maf0p05_rand2M_r2p8.rep{1..20}.snps
├── mixer/
│   └── v1.3/mixer.sif             # precimed/mixer v1.3
├── GTEx_v8/
│   ├── thyroid/                   # FUSION weights + eQTL files per gene
│   └── whole_blood/
├── eQTLGen/
│   └── cis-eQTLs_full_20180905.txt.gz
└── msigdb/
    └── h.all.v7.5.1.symbols.gmt
```

## Where to get them

| item | source |
|---|---|
| `eur_w_ld_chr`, `w_hm3.snplist` | https://alkesgroup.broadinstitute.org/LDSCORE/ (`eur_w_ld_chr.tar.bz2`) |
| 1000G phase 3 PLINK panel + MiXeR SNP subsets | https://github.com/precimed/mixer (`precimed/mixer` reference bundle) |
| `mixer.sif` | `singularity build mixer.sif docker://precimed/mixer:v1.3` |
| GTEx v8 FUSION weights | https://gusevlab.org/projects/fusion/ |
| eQTLGen | https://www.eqtlgen.org/ |
| MSigDB hallmark | https://www.gsea-msigdb.org/ |

## Notes

* The MiXeR SNP subsets are specific to the `prune_maf0p05_rand2M_r2p8`
  reference and to the 9.99 M variant set; using a different reference panel
  changes the fitted polygenicity.
* If only a subset of chromosomes is available, set `--chr2use` accordingly and
  expect the absolute variant counts to change while Dice and rG stay close.
