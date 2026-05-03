library(QTLMR)
library(TwoSampleMR)




msaoutcome = read_outcome_data(
  "/home/stardust/Documents/msa_gwas_formatfile/msa24_TwosampleMR.txt",
  sep = "\t",
  snp_col = "SNP",
  beta_col = "beta.exposure",
  se_col = "se.exposure",
  effect_allele_col = "effect_allele.exposure",
  other_allele_col = "other_allele.exposure",
  eaf_col = "eaf.exposure",
  pval_col = "pval.exposure",
  samplesize_col = "samplesize.exposure",
  min_pval = 1e-200,
  chr_col = "chr.exposure",
  pos_col = "pos.exposure",
  log_pval = FALSE
)

exposure_dat = read_exposure_data(
    filename = "/home/stardust/Documents/opengwas_format/ebi-a-GCST90018973_TwosampleMR.txt",
    sep = "\t",
    snp_col = "SNP",
    beta_col = "beta.exposure",
    se_col = "se.exposure",
    effect_allele_col = "effect_allele.exposure",
    other_allele_col = "other_allele.exposure",
    eaf_col = "eaf.exposure",
    pval_col = "pval.exposure",
    samplesize_col = "samplesize.exposure",
    min_pval = 1e-200,
    chr_col = "chr.exposure",
    pos_col = "pos.exposure",
    log_pval = FALSE
)

exposure_dat_filter = subset(exposure_dat, pval.exposure < 5e-6)
N = exposure_dat_filter[1,"samplesize.exposure"]
exposure_dat_filter=transform(exposure_dat_filter,R2=2*((beta.exposure)^2)*eaf.exposure*(1-eaf.exposure))
exposure_dat_filter=transform(exposure_dat_filter,F=(N-2)*R2/(1-R2))
#filter exposure_dat by F > 10:
exposure_dat_filter = subset(exposure_dat_filter, F > 10)

colnames(exposure_dat_filter)[colnames(exposure_dat_filter) == "SNP"] <- "rsid"
colnames(exposure_dat_filter)[colnames(exposure_dat_filter) == "pval.exposure"] <- "pval"
colnames(exposure_dat_filter)[colnames(exposure_dat_filter) == "id.exposure"] <- "trait_id"

exposure_clump <- ieugwasr::ld_clump_local(dat = exposure_dat_filter, clump_r2 = 0.001, clump_kb = 10000, clump_p = 1, plink_bin = "/home/stardust/miniconda3/envs/r45/bin/plink", bfile = "/mnt/nas_ssd/1kgv3/EUR")

colnames(exposure_clump)[colnames(exposure_clump) == "rsid"] <- "SNP"
colnames(exposure_clump)[colnames(exposure_clump) == "pval"] <- "pval.exposure"
colnames(exposure_clump)[colnames(exposure_clump) == "trait_id"] <- "id.exposure"

dat <- harmonise_data(exposure_dat = exposure_clump, outcome_dat = msaoutcome)
res <- mr(dat)

wd = "/home/stardust/Documents/opengwas_result"
filename = "ebi-a-GCST90018973"
setwd(wd)
write.table(res, file = paste0(wd, "/", filename, "_MR_result.tsv"), sep = "\t", row.names = F)
het <- mr_heterogeneity(dat)
#export het to tsv in working directory:
write.table(het, file = paste0(wd, "/", filename, "_MR_heterogeneity.tsv"), sep = "\t", row.names = F)
  
ple <- mr_pleiotropy_test(dat)
#export ple to tsv in working directory:
write.table(ple, file = paste0(wd, "/", filename, "_MR_pleiotropy.tsv"), sep = "\t", row.names = F)
  
#p1 = mr_scatter_plot(res,dat)
png(file = "scatter_plot.png", width = 800, height = 800)
p1 = mr_scatter_plot(res,dat)
print(p1)
dev.off()
  
result_single <- mr_singlesnp(dat)
#p2 = mr_forest_plot(result_single)
png(file = "forest_plot.png", width = 800, height = 800)
p2 = mr_forest_plot(result_single)
print(p2)
dev.off()
  
result_loo <- mr_leaveoneout(dat)
#p3 = mr_leaveoneout_plot(result_loo)
png(file = "leaveoneout_plot.png", width = 800, height = 800)
p3 = mr_leaveoneout_plot(result_loo)
print(p3)
dev.off()
  
#p4=mr_funnel_plot(result_single)
png(file = "funnel_plot.png", width = 800, height = 800)
p4 = mr_funnel_plot(result_single)
print(p4)
dev.off()
  
Visualizing_MR_forest(res,save_plot = TRUE,plot_pdf = "forest_plot")