##### 01 - libraries #####
library(R.utils)
library(TwoSampleMR)
library(tidyr)
library(dplyr)
library(data.table)
library(stringr)
library(ieugwasr)
library(MendelianRandomization)
library(mr.raps)


gc()
rm(list = ls())


setwd("...")

##### 02 - files #####
# CHIP GWAS is in build 37, but CD and UC summary statistics are in 38
chips <- c("CHIP", "DNMT3A", "TET2", "ASXL1")

cd_gwas <- fread("Derived_data/MR_SS/crohns_disease_ss_mvp_short.tsv.gz", data.table = F)
uc_gwas <- fread("Derived_data/MR_SS/ulcerative_colitis_ss_mvp_short.tsv.gz", data.table = F)

chip <- data.frame(fread(".../CHIP_2022ss_clumped.tsv"))
tet2 <- data.frame(fread(".../TET2_2022ss_clumped.tsv"))
dnmt3a <- data.frame(fread(".../DNMT3A_2022ss_clumped.tsv"))
asxl1 <- data.frame(fread(".../ASXL1_2022ss_clumped.tsv"))


##### 03 - looping #####
results <- data.frame()
results_full <- data.frame()
for (i in 1:length(chips)){

    ## log message
    print(paste0("Processing CHIP: ", chips[i]))
    ## get chip GWAS
    chip_ss <- get(tolower(chips[i]))
    
    ### loop through both summary stat
    for (j in c("uc", "cd")){
    
    outcome_ss <- get(paste0(j,"_gwas"))

    exposure_overlap <- chip_ss[chip_ss$SNP %in% outcome_ss$SNP,]
    outcome_overlap <- outcome_ss[outcome_ss$SNP %in% chip_ss$SNP,]
    
    ## format exposure and outcome data
    exposure_overlap <- format_data(exposure_overlap, type="exposure", 
                                   snp_col="SNP", beta_col="beta", se_col="sebeta", eaf_col="af_alt",
                                   effect_allele_col="alt", other_allele_col="ref", pval_col="pval", 
                                   chr_col="chr", pos_col="bp")
    
    outcome_overlap <- format_data(outcome_overlap, type="outcome", 
                                   snp_col="SNP", beta_col="beta", se_col="se", eaf_col="effect_allele_frequency",
                                   effect_allele_col="effect_allele", other_allele_col="other_allele", pval_col="p_value", log_pval = F,
                                   chr_col="chr", pos_col="bp38")
    
    ## harmonizing data
    dat <- harmonise_data(exposure_dat=exposure_overlap, outcome_dat=outcome_overlap, action = 2)     
    dat <- dat[dat$mr_keep,]
    
    ## running MR
    output_mr_ivw <- mr(dat, method_list=c("mr_ivw", "mr_egger_regression"))
    results_1 <- data.frame(exposures=chips[i], outcomes=j, nsnp=output_mr_ivw$nsnp, 
                            method=c("IVW", "Egger"), b=output_mr_ivw$b, 
                            se=output_mr_ivw$se, pval=output_mr_ivw$pval)
    # egger
    output_mr_egger <- mr_egger_regression(b_exp=dat$beta.exposure, b_out=dat$beta.outcome, se_exp=dat$se.exposure, se_out=dat$se.outcome)
    results_2 <- data.frame(exposures=chips[i], outcomes=j, nsnp=output_mr_ivw$nsnp[1], 
                            method=c("Egger_int"), b=output_mr_egger$b_i, 
                            se=output_mr_egger$se_i, pval=output_mr_egger$pval_i)
    # mr raps
    output_mr_raps <- mr.raps(b_exp=dat$beta.exposure, b_out=dat$beta.outcome, 
                              se_exp=dat$se.exposure, se_out=dat$se.outcome)
    results_3 <- data.frame(exposures=chips[i], outcomes=j, nsnp=output_mr_ivw$nsnp[1], 
                            method="MR-RAPS", b=output_mr_raps$beta.hat, 
                            se=output_mr_raps$beta.se, pval=2 * pnorm(-abs(output_mr_raps$beta.hat / output_mr_raps$beta.se)))
    # appending results
    results <- rbind(results_1, results_2, results_3)
    results_full <- rbind(results_full, results)
    }
}



write.table(results_full, ".../chip_to_cd_uc_results.tsv", sep = "\t", row.names = F, quote = F)

