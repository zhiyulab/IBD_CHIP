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
cd_clumped <- fread("Derived_data/MR_SS/crohns_disease_ss_mvp_clumped.tsv", data.table = F)
uc_clumped <- fread("Derived_data/MR_SS/ulcerative_colitis_ss_mvp_clumped.tsv", data.table = F)

# reading all the CHIP gwas data because it's small
chip <- data.frame(fread("Derived_data/MR_SS/CHIP_2022ss_short.tsv.gz"))
tet2 <- data.frame(fread("Derived_data/MR_SS/TET2_2022ss_short.tsv.gz"))
dnmt3a <- data.frame(fread("Derived_data/MR_SS/DNMT3A_2022ss_short.tsv.gz"))
asxl1 <- data.frame(fread("Derived_data/MR_SS/ASXL1_2022ss_short.tsv.gz"))



##### 03 - analysis #####
results_full <- data.frame()
exposures <- c("uc", "cd")
chips <- c("CHIP", "DNMT3A", "TET2", "ASXL1")


for (i in 1:length(exposures)){
    
    ## log message
    print(paste0("Processing Exposures: ", exposures[i]))
    ## get chip GWAS
    exposures_ss <- get(paste0(exposures[i],"_clumped"))
    
    for (j in 1:length(chips)){
        outcomes_ss <- get(tolower(chips[j]))
        
        ## what snps are in the outcomes?
        outcomes_overlap <- outcomes_ss[outcomes_ss$SNP %in% exposures_ss$SNP,]
        exposures_overlap <- exposures_ss[exposures_ss$SNP %in% outcomes_overlap$SNP,]
        
        ## format exposure and outcome data
        outcomes_overlap <- format_data(outcomes_overlap, type="outcome", 
                                        snp_col="SNP", beta_col="beta", se_col="sebeta", eaf_col="af_alt",
                                        effect_allele_col="alt", other_allele_col="ref", pval_col="pval", 
                                        chr_col="chr", pos_col="bp")
        
        exposures_overlap <- format_data(exposures_overlap, type="exposure", 
                                         snp_col="SNP", beta_col="beta", se_col="se", eaf_col="effect_allele_frequency",
                                         effect_allele_col="effect_allele", other_allele_col="other_allele", pval_col="p_value",
                                         log_pval = F, chr_col="chr", pos_col="bp38")
        
        ## harmonizing data
        dat <- harmonise_data(exposure_dat=exposures_overlap, outcome_dat=outcomes_overlap, action = 2)     
        dat <- dat[dat$mr_keep,]
        
        ## running MR
        output_mr_ivw <- mr(dat, method_list=c("mr_ivw", "mr_egger_regression"))
        results_1 <- data.frame(exposures=exposures[i], outcomes=chips[j], nsnp=output_mr_ivw$nsnp, 
                                method=c("IVW", "Egger"), b=output_mr_ivw$b, 
                                se=output_mr_ivw$se, pval=output_mr_ivw$pval)
        # egger
        output_mr_egger <- mr_egger_regression(b_exp=dat$beta.exposure, b_out=dat$beta.outcome, se_exp=dat$se.exposure, se_out=dat$se.outcome)
        results_2 <- data.frame(exposures=exposures[i], outcomes=chips[j], nsnp=output_mr_ivw$nsnp[1], 
                                method=c("Egger_int"), b=output_mr_egger$b_i, 
                                se=output_mr_egger$se_i, pval=output_mr_egger$pval_i)
        # mr raps
        output_mr_raps <- mr.raps(b_exp=dat$beta.exposure, b_out=dat$beta.outcome, 
                                  se_exp=dat$se.exposure, se_out=dat$se.outcome)
        results_3 <- data.frame(exposures=exposures[i], outcomes=chips[j], nsnp=output_mr_ivw$nsnp[1], 
                                method="MR-RAPS", b=output_mr_raps$beta.hat, 
                                se=output_mr_raps$beta.se, pval=2 * pnorm(-abs(output_mr_raps$beta.hat / output_mr_raps$beta.se)))
        # appending results
        results <- rbind(results_1, results_2, results_3)
        results_full <- rbind(results_full, results)
    }
}


write.table(results_full, "Results/mr/uc_cd_to_chip_results.tsv", sep = "\t", row.names = F, quote = F)









