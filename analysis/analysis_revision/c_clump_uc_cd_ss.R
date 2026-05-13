######## 01 - libraries ########
library(R.utils)
library(data.table)
library(stringr)
library(dplyr)
library(ieugwasr)

gc()
rm(list = ls())


setwd("...")


##### 02 - files #####
cd_raw <- fread("Derived_data/MR_SS/crohns_disease_ss_mvp_raw.tsv.gz", data.table = F)
cd_raw_short <- cd_raw %>%
    mutate(beta = log(odds_ratio), se = (beta - log(ci_lower))/(qnorm(1-0.05/2))) %>%
    rename(chr = chromosome, bp38 = base_pair_location, SNP = rsid) %>%
    select(SNP, chr, bp38, se, SNP, beta, effect_allele, effect_allele_frequency, other_allele, p_value)

clump <- ld_clump(dplyr::tibble(rsid=cd_raw_short$SNP, pval=cd_raw_short$p_value), 
                  plink_bin = ".../plink",
                  clump_kb=1000, clump_r2 = 0.01, clump_p = 5e-6,
                  bfile = ".../g1000_eur")

cd_clumped <- cd_raw_short[cd_raw_short$SNP %in% clump$rsid,]

write.table(cd_raw_short, gzfile("Derived_data/MR_SS/crohns_disease_ss_mvp_short.tsv.gz"), sep = "\t", row.names = F, quote = F)
write.table(cd_clumped, "Derived_data/MR_SS/crohns_disease_ss_mvp_clumped.tsv", sep = "\t", row.names = F, quote = F)





# now clump UC data
uc_raw <- fread("Derived_data/MR_SS/ulcerative_colitis_ss_mvp_raw.tsv.gz", data.table = F)

uc_raw_short <- uc_raw %>%
    mutate(beta = log(odds_ratio), se = (beta - log(ci_lower))/(qnorm(1-0.05/2))) %>%
    rename(chr = chromosome, bp38 = base_pair_location, SNP = rsid) %>%
    select(SNP, chr, bp38, se, SNP, beta, effect_allele, effect_allele_frequency, other_allele, p_value)

clump <- ld_clump(dplyr::tibble(rsid=uc_raw_short$SNP, pval=uc_raw_short$p_value), 
                  plink_bin = ".../plink",
                  clump_kb=1000, clump_r2 = 0.01, clump_p = 5e-6,
                  bfile = ".../g1000_eur")

uc_clumped <- uc_raw_short[uc_raw_short$SNP %in% clump$rsid,]

write.table(uc_raw_short, gzfile("Derived_data/MR_SS/ulcerative_colitis_ss_mvp_short.tsv.gz"), sep = "\t", row.names = F, quote = F)
write.table(uc_clumped, "Derived_data/MR_SS/ulcerative_colitis_ss_mvp_clumped.tsv", sep = "\t", row.names = F, quote = F)

