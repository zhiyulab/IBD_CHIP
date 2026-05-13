# setting working directory to personal folder under medpop
setwd("...")


################## Loading Libraries #####################
# cleaning spaces
gc()
rm(list=ls())

# loading packages
library(dplyr)
library(tidyverse)
library(data.table)


################## MASTER PHENO #####################
pheno = fread("...", data.table = F)
pheno$IDs_toRemove_SampleQCv3 = ifelse((!(pheno$Submitted_Gender == pheno$Inferred_Gender) |  pheno$Non_Consented== 1),1,0)
pheno = pheno[which(pheno$IDs_toRemove_SampleQCv3==0),]


############# grabbing information from the master file #########
cov_short <- pheno %>%
    dplyr::select(id, enroll_age.y, Sex, Prev_AnyHemeCa, paste0("PC", seq(1, 10)), 
                  BMI, in_white_British_ancestry_subset, ever_smoked, SmokingStatusv2)

cov_short <- cov_short %>%
    mutate(age_grp = case_when(
        is.na(enroll_age.y) ~ NA,  # Keeping NA
        enroll_age.y > 60 ~ ">60",
        enroll_age.y < 45 ~ "<45",
        enroll_age.y >= 45 & enroll_age.y <= 60  ~ "45-60",
        TRUE ~ NA),
    age_grp = factor(age_grp, levels = c("<45","45-60",">60")))

write.table(cov_short, "Derived_data/covariates.tsv", sep = "\t", row.names = F, quote = F)





