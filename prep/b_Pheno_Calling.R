# try a different pheno file
gc()
rm(list = ls())
# loading packages
library(dplyr)
library(tidyverse)
library(data.table)

setwd("...")


# new pheno data? ----------------------------------------------------------


############ read in & process the data ############
pheno <- fread("...", data.table = F)


pheno_short <- pheno %>%
    dplyr::select(id, contains("ulcerative"), contains("crohn"), contains("inflammatory_bowel"),
                  contains("mortality")) %>%
    dplyr::select(-c(contains("_CAD_")))

pheno_short <- pheno_short %>%
    rename(has_disease_Crohns_disease = has_disease_Crohns_disease_updated,
           followup_Crohns_disease = followup_Crohns_disease_updated,
           prevalent_disease_Crohns_disease = prevalent_disease_Crohns_disease_updated,
           incident_disease_Crohns_disease = incident_disease_Crohns_disease_updated)

# there are 13 columns (4*3 + 1 = 13)

################# applying deriving IBD logic #################
# first determine prevalent_disease_IBD
pheno_short <- pheno_short %>%
    mutate(
        # prevalent_disease_IBD and incident_disease_IBD logic
        prevalent_disease_IBD = case_when(
            prevalent_disease_Crohns_disease == 1 | prevalent_disease_Ulcerative_colitis == 1 ~ 1,
            prevalent_disease_Crohns_disease == 0 | prevalent_disease_Ulcerative_colitis == 0 ~ 0,
            TRUE ~ -9999
        )
    )



table(pheno_short$prevalent_disease_IBD) 



#### extract the disagreement rows
table(pheno_check$prevalent_disease_Crohns_disease) # all 0
table(pheno_check$prevalent_disease_Ulcerative_colitis) # all 0
table(pheno_check$prevalent_disease_IBD) # all 0


# checking when both incidence are 0
pheno_check2 <- pheno_short[pheno_short$incident_disease_Ulcerative_colitis == 0 & pheno_short$incident_disease_Crohns_disease == 0,]
identical(pheno_check2$followup_Crohns_disease, pheno_check2$followup_Ulcerative_colitis)

### second layer of logic
pheno_short <- pheno_short %>%
    mutate(
        incident_disease_IBD = case_when(
            prevalent_disease_IBD == 1 ~ 9999,  # Set to NA if previous IBD exists
            prevalent_disease_IBD == 0 & incident_disease_Ulcerative_colitis == 1 & incident_disease_Crohns_disease == 1 ~ 1,
            prevalent_disease_IBD == 0 & incident_disease_Ulcerative_colitis == 1 & incident_disease_Crohns_disease  == 0 ~ 1,
            prevalent_disease_IBD == 0 & incident_disease_Ulcerative_colitis == 0 & incident_disease_Crohns_disease  == 1 ~ 1,
            prevalent_disease_IBD == 0 & incident_disease_Ulcerative_colitis == 0 & incident_disease_Crohns_disease  == 0 ~ 0,
            TRUE ~ -9999
        ),
        followup_IBD = case_when(
            prevalent_disease_IBD == 1 ~ 9999,  # Set to NA if previous IBD exists
            prevalent_disease_IBD == 0 & incident_disease_Ulcerative_colitis == 1 & incident_disease_Crohns_disease  == 1 ~ pmin(followup_Crohns_disease, followup_Ulcerative_colitis),
            prevalent_disease_IBD == 0 & incident_disease_Ulcerative_colitis == 1 & incident_disease_Crohns_disease  == 0 ~ followup_Ulcerative_colitis,
            prevalent_disease_IBD == 0 & incident_disease_Ulcerative_colitis == 0 & incident_disease_Crohns_disease  == 1 ~ followup_Crohns_disease,
            prevalent_disease_IBD == 0 & incident_disease_Ulcerative_colitis == 0 & incident_disease_Crohns_disease  == 0 ~ pmin(followup_Crohns_disease, followup_Ulcerative_colitis), # or UC, both are the same I checked
            TRUE ~ -9999
        )
    )


# converting the -9999 because of prevalent_disease_IBD in pheno_short to actual NA
pheno_short$incident_disease_IBD <- ifelse(pheno_short$incident_disease_IBD == 9999, 
                                           NA, pheno_short$incident_disease_IBD)
# converting the 9999 followup times to NA as well
# followup time
pheno_short$followup_IBD <- ifelse(pheno_short$followup_IBD == 9999, 
                                   NA, pheno_short$followup_IBD)
summary(pheno_short$followup_IBD) # 5442 NA's as well


# saving to csv for future use:
write.csv(pheno_short, "Derived_data/derived_pheno_new.csv", row.names = FALSE)
