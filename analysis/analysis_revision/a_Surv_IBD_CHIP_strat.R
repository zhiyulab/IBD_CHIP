##### 01 - library #####
library(dplyr)
library(data.table)
library(survival)

gc()
rm(list = ls())



setwd("...")


##### 02 - files #####
# filtering criteria
relate_remove <- fread(".../listofremovefor450K.txt")$IID
id_450k <- fread(".../ukb450k.eid.list") %>%
    rename(id = V1)
no_consent <- data.frame(fread(".../w7089_20241217.csv")) %>%
    rename(id = V1)

# analysis related files
outcomes_df <- fread("Derived_data/derived_pheno_new.csv", data.table = F)
exposures_df <- fread("Derived_data/exposures_chip.tsv", data.table = F) %>%
    select(-contains("_3"))
covs_df <- fread("Derived_data/covariates.tsv", data.table = F) %>%
    select(-ever_smoked, -SmokingStatusv2)

smoking_status_new <- fread("Derived_data/basket_pulled_smokingstatus.tsv", data.table = F)
colnames(smoking_status_new) <- c("id", "ever_smoked_basket","smoking_status_basket")
smoking_status_new <- smoking_status_new %>%
    mutate(
        SmokingStatusv2 = case_when(
            smoking_status_basket == 0 ~ "Never",
            smoking_status_basket == 1 ~ "Previous",
            smoking_status_basket == 2 ~ "Current",
            smoking_status_basket == -3 ~ "No Answer",
            TRUE ~ NA),
        ever_smoked = case_when(
            ever_smoked_basket == 1 ~ "Yes",
            ever_smoked_basket == 0 ~ "No",
            TRUE ~ NA
        )
    ) %>%
    select(id, SmokingStatusv2)


# creating master_df for analysis
master_df <- full_join(outcomes_df, exposures_df, by = "id") %>%
    full_join(covs_df, by = "id") %>%
    full_join(smoking_status_new, by = "id") %>%
    filter(id %in% id_450k$id) %>%
    filter(!id %in% no_consent$id) %>%
    filter(!id %in% relate_remove)

master_df$SmokingStatusv2 <- factor(master_df$SmokingStatusv2, levels = c("Never", "No Answer", "Previous", "Current"))


# variables ---------------------------------------------------------------
# extract column names other than id first
outcome_suffixes <- setdiff(colnames(outcomes_df), "id")
# extract disease names, remove all cause mortality because that is for KM curve
outcome_vars <- setdiff(unique(gsub("^(incident_disease_|has_disease_|followup_|prevalent_disease_)", "", 
                                    outcome_suffixes)), "all_cause_mortality")
exposure_vars <- setdiff(colnames(exposures_df), "id")
# covariates will change depends on the stratification
covariates_sex <- paste0("+",paste(setdiff(colnames(covs_df), c("id", "Sex", "age_grp", "Prev_AnyHemeCa")), collapse = "+"), "+SmokingStatusv2")
n_covariates_sex <- length(setdiff(colnames(covs_df), c("id", "Sex", "age_grp", "Prev_AnyHemeCa"))) + 1

covariates_age <- paste0("+",paste(setdiff(colnames(covs_df), c("id", "age_grp", "Prev_AnyHemeCa")), collapse = "+"), "+SmokingStatusv2")
n_covariates_age <- length(setdiff(colnames(covs_df), c("id", "age_grp", "Prev_AnyHemeCa"))) + 1





##### 03 - analyses #####

# stratify by sex ---------------------------------------------------------
results <- data.frame()
for (i in 1:length(outcome_vars)) {
    for (j in 1:length(exposure_vars)) {
        # each iteration print the current CHIP and phenotype
        print(paste0("Processing chip: ", exposure_vars[j], ", phenotype: ", outcome_vars[i]))
        
        
        # temp data, filtered based on previous incidence and hema cancer
        temp <- master_df[which(master_df[[paste0("prevalent_disease_", outcome_vars[i])]] == 0 & master_df$Prev_AnyHemeCa == 0), ]
        
        # formula for strat, and interaction term
        fmla <- as.formula(paste("Surv(followup_", outcome_vars[i], ", incident_disease_", outcome_vars[i], ") ~ ", 
                                 exposure_vars[j], covariates_sex, sep = ""))
        
        
        # fitting model
        f1 <- coxph(fmla, data = temp[temp$Sex == "Male", ])
        f2 <- coxph(fmla, data = temp[temp$Sex == "Female", ])
        
        # append for strata 1
        result_male <- data.frame(
            phenotype = outcome_vars[i],
            chip = exposure_vars[j],
            model_type = "Male",
            n = summary(f1)$n,
            hr = summary(f1)$coefficient[1, 2],
            se = summary(f1)$coefficient[1, 3],
            # z = summary(f1)$coefficient[1, 4],
            pval = summary(f1)$coefficient[1, 5],
            lci = exp(confint(f1)[1, 1]),
            uci = exp(confint(f1)[1, 2])
        )
        
        # strata 2
        result_female <- data.frame(
            phenotype = outcome_vars[i],
            chip = exposure_vars[j],
            model_type = "Female",
            n = summary(f2)$n,
            hr = summary(f2)$coefficient[1, 2],
            se = summary(f2)$coefficient[1, 3],
            # z = summary(f2)$coefficient[1, 4],
            pval = summary(f2)$coefficient[1, 5],
            lci = exp(confint(f2)[1, 1]),
            uci = exp(confint(f2)[1, 2])
        )
        
        # append the mini table to master in each j iteration
        results <- rbind(results, result_female, result_male)
    }
}


write.table(results, "Results/results_current_previous_never_smoker/HR_IBD_CHIP_stratsex_smokingstatus.tsv", sep = "\t", row.names = F, quote = F)




# stratify by age ---------------------------------------------------------
results <- data.frame()
# looping
for (i in 1:length(outcome_vars)) {
    for (j in 1:length(exposure_vars)) {
        # each iteration print the current CHIP and phenotype
        print(paste0("Processing chip: ", exposure_vars[j], ", phenotype: ", outcome_vars[i]))
        
        # temp data, filtered based on previous incidence and hema cancer
        temp <- master_df[which(master_df[[paste0("prevalent_disease_", outcome_vars[i])]] == 0 & master_df$Prev_AnyHemeCa == 0), ]
        
        # formula for strat, and interaction term
        fmla <- as.formula(paste("Surv(followup_", outcome_vars[i], ", incident_disease_", outcome_vars[i], ") ~ ", exposure_vars[j], 
                                 covariates_age, sep = ""))
        
        # fitting model
        f1 <- coxph(fmla, data = temp[temp$age_grp == "<45", ])
        f2 <- coxph(fmla, data = temp[temp$age_grp == "45-60", ])
        f3 <- coxph(fmla, data = temp[temp$age_grp == ">60", ])
        
        # append for strata 1
        result_45 <- data.frame(
            phenotype = outcome_vars[i],
            chip = exposure_vars[j],
            model_type = "<45",
            n = summary(f1)$n,
            hr = summary(f1)$coefficient[1, 2],
            se = summary(f1)$coefficient[1, 3],
            
            pval = summary(f1)$coefficient[1, 5],
            lci = exp(confint(f1)[1, 1]),
            uci = exp(confint(f1)[1, 2])
        )
        
        # strata 2
        result_4560 <- data.frame(
            phenotype = outcome_vars[i],
            chip = exposure_vars[j],
            model_type = "45-60",
            n = summary(f2)$n,
            hr = summary(f2)$coefficient[1, 2],
            se = summary(f2)$coefficient[1, 3],
            
            pval = summary(f2)$coefficient[1, 5],
            lci = exp(confint(f2)[1, 1]),
            uci = exp(confint(f2)[1, 2])
        )
        
        # strata 3
        result_60 <- data.frame(
            phenotype = outcome_vars[i],
            chip = exposure_vars[j],
            model_type = ">60",
            n = summary(f3)$n,
            hr = summary(f3)$coefficient[1, 2],
            se = summary(f3)$coefficient[1, 3],
            
            pval = summary(f3)$coefficient[1, 5],
            lci = exp(confint(f3)[1, 1]),
            uci = exp(confint(f3)[1, 2])
        )
        
        # append the mini table to master in each j iteration
        results <- rbind(results, result_45, result_4560, result_60)
    }
}

write.table(results, "Results/results_current_previous_never_smoker/HR_IBD_CHIP_stratage_smokingstatus.tsv", sep = "\t", row.names = F, quote = F)




# not stratify by age ---------------------------------------------------------
results <- data.frame()
# looping
for (i in 1:length(outcome_vars)) {
    for (j in 1:length(exposure_vars)) {
        # each iteration print the current CHIP and phenotype
        print(paste0("Processing chip: ", exposure_vars[j], ", phenotype: ", outcome_vars[i]))
        
        # temp data, filtered based on previous incidence and hema cancer
        temp <- master_df[which(master_df[[paste0("prevalent_disease_", outcome_vars[i])]] == 0 & master_df$Prev_AnyHemeCa == 0), ]
        
        # formula for strat, and interaction term
        fmla <- as.formula(paste("Surv(followup_", outcome_vars[i], ", incident_disease_", outcome_vars[i], ") ~ ", exposure_vars[j], 
                                 covariates_age, sep = ""))
        
        # fitting model
        f1 <- coxph(fmla, data = temp)
        
        # append for strata 1
        result <- data.frame(
            phenotype = outcome_vars[i],
            chip = exposure_vars[j],
            n = summary(f1)$n,
            hr = summary(f1)$coefficient[1, 2],
            se = summary(f1)$coefficient[1, 3],
            
            pval = summary(f1)$coefficient[1, 5],
            lci = exp(confint(f1)[1, 1]),
            uci = exp(confint(f1)[1, 2])
        )
        
        # append the mini table to master in each j iteration
        results <- rbind(results, result)
    }
}


write.table(results, "Results/results_current_previous_never_smoker/HR_IBD_CHIP.tsv", sep = "\t", row.names = F, quote = F)




