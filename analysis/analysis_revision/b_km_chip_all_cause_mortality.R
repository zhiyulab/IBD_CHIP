##### 01 - library ####
library(dplyr)
library(data.table)
library(survival)
library(ggplot2)
library(ggsurvfit)


gc()
rm(list = ls())

setwd("...")


##### 02 - files #####
all_cause_mortality <- fread(".../UKB_All_cause_mortality.tsv", data.table = F) %>%
    dplyr::select(id, contains("all_cause_mortality"))
exposures_df <- fread("Derived_data/exposures_chip.tsv", data.table = F) %>%
    dplyr::select(id, CHIP_5, CHIP_10_5, CHIP_3, CHIP_10_3)

exposures_df <- exposures_df %>%
    mutate(CHIP_5 = factor(CHIP_5, levels = c(0, 1), labels=c("No", "Yes")),
           CHIP_10_5 = factor(CHIP_10_5, levels = c(0, 1), labels=c("No", "Yes")),
           CHIP_3 = factor(CHIP_3, levels = c(0, 1), labels=c("No", "Yes")),
           CHIP_10_3 = factor(CHIP_10_3, levels = c(0, 1), labels=c("No", "Yes"))
    )


# filtering criteria
relate_remove <- fread(".../listofremovefor450K.txt")$IID
id_450k <- fread(".../ukb450k.eid.list") %>%
    rename(id = V1)
no_consent <- data.frame(fread(".../w7089_20241217.csv")) %>%
    rename(id = V1)


# merging to get the master data frame
master_df <- full_join(all_cause_mortality, exposures_df, by = "id") %>%
    filter(id %in% id_450k$id) %>%
    filter(!id %in% no_consent$id) %>%
    filter(!id %in% relate_remove)



##### 03 - plotting KM curve #####
# CHIP with VAF >2%
survfit2(Surv(time = followup_All_cause_mortality, event = incident_disease_All_cause_mortality) ~ CHIP_5, data = master_df) %>%
    ggsurvfit() +
    labs(x = "\n Follow-up time (Years) ", 
         y = "Survival Probabilities \n",
         color = "CHIP Carrier") + 
    add_confidence_interval() +
    add_censor_mark() +
    guides(fill = "none") +
    add_risktable() +
    theme(plot.title = element_text(hjust = 0.5), 
          axis.title.x = element_text(face="bold", size = 12),
          axis.title.y = element_text(face="bold", size = 12),
          legend.title = element_text(face="bold", size = 10))


ggsave("Results/CHIP_5_KM.png", dpi = 300, width = 9, height = 6, bg = "white")


# large CHIP
survfit2(Surv(time = followup_All_cause_mortality, event = incident_disease_All_cause_mortality) ~ CHIP_10_5, data = master_df) %>%
    ggsurvfit() +
    labs(x = "\n Follow-up time (Years) ", 
         y = "Survival Probabilities \n", 
         color = "CHIP Carrier") + 
    add_confidence_interval() +
    add_censor_mark() +
    guides(fill = "none") +
    add_risktable() +
    theme(plot.title = element_text(hjust = 0.5), 
          axis.title.x = element_text(face="bold", size = 12),
          axis.title.y = element_text(face="bold", size = 12),
          legend.title = element_text(face="bold", size = 10))

ggsave("Results/CHIP_10_5_KM.png", dpi = 300, width = 9, height = 6, bg = "white")






