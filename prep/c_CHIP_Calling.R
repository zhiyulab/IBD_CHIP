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



################## CHIP Caitlyn #####################
chip_caitlyn=fread("...")

# chip 5
CHIP_5= unique(chip_caitlyn[chip_caitlyn$minAD>=5,]$Broad_ID)
DNMT3A_5 = unique(chip_caitlyn[chip_caitlyn$Gene.refGene == "DNMT3A"& chip_caitlyn$minAD>=5,]$Broad_ID)
non_DNMT3A_5 = unique(chip_caitlyn[chip_caitlyn$Gene.refGene != "DNMT3A"& chip_caitlyn$minAD>=5,]$Broad_ID)
TET2_5 = unique(chip_caitlyn[chip_caitlyn$Gene.refGene == "TET2" & chip_caitlyn$minAD>=5,]$Broad_ID)
ASXL1_5 = unique(chip_caitlyn[chip_caitlyn$Gene.refGene == "ASXL1"& chip_caitlyn$minAD>=5,]$Broad_ID)
JAK2_5 = unique(chip_caitlyn[chip_caitlyn$Gene.refGene == "JAK2"& chip_caitlyn$minAD>=5,]$Broad_ID)

# CHIP_10_5
CHIP_10_5= unique(chip_caitlyn[chip_caitlyn$ minAD>=5 &chip_caitlyn$AF>=0.1,]$Broad_ID)
DNMT3A_10_5 = unique(chip_caitlyn[chip_caitlyn$Gene.refGene == "DNMT3A"& chip_caitlyn$ minAD>=5 &chip_caitlyn$AF>=0.1,]$Broad_ID)
non_DNMT3A_10_5 = unique(chip_caitlyn[chip_caitlyn$Gene.refGene != "DNMT3A"& chip_caitlyn$ minAD>=5 &chip_caitlyn$AF>=0.1,]$Broad_ID)
TET2_10_5 = unique(chip_caitlyn[chip_caitlyn$Gene.refGene == "TET2" & chip_caitlyn$ minAD>=5 &chip_caitlyn$AF>=0.1,]$Broad_ID)
ASXL1_10_5 = unique(chip_caitlyn[chip_caitlyn$Gene.refGene == "ASXL1"& chip_caitlyn$ minAD>=5 &chip_caitlyn$AF>=0.1,]$Broad_ID)
JAK2_10_5 = unique(chip_caitlyn[chip_caitlyn$Gene.refGene == "JAK2"& chip_caitlyn$ minAD>=5 &chip_caitlyn$AF>=0.1,]$Broad_ID)


# chip 3
CHIP_3 = unique(chip_caitlyn[chip_caitlyn$minAD>=3,]$Broad_ID)
DNMT3A_3 = unique(chip_caitlyn[chip_caitlyn$Gene.refGene == "DNMT3A"& chip_caitlyn$minAD>=3,]$Broad_ID)
non_DNMT3A_3 = unique(chip_caitlyn[chip_caitlyn$Gene.refGene != "DNMT3A"& chip_caitlyn$minAD>=3,]$Broad_ID)
TET2_3 = unique(chip_caitlyn[chip_caitlyn$Gene.refGene == "TET2" & chip_caitlyn$minAD>=3,]$Broad_ID)
ASXL1_3 = unique(chip_caitlyn[chip_caitlyn$Gene.refGene == "ASXL1"& chip_caitlyn$minAD>=3,]$Broad_ID)
JAK2_3 = unique(chip_caitlyn[chip_caitlyn$Gene.refGene == "JAK2"& chip_caitlyn$minAD>=3,]$Broad_ID)

# CHIP_10_3
CHIP_10_3 = unique(chip_caitlyn[chip_caitlyn$ minAD>=3 &chip_caitlyn$AF>=0.1,]$Broad_ID)
DNMT3A_10_3 = unique(chip_caitlyn[chip_caitlyn$Gene.refGene == "DNMT3A"& chip_caitlyn$ minAD>=3 &chip_caitlyn$AF>=0.1,]$Broad_ID)
non_DNMT3A_10_3 = unique(chip_caitlyn[chip_caitlyn$Gene.refGene != "DNMT3A"& chip_caitlyn$ minAD>=3 &chip_caitlyn$AF>=0.1,]$Broad_ID)
TET2_10_3 = unique(chip_caitlyn[chip_caitlyn$Gene.refGene == "TET2" & chip_caitlyn$ minAD>=3 &chip_caitlyn$AF>=0.1,]$Broad_ID)
ASXL1_10_3 = unique(chip_caitlyn[chip_caitlyn$Gene.refGene == "ASXL1"& chip_caitlyn$ minAD>=3 &chip_caitlyn$AF>=0.1,]$Broad_ID)
JAK2_10_3 = unique(chip_caitlyn[chip_caitlyn$Gene.refGene == "JAK2"& chip_caitlyn$ minAD>=3 &chip_caitlyn$AF>=0.1,]$Broad_ID)


# reading in id list and adds onto the chip information
id_450k <- data.frame(fread(".../ukb450k.eid.list")) %>%
    rename(id = V1)

outcome_chip <- copy(id_450k)
# assigning chip information
chip_bases <- c("CHIP", "DNMT3A", "non_DNMT3A", "TET2", "ASXL1")
callings <- c("_5", "_10_5", "_3", "_10_3")

# loop through chip bases and suffixes
for (chip_base in chip_bases) {
    for (calling in callings) {
        chips <- paste0(chip_base, calling)  # Construct variable name dynamically
        outcome_chip[[chips]] <- ifelse(outcome_chip$id %in% get(chips), 1, 0)
    }
}




##### 03 - save as csv
write.table(outcome_chip, "Derived_data/exposures_chip.tsv", sep = "\t",quote = F, row.names = F)
