######## prep ########
library(R.utils)
library(data.table)
library(stringr)
library(tidyr)
library(dplyr)
library(ieugwasr)

gc()
rm(list = ls())


setwd("...")


######### CHIP ##########
chip <- data.frame(fread(".../lifted_hg37.eur_metaGWAS.CHIP.GWAMA.hg37_dbSNP.eaf001_min2Studies.tsv.gz")) %>%
    rename(SNP = MarkerID,
           beta = BETA,
           sebeta = SE,
           pval = P,
           ref = REF,
           alt = ATL,
           af_alt = EAF,
           marker = varID_hg38) %>%
    select(SNP, beta, sebeta, pval, ref, alt, af_alt, marker) %>%
    mutate(chr_bp = str_extract(marker, "(?<=chr)\\d+:\\d+"),
           chr = as.integer(str_remove(str_split_fixed(marker, ":", 4)[, 1], "chr")),
           bp  = as.integer(str_split_fixed(marker, ":", 4)[, 2]),
           marker = str_remove(marker, "^chr")
    ) 

chip_filtered <- chip %>%
    filter(pval < 5e-6)

clump <- ld_clump(dplyr::tibble(rsid=chip_filtered$SNP, pval=chip_filtered$pval), 
                  plink_bin = ".../plink",
                  clump_kb=1000, clump_r2 = 0.1,
                  bfile = ".../g1000_eur")
chip_clumped <- chip_filtered[chip_filtered$SNP %in% clump$rsid,]

write.table(chip, gzfile("Derived_data/MR_SS/CHIP_2022ss_short.tsv.gz"), row.names = F, quote = F, sep = "\t")
write.table(chip_clumped, "Derived_data/MR_SS/CHIP_2022ss_clumped.tsv", row.names = F, quote = F, sep = "\t")
rm(chip, chip_clumped)



############ TET2 ###########
tet2 <- data.frame(fread(".../lifted_hg37.eur_metaGWAS.TET2.GWAMA.hg37_dbSNP.eaf001_min2Studies.tsv.gz")) %>%
    rename(SNP = MarkerID,
           beta = BETA,
           sebeta = SE,
           pval = P,
           ref = REF,
           alt = ATL,
           af_alt = EAF,
           marker = varID_hg38) %>%
    select(SNP, beta, sebeta, pval, ref, alt, af_alt, marker) %>%
    # extract the chr string from the marker, make a chr_bp, then create 2 separate column for chr and bp
    mutate(chr_bp = str_extract(marker, "(?<=chr)\\d+:\\d+"),
           chr = as.integer(str_remove(str_split_fixed(marker, ":", 4)[, 1], "chr")),
           bp  = as.integer(str_split_fixed(marker, ":", 4)[, 2]),
           marker = str_remove(marker, "^chr")
    ) 

tet2_filtered <- tet2 %>%
    filter(pval < 5e-6)

clump <- ld_clump(dplyr::tibble(rsid=tet2_filtered$SNP, pval=tet2_filtered$pval),
                  plink_bin = ".../plink",
                  clump_kb=1000, clump_r2 = 0.1, clump_p = 5e-6,
                  bfile = ".../g1000_eur")
tet2_clumped <- tet2_filtered[tet2_filtered$SNP %in% clump$rsid,]

write.table(tet2, gzfile("Derived_data/MR_SS/TET2_2022ss_short.tsv.gz"), row.names = F, quote = F, sep = "\t")
write.table(tet2_clumped, "Derived_data/MR_SS/TET2_2022ss_clumped.tsv", row.names = F, quote = F, sep = "\t")
rm(tet2, tet2_clumped)






########### DNMT3A #########
dnmt3a <- data.frame(fread(".../lifted_hg37.eur_metaGWAS.DNMT3A.GWAMA.hg37_dbSNP.eaf001_min2Studies.tsv.gz")) %>%
    rename(SNP = MarkerID,
           beta = BETA,
           sebeta = SE,
           pval = P,
           ref = REF,
           alt = ATL,
           af_alt = EAF,
           marker = varID_hg38) %>%
    select(SNP, beta, sebeta, pval, ref, alt, af_alt, marker) %>%
    mutate(chr_bp = str_extract(marker, "(?<=chr)\\d+:\\d+"),
           chr = as.integer(str_remove(str_split_fixed(marker, ":", 4)[, 1], "chr")),
           bp  = as.integer(str_split_fixed(marker, ":", 4)[, 2]),
           marker = str_remove(marker, "^chr")
    ) 

dnmt3a_filtered <- dnmt3a %>%
    filter(pval < 5e-6)

clump <- ld_clump(dplyr::tibble(rsid=dnmt3a_filtered$SNP, pval=dnmt3a_filtered$pval), 
                  plink_bin = ".../plink",
                  clump_kb=1000, clump_r2 = 0.1,
                  bfile = ".../g1000_eur")

dnmt3a_clumped <- dnmt3a_filtered[dnmt3a_filtered$SNP %in% clump$rsid,]


write.table(dnmt3a, gzfile("Derived_data/MR_SS/DNMT3A_2022ss_short.tsv.gz"), row.names = F, quote = F, sep = "\t")
write.table(dnmt3a_clumped, "Derived_data/MR_SS/DNMT3A_2022ss_clumped.tsv", row.names = F, quote = F, sep = "\t")




