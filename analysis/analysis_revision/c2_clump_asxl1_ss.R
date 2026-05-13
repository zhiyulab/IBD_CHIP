##### 01 - libraries #####
library(data.table)
library(dplyr)
library(tidyverse)
library(glue)


gc()
rm(list = ls())


setwd("...")


##### 02 - files #####
sumstat <- "asxl1"

# in another file ---------------------------------------------------------
chip_dat <- data.frame(fread(glue(".../{sumstat}/EUR_{sumstat}_sumstat_clean.tsv.gz")))
chip_rsid <- fread(glue(".../{sumstat}/EUR_{sumstat}.annotated.new.vcf.gz"), skip = "#CHROM", data.table = F)


chip_dat <- chip_dat %>%
    mutate(
        # Split rs_number into chr, pos, ref, alt
        split = str_split_fixed(rs_number, ":", 4),
        # Remove "chr" prefix from chr column
        chr = gsub("^chr", "", split[, 1]),
        bp = split[, 2],
        chr_bp = paste(chr, bp, sep = ":")
    ) %>%
    rename(b38_id = rs_number) %>%
    mutate(b38_id = gsub("^chr", "",b38_id))


chip_rsid <- chip_rsid %>%
    rename(chr = `#CHROM`, bp = POS, SNP = ID) %>%
    mutate(chr_bp = paste(chr, bp, sep = ":")) %>%
    dplyr::select(chr_bp, SNP)



chip_rsid_b38 <- left_join(chip_dat, chip_rsid, by = "chr_bp")
chip_rsid_b381 <- chip_rsid_b38[grep("rs", chip_rsid_b38$SNP),]

#save a copy
write.table(chip_rsid_b381, gzfile(glue(".../{sumstat}/EUR_{sumstat}_annotated_clean.tsv.gz")), sep = "\t", row.names = F, col.names = T)








# ld clump ----------------------------------------------------------------

# assignInNamespace("ld_clump_local", ld_clump_local, ns = "ieugwasr")
### clumping and preparation for MR
chip_rsid_b381 <- fread(glue(".../{sumstat}/EUR_{sumstat}_annotated_clean.tsv.gz"),
                        data.table = F)

chip_rsid_b381_filtered <- chip_rsid_b381 %>%
    filter(pval < 5e-6)

# clumping
clump <- ld_clump(dplyr::tibble(rsid=chip_rsid_b381_filtered$SNP, pval=chip_rsid_b381_filtered$pval),
                  plink_bin = ".../plink",
                  clump_kb=1000, clump_r2 = 0.1,
                  bfile = ".../g1000_eur")

chip_clumped <- chip_rsid_b381_filtered[chip_rsid_b381_filtered$SNP %in% clump$rsid,]


sumstat <- toupper(sumstat)

### outputting
write.table(chip_rsid_b381 %>% select(-contains("split")), gzfile(glue("Derived_data/MR_SS/{sumstat}_2022ss_short.tsv.gz")), row.names = F, quote = F, sep = "\t")
write.table(chip_clumped, glue("Derived_data/MR_SS/{sumstat}_2022ss_clumped.tsv"), row.names = F, quote = F, sep = "\t")



