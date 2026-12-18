# Builds metadata.tsv for HW4.
# Donor and treatment of each GSM come from the GEO sample titles of GSE52778
# (e.g. GSM1275866 = N052611_untreated). Samples are ordered by donor,
# each donor block: untreated, Dex, Alb, Alb_Dex.
# Own HW3 samples (featureCounts, kallisto) inherit the labels of their GSM.

library(data.table)

gsm   <- paste0("GSM", 1275862:1275877)
srr   <- paste0("SRR", 1039508:1039523)
donor <- rep(c("N61311", "N052611", "N080611", "N061011"), each = 4)
trt   <- rep(c("control", "dex", "alb", "alb_dex"), times = 4)

# GEO labels Alb and Alb_Dex are swapped for donors N052611 and N080611:
# GSM1275868/72 show dex-induced genes (FKBP5, TSC22D3, PER1, KLF15, ZBTB16), GSM1275869/73 do not.
geo_trt <- trt
swap <- gsm %in% c("GSM1275868", "GSM1275869", "GSM1275872", "GSM1275873")
trt[swap] <- c(alb = "alb_dex", alb_dex = "alb")[trt[swap]]

prov <- data.table(sample = gsm, gsm, srr, donor, geo_treatment = geo_trt, treatment = trt, method = "provided")

own  <- prov[gsm %in% c("GSM1275866", "GSM1275872", "GSM1275874", "GSM1275875")]

meta <- rbind(prov,
              own[, `:=`(sample = paste0(srr, "_featureCounts"), method = "featureCounts")][],
              copy(own)[, `:=`(sample = sub("_featureCounts", "_kallisto", sample), method = "kallisto")][])

fwrite(meta, "metadata.tsv", sep = "\t")
