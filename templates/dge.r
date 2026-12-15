#!/usr/bin/env Rscript
# Runs DESeq2 DGE analysis for a given salmon quant output.

library("DESeq2")
library("tximport")

# Read salmon quant metadata from metadata variable, prepare file and sample
# tables, set the reference group, indicate the refGroup as the reference one.
metaData <- read.csv("${metadata}", header=TRUE, sep="\\t")

files <- file.path(metaData\$quantDir, "quant.sf")
names(files) <- metaData\$repName
txi <- tximport(files, type="salmon", txOut=TRUE)

samples <- data.frame(
    name      = metaData\$repName,
    condition = metaData\$groupName,
    stringsAsFactors = FALSE
)
samples\$condition <- relevel(factor(samples\$condition), ref="${refGroup}")

# Use countData and metaData to run DGE analysis. Keep genes with at least
# 10 counts in at least 2 samples
dds <- DESeqDataSetFromTximport(txi, colData=samples, design=~condition)
keep <- rowSums(counts(dds) >= 10) >= 2
dds <- dds[keep, ]
dds <- DESeq(dds)

# Process the results using the given alpha threshold, provided in the alpha
# variable, and perform lfc shrinkage.
res  <- results(dds, alpha=${alpha})
coef <- resultsNames(dds)[2]
res  <- lfcShrink(dds, res=res, coef=coef, type="apeglm")

# Add to final results rows skipped before, fill them up with NA values.
# Rearrange the data structure to put row names (locus_tags) as the first
# column. Save the data to the dge.tsv file.
res_df <- as.data.frame(res)
skipped <- setdiff(rownames(txi\$counts), rownames(res))
res_df[skipped,] <- NA
res_df <- cbind(locus_tag=rownames(res_df), res_df)
write.table(res_df, file='dge.tsv', sep="\\t", row.names=FALSE, quote=FALSE)

