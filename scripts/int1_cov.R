#!/user/bin/env R

# logging
sink(file=file(snakemake@log[[1]], open="wt"), type="message")
suppressMessages(library(tidyverse))
suppressMessages(library(data.table))

# loading in the int1 file
intI <- read.table(file = snakemake@input[["int1"]], quote="\"") %>% select(3,13) %>% filter(V13 <= 0.001)
colnames(intI) <- c("contigName","E_value")
intI$intI_prediction <- "intI"
head(intI)

# loading in the coverage file
cov <- read.table(file = snakemake@input[["cov"]], quote="\"", sep="\t", header=TRUE)
head(cov)

# merging the files
merged <- left_join(intI, cov, by = "contigName")
head(merged)

# writing the table
write.table(merged, file=snakemake@output[["df"]], sep="\t", row.names=FALSE, quote=FALSE)
