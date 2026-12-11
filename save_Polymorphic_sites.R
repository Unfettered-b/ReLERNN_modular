#!/usr/bin/env Rscript
#This script take an unflitered sync file, determines allele frequencies and coverage, and uses it to detect and filter for polymorshisms in each population

#import library
library(data.table)
library(poolSeq)

#set up input
args <- commandArgs(trailingOnly = TRUE)

#get list of  population names
sample_names=t(read.table(args[1]))
sample_names=unique(tstrsplit(sample_names,"_filtered.bam")[[1]])

#indexing each population
sample_index <- as.numeric(factor(sample_names,levels=unique(sample_names)))

#Read Poolseq.sync file
Poolseq.sync=read.sync(args[2], gen=sample_names,repl=sample_index)

#extract alleles frequency
all.alleles_frequency = af(Poolseq.sync,gen=sample_names,repl=sample_index)

#extract alleles coverage
all.alleles_coverage = coverage(Poolseq.sync,gen=sample_names,repl=sample_index)

#clear sync data
rm(Poolseq.sync);gc()

#create table with position and chromosome number, Loop over each population (column) and save a file
CHR <- tstrsplit(row.names(all.alleles_frequency), "[.]")[[1]]
POS <- tstrsplit(row.names(all.alleles_frequency), "[.]")[[2]]


for (i in 1:ncol(all.alleles_frequency)) {
  #this part is written so that the poolfile names are clean, due to the was all_bam_list.txt is formatted by fastq_to_pool.sh
  base_name <- basename(colnames(all.alleles_frequency)[i])
  pop_name <- sub("\\..*", "", base_name)
  
  # This population's own frequency and coverage columns only
  freq_i <- all.alleles_frequency[, i]
  cov_i  <- all.alleles_coverage[, i]
  
  # Reconstruct this population's own alt allele read count
  alt_i <- round(freq_i * cov_i)
  
  # Per-population QC: coverage in [15,200], at least 10 alt reads, not fixed (freq 0 or 1) in THIS population, and not NA
  keep_i <- ((cov_i >= 15) & (cov_i <= 200) & (alt_i > 10) & !(freq_i %in% c(0, 1)) & !is.na(freq_i))
  
  df <- data.frame(CHR = CHR[keep_i], POS = POS[keep_i], freq = freq_i[keep_i])
  
  # Rename CHR to pop_name.CHR
  df$CHR <- paste0(pop_name, ".", df$CHR)
  write.table(df, file = paste0(pop_name, '_', args[3], "_poly.pool"), row.names = FALSE, quote = FALSE, col.names = FALSE, sep = "\t")
}
