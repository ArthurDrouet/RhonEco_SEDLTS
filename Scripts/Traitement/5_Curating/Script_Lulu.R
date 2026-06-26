#!/usr/bin/env Rscript

#### LULU curation (after DADA2) ####
# Date : 24/01/2026
# Lieu : Laboratoire LEHNA
# Projet : RHONECO-SEDLTS
# Cadre : Stage_M2
# Auteur : Arthur DROUET
# Titre : LULU curation Script
#
# Steps of Processing :
# 1. Paths and working directory
# 2. Read abundance table
# 3. Check match list (built with vsearch in separate script)
# 4. Read match list
# 5. Run LULU
# 6. Save curated table
# 7. Export filtered FASTA (retained ASVs)
# 8. Statistics for LULU curation

#####################################
##### R version : 0.1.0  #####
##### Lulu version : 0.1.0  #####
##### Dplyr version : ...  #####
#####################################

### 1. Paths and working directory ####
cat("1. Paths and working directory\n")
setwd("/beegfs/data/adrouet/Stage_Lehna/MicroLones_Git")

# Packages
# install.packages("remotes", repos = "https://cloud.r-project.org")
# remotes::install_github("tobiasgf/lulu")
library(lulu)
cat("lulu version:", as.character(packageVersion("lulu")), "\n")

# install.packages("dplyr", repos = "https://cloud.r-project.org")
library(dplyr)
cat("dplyr version:", as.character(packageVersion("dplyr")), "\n")

# Biostrings for fasta IO
# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install("Biostrings")
library(Biostrings)
cat("Biostrings version:", as.character(packageVersion("Biostrings")), "\n")

WORKDIR   <- "Results/ASV/No_Demultiplex" # No_Demultiplex ou Demultiplex

SCRIPTDIR <- "Scripts/ASV/2_ProcessingASV"

input  <- file.path(WORKDIR, "2_ProcessingASV", "Dada2")
#clustdir <- file.path(WORKDIR, "4_Clustering", "Vsearch")
output <- file.path(WORKDIR, "5_Curating", "Lulu", "PostProcessDada2") #"PostClusterVsearch97" ou "PostProcessDada2"

dir.create(output, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output, "Log"), recursive = TRUE, showWarnings = FALSE)

# LOG
LOGFILE <- file.path(output, "Log", "Lulu.log")
sink(LOGFILE, split = TRUE)
on.exit({ sink() }, add = TRUE)

# Inputs DADA2
abund_file <- file.path(input, "Output", "SeqTable_NoChim_ASVID.tsv")
#abund_file <- file.path(clustdir, "VsearchCluster_ID97", "OTU_table.tsv")

fasta_file <- file.path(input, "Output", "ASV.fasta")

match_file <- file.path(output, "match_list.tsv")  # produced by separate vsearch script
#match_file <- file.path(clustdir, "VsearchCluster_ID97", "match_list.tsv")  # produced by ClusteringVsearch

# Outputs LULU
result_file         <- file.path(output, "LULU_abundance_nochim.tsv") # nochim ou non
fasta_filtered_file <- file.path(output, "LULU_ASV_nochim.fasta") # nochim ou non

# Optional: save/load the full R session (useful as a checkpoint)
# save.image(file = file.path(SCRIPTDIR, "Script_Lulu.RData"))
# RDATA <- file.path(SCRIPTDIR, "Script_Lulu.RData")

# ---- basic checks ----
cat("\n--- INPUT CHECKS ---\n")
cat("abund_file:", abund_file, "\n")
cat("fasta_file:", fasta_file, "\n")
cat("match_file:", match_file, "\n")

if (!file.exists(abund_file)) stop("ERROR: abundance file not found: ", abund_file)
if (!file.exists(fasta_file)) stop("ERROR: fasta file not found: ", fasta_file)

### 2. Read abundance table ####
cat("\n2. Read abundance table\n")

# DADA2 export: rows = samples ; cols = ASV_ID ; rownames = samples
abund <- read.table(abund_file, header = TRUE, sep = "\t", check.names = FALSE)

# If TSV written with col.names=NA, 1st column is rownames (samples)
rownames(abund) <- abund[, 1]
abund <- abund[, -1, drop = FALSE]

# LULU expects: rows = ASV ; cols = samples -> transpose
otutable <- t(as.matrix(abund))
otutable <- as.data.frame(otutable, check.names = FALSE, stringsAsFactors = FALSE)

cat("Input table dim (ASV x samples): ", nrow(otutable), " x ", ncol(otutable), "\n", sep = "")

### 3. Check match list (from vsearch script) ####
cat("\n3. Check match list (built with vsearch)\n")

if (!file.exists(match_file) || file.size(match_file) == 0) {
  stop(
    "ERROR: match_list.tsv missing or empty.\n",
    "Run the independent vsearch script first to generate:\n",
    match_file
  )
}

cat("Match list found. Size (bytes): ", file.size(match_file), "\n", sep = "")

### 4. Read match list ####
cat("\n4. Read match list\n")

matchlist <- read.table(match_file, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
if (ncol(matchlist) < 3) stop("ERROR: match list has < 3 columns. Expected: query target id")

matchlist <- matchlist[, 1:3]
colnames(matchlist) <- c("query", "target", "id")

cat("Match list rows: ", nrow(matchlist), "\n", sep = "")

### 5. Run LULU ####
cat("\n5. Run LULU\n")

lulu_out <- lulu(
  otutable = otutable,
  matchlist = matchlist,
  minimum_ratio_type = "min",
  minimum_ratio = 1,
  minimum_match = 84,
  minimum_relative_cooccurence = 0.95
)

### 6. Save curated table ####
cat("\n6. Save curated table\n")

write.table(
  lulu_out$curated_table,
  file = result_file,
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

### 7. Export filtered FASTA (retained ASVs) ####
cat("\n7. Export filtered FASTA (retained ASVs)\n")

seqs <- readDNAStringSet(fasta_file)

asv_retained <- rownames(lulu_out$curated_table)
seqs_filtered <- seqs[names(seqs) %in% asv_retained]

writeXStringSet(seqs_filtered, filepath = fasta_filtered_file)

cat("\nLULU done.\n")
cat("Curated abundance table:", result_file, "\n")
cat("Filtered FASTA:", fasta_filtered_file, "\n")

### 8. Statistics for LULU curation ####
cat("\n### 8. Statistics for LULU curation ###\n")

otutable_in  <- otutable
otutable_out <- lulu_out$curated_table

cat("Input - Total reads: ", sum(otutable_in), "\n", sep = "")
cat("Input - Number of ASVs: ", nrow(otutable_in), "\n", sep = "")

cat("LULU curated  - Total reads: ", sum(otutable_out), "\n", sep = "")
cat("LULU curated  - Number of ASVs: ", nrow(otutable_out), "\n", sep = "")

cat("ASVs removed by LULU: ", nrow(otutable_in) - nrow(otutable_out), "\n", sep = "")

cat("Reads per sample (Input) summary:\n")
reads_per_sample_in <- colSums(otutable_in)
print(summary(reads_per_sample_in))

cat("Reads per sample (LULU curated) summary:\n")
reads_per_sample_out <- colSums(otutable_out)
print(summary(reads_per_sample_out))

cat("Reads per ASV (Input) summary:\n")
reads_per_asv_in <- rowSums(otutable_in)
print(summary(reads_per_asv_in))

cat("Reads per ASV (LULU curated) summary:\n")
reads_per_asv_out <- rowSums(otutable_out)
print(summary(reads_per_asv_out))

cat("Singleton ASVs (Input, reads == 1): ", sum(reads_per_asv_in == 1), "\n", sep = "")
cat("Singleton ASVs (LULU curated, reads == 1): ", sum(reads_per_asv_out == 1), "\n", sep = "")
