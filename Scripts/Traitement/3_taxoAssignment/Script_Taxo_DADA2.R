#!/usr/bin/env Rscript

#### DADA2 Taxonomic Assignment PIPELINE ####
# Date : 11/02/2026
# Lieu : Laboratoire LEHNA
# Projet : RHONECO-SEDLTS
# Cadre : Stage_M2
# Auteur : Arthur DROUET
# Titre : DADA2 Taxonomic Assignment (SILVA v138.2 toGenus)
#
# Steps of Processing :
# 1. Paths and working directory
# 2. Load ASV fasta
# 3. Assign taxonomy (SILVA)
# 4. Save outputs
# 5. Assignment summary


### 1. Paths and working directory ####
cat("1. Paths and working directory\n")

ROOT <- "/beegfs/data/adrouet/Stage_Lehna/MicroLones_Git"
setwd(ROOT)

WORKDIR <- file.path("Results/ASV", "No_Demultiplex")
INPUT   <- file.path(WORKDIR, "2_ProcessingASV", "Dada2", "Output")

ASV_FASTA <- file.path(INPUT, "ASV.fasta")

TRAIN_FASTA <- file.path("Data", "DB_Ref", "dada2_silva",
                         "silva_nr99_v138.2_toGenus_trainset.fa.gz")

OUTDIR <- file.path(WORKDIR, "3_TaxoAssignment", "Dada2_SILVA138.2_toGenus")

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

cat("ROOT        :", ROOT, "\n")
cat("INPUT       :", INPUT, "\n")
cat("ASV_FASTA   :", ASV_FASTA, "\n")
cat("TRAIN_FASTA :", TRAIN_FASTA, "\n")
cat("OUTDIR      :", OUTDIR, "\n\n")

stopifnot(file.exists(ASV_FASTA))
stopifnot(file.exists(TRAIN_FASTA))


### Load Packages ####
cat("Loading packages\n")

suppressPackageStartupMessages({
  library(dada2)
  library(Biostrings)
})

cat("dada2 version:", as.character(packageVersion("dada2")), "\n")
cat("Biostrings version:", as.character(packageVersion("Biostrings")), "\n\n")


### 2. Load ASV fasta ####
cat("2. Load ASV fasta\n")

asv <- readDNAStringSet(ASV_FASTA)

asv_ids <- names(asv)
dna     <- as.character(asv)

names(dna) <- asv_ids

cat("Number of ASVs:", length(dna), "\n\n")


### 3. Assign taxonomy (SILVA) ####
cat("3. Assign taxonomy (SILVA v138.2 toGenus)\n")

MIN_BOOT <- 50   # 50 = compromis / 80 = plus strict

cat("minBoot =", MIN_BOOT, "\n")
cat("tryRC   = TRUE\n\n")

tax <- assignTaxonomy(
  seqs = dna,
  refFasta = TRAIN_FASTA,
  minBoot = MIN_BOOT,
  tryRC = TRUE,
  outputBootstraps = TRUE,
  multithread = TRUE
)

tax_mat  <- tax$tax
boot_mat <- tax$boot

cat("Taxonomy matrix:", dim(tax_mat)[1], "ASVs x", dim(tax_mat)[2], "ranks\n\n")


### 4. Save outputs ####
cat("4. Save outputs\n")

OUT_TAX  <- file.path(OUTDIR, "ASV_tax_silva138.2_toGenus.tsv")
OUT_BOOT <- file.path(OUTDIR, "ASV_tax_silva138.2_toGenus_boot.tsv")
OUT_RDS  <- file.path(OUTDIR, "ASV_tax_silva138.2_toGenus.rds")

write.table(
  tax_mat,
  OUT_TAX,
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

write.table(
  boot_mat,
  OUT_BOOT,
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

saveRDS(
  list(
    tax = tax_mat,
    boot = boot_mat,
    minBoot = MIN_BOOT,
    train = TRAIN_FASTA,
    asv_fasta = ASV_FASTA
  ),
  OUT_RDS
)

cat("Saved taxonomy  :", OUT_TAX, "\n")
cat("Saved bootstraps:", OUT_BOOT, "\n")
cat("Saved RDS       :", OUT_RDS, "\n\n")


### 5. Assignment summary ####
cat("5. Assignment summary\n")

rank_counts <- apply(tax_mat, 2, function(x)
  sum(!is.na(x) & x != "" & x != "NA")
)

rank_pct <- round(100 * rank_counts / nrow(tax_mat), 2)

summary_df <- data.frame(
  Rank = names(rank_counts),
  Nb_Assigned = as.integer(rank_counts),
  Pct_Assigned = rank_pct
)

print(summary_df, row.names = FALSE)

cat("\nDONE.\n")
