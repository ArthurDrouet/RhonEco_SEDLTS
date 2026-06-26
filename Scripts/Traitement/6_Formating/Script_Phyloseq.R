#!/usr/bin/env Rscript

#### Phyloseq ####
# Date : 17/02/2026
# Lieu : Laboratoire LEHNA
# Projet : RHONECO-SEDLTS
# Cadre : Stage_M2
# Auteur : Arthur DROUET
# Titre : Phyloseq
#
# Steps of Processing :
# 1. Paths and working directory
# 2. Read abundance table (samples x ASV)
# 3. Read taxonomy table (ASV x ranks)
# 4. Read FASTA (refseq)
# 5. Harmonize IDs (intersection OTU ∩ TAXO ∩ FASTA)
# 6. Build phyloseq object
# 7. Save outputs

suppressPackageStartupMessages({
  library(phyloseq)
  library(readr)
  library(tibble)
})

### 1. Paths and working directory ####
cat("1. Paths and working directory\n")

# Load directory
setwd("/beegfs/data/adrouet/Stage_Lehna/MicroLones_Git")
WORKDIR <- "/beegfs/data/adrouet/Stage_Lehna/MicroLones_Git/Results/ASV/Demultiplex/"
SCRIPTDIR <- "/beegfs/home/adrouet/Stage_Lehna/MicroLones_Git/Scripts/ASV/2_ProcessingASV"

ABUND_PATH <- file.path(WORKDIR, "4_Clustering/Vsearch/VsearchCluster_ID97/OTU_table.tsv")
TAXO_PATH  <- file.path(WORKDIR, "3_TaxoAssignment/Vsearch_SILVA138_2/tax_table_phyloseq_0.95.tsv")
FASTA_PATH <- file.path(WORKDIR, "2_ProcessingASV/Dada2/Output/ASV.fasta")

OUTDIR <- file.path(WORKDIR, "6_Phyloseq/")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

# Load Package Dada2
library(phyloseq)
cat("phyloseq version:", as.character(packageVersion("phyloseq")), "\n")
library(readr)
cat("readr version:", as.character(packageVersion("readr")), "\n")
library(tibble)
cat("tibble version:", as.character(packageVersion("tibble")), "\n")

PREFIX <- "PS_Dada2_Cluster97"

OUT_RDS <- file.path(OUTDIR, paste0(PREFIX, ".rds"))
OUT_SUM <- file.path(OUTDIR, paste0(PREFIX, "_build_summary.txt"))

cat("WORKDIR   :", WORKDIR, "\n")
cat("ABUND     :", ABUND_PATH, "\n")
cat("TAXO      :", TAXO_PATH, "\n")
cat("FASTA     :", FASTA_PATH, "\n")
cat("OUTDIR    :", OUTDIR, "\n\n")

# Checks
stopifnot(file.exists(ABUND_PATH))
stopifnot(file.exists(TAXO_PATH))
stopifnot(file.exists(FASTA_PATH))

# 2) Read abundance table (samples x ASV)
cat("=== 2) Reading abundance table ===\n")
otu_df <- readr::read_tsv(ABUND_PATH, show_col_types = FALSE)

 if (ncol(otu_df) < 2) stop("ABUND table has <2 columns. Wrong file?")

otu_mat <- as.data.frame(otu_df)
rownames(otu_mat) <- otu_mat[[1]]
otu_mat[[1]] <- NULL

# Convert to numeric safely
otu_mat[] <- lapply(otu_mat, function(x) as.numeric(x))

if (anyNA(otu_mat)) {
  bad_cols <- names(which(colSums(is.na(otu_mat)) > 0))
  stop(
    "NAs introduced in OTU after numeric conversion.\n",
    "Likely non-numeric characters in columns.\n",
    "Columns affected (first 20): ", paste(head(bad_cols, 20), collapse = ", ")
  )
}

otu_mat <- as.matrix(otu_mat)

cat("OTU dims (samples x ASV): ", nrow(otu_mat), " x ", ncol(otu_mat), "\n", sep="")
cat("Total reads: ", sum(otu_mat), "\n\n", sep="")

# 3) Read taxonomy table (ASV x ranks)
cat("=== 3) Reading taxonomy table ===\n")
tax_df <- readr::read_tsv(TAXO_PATH, show_col_types = FALSE)

if (!("ASV" %in% colnames(tax_df))) {
  stop("Taxonomy file must contain a column named 'ASV'. Found: ", paste(colnames(tax_df), collapse = ", "))
}

tax <- as.data.frame(tax_df)
rownames(tax) <- tax$ASV
tax$ASV <- NULL

tax_mat <- as.matrix(tax)
mode(tax_mat) <- "character"

cat("TAX dims (ASV x ranks): ", nrow(tax_mat), " x ", ncol(tax_mat), "\n\n", sep="")

# 4) Read FASTA (refseq)
cat("=== 4) Reading FASTA ===\n")
dna <- Biostrings::readDNAStringSet(FASTA_PATH)
asv_fa <- names(dna)

cat("FASTA sequences: ", length(dna), "\n\n", sep="")

# 5) Harmonize IDs (intersection OTU ∩ TAXO ∩ FASTA)
cat("=== 5) Harmonizing ASV IDs ===\n")
asv_otu <- colnames(otu_mat)
asv_tax <- rownames(tax_mat)

common <- intersect(asv_otu, intersect(asv_tax, asv_fa))

cat("ASV in OTU  :", length(asv_otu), "\n")
cat("ASV in TAXO :", length(asv_tax), "\n")
cat("ASV in FASTA:", length(asv_fa), "\n")
cat("Common ASV  :", length(common), "\n\n")

if (length(common) < 10) {
  stop("Intersection too small (<10). Likely mismatch between ASV IDs across files.")
}

# Subset + reorder consistently
otu2 <- otu_mat[, common, drop = FALSE]
tax2 <- tax_mat[common, , drop = FALSE]
dna2 <- dna[common]

stopifnot(identical(colnames(otu2), rownames(tax2)))
stopifnot(identical(names(dna2), colnames(otu2)))

cat("After subsetting:\n")
cat("  OTU:", nrow(otu2), " x ", ncol(otu2), "\n", sep="")
cat("  TAX:", nrow(tax2), " x ", ncol(tax2), "\n", sep="")
cat("  FASTA:", length(dna2), "\n\n", sep="")

# 6) Build phyloseq object
cat("=== 6) Building phyloseq ===\n")
OTU <- phyloseq::otu_table(otu2, taxa_are_rows = FALSE)
TAX <- phyloseq::tax_table(tax2)
REF <- phyloseq::refseq(dna2)

ps <- phyloseq::phyloseq(OTU, TAX, REF)

cat("Phyloseq object:\n")
print(ps)
cat("\nTaxa:", ntaxa(ps), " | Samples:", nsamples(ps), "\n\n")

# 7) Save outputs
cat("=== 7) Saving outputs ===\n")
saveRDS(ps, OUT_RDS)

# Summary text file
sink(OUT_SUM)
cat("=== Phyloseq build summary ===\n\n")
cat("ABUND:", ABUND_PATH, "\n")
cat("TAXO :", TAXO_PATH,  "\n")
cat("FASTA:", FASTA_PATH, "\n\n")
cat("OTU dims (samples x ASV): ", nrow(otu_mat), " x ", ncol(otu_mat), "\n", sep="")
cat("TAX dims (ASV x ranks):   ", nrow(tax_mat), " x ", ncol(tax_mat), "\n", sep="")
cat("FASTA sequences:          ", length(dna), "\n", sep="")
cat("Intersection size:        ", length(common), "\n\n", sep="")
cat("Final phyloseq:\n")
print(ps)
sink()

cat("Saved RDS :", OUT_RDS, "\n")
cat("Saved SUM :", OUT_SUM, "\n")
cat("=== DONE ===\n")