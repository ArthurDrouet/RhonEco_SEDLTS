#!/usr/bin/env Rscript

#### Dada2 Processing PIPELINE ####
# Date : 22/01/2026
# Lieu : Laboratoire LEHNA
# Projet : RHONECO-SEDLTS
# Cadre : Stage_M2
# Auteur : Arthur DROUET
# Titre : Dada2 ASV Processing Script (maxEE grid test)

### 1. Paths and working directory ####
cat("1. Paths and working directory\n")

setwd("~/data/mydatalocal/Arthur/Stage_LEHNA/MicroLones_Git")

WORKDIR   <- "Results/ASV"
SCRIPTDIR <- "Scripts/ASV/2_ProcessingASV"

# INPUT: dossier RemovePrimer (adapte ici si besoin)
path <- file.path(WORKDIR, "1_Preprocessing_Toy", "RemovePrimer")

# OUTPUT: dossier Dada2 (grid tests)
outdir <- file.path(WORKDIR, "2_ProcessingASV_Toy", "Dada2_maxEE_tests")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "Filt"),   recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "Obj"),    recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "Figure"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "Output"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "Log"),    recursive = TRUE, showWarnings = FALSE)

# LOG
LOGFILE <- file.path(outdir, "Log", "MaxEE.log")
sink(LOGFILE, split = TRUE)
on.exit({ sink() }, add = TRUE)

# Load packages
suppressPackageStartupMessages({
  library(dada2)
  library(ggplot2)
  library(ShortRead)
})

cat("dada2 version:", as.character(packageVersion("dada2")), "\n")
cat("ggplot2 version:", as.character(packageVersion("ggplot2")), "\n")
cat("ShortRead version:", as.character(packageVersion("ShortRead")), "\n")
#!/usr/bin/env Rscript

#### Dada2 Processing PIPELINE ####
# Test différents couples maxEE (F,R) en gardant tes paramètres habituels

cat("1. Paths and working directory\n")

setwd("~/data/mydatalocal/Arthur/Stage_LEHNA/MicroLones_Git")

WORKDIR <- "Results/ASV"
path   <- file.path(WORKDIR, "1_Preprocessing_Toy", "RemovePrimer")
outdir <- file.path(WORKDIR, "2_ProcessingASV_Toy", "Dada2_maxEE_tests_pairs")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "Filt"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "Output"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "Log"), recursive = TRUE, showWarnings = FALSE)

LOGFILE <- file.path(outdir, "Log", "Dada2_maxEE_tests_pairs.log")
sink(LOGFILE, split = TRUE)
on.exit({ sink() }, add = TRUE)

suppressPackageStartupMessages({
  library(dada2)
})

cat("dada2 version:", as.character(packageVersion("dada2")), "\n")

cat("2. Sample names\n")

fnFs <- sort(list.files(path, pattern = "_R1_RemovePrimer\\.fastq(\\.gz)?$", full.names = TRUE))
fnRs <- sort(list.files(path, pattern = "_R2_RemovePrimer\\.fastq(\\.gz)?$", full.names = TRUE))

if (length(fnFs) == 0) stop("No forward files found in: ", path)
if (length(fnFs) != length(fnRs)) stop("Different number of R1 and R2 files.")

sample.names <- sub("_R1_RemovePrimer\\.fastq(\\.gz)?$", "", basename(fnFs))
cat("Samples detected:", length(sample.names), "\n")

# Pairing strict (R1/R2 must match after sorting)
sF <- sub("_R1_RemovePrimer\\.fastq(\\.gz)?$", "", basename(fnFs))
sR <- sub("_R2_RemovePrimer\\.fastq(\\.gz)?$", "", basename(fnRs))
if (!identical(sF, sR)) {
  stop("R1/R2 pairing mismatch: check filenames and sorting.")
}

cat("3. Filter & trim (grid maxEE pairs)\n")

EE_PAIRS <- list(
  c(2, 3),
  c(2, 4),
  c(3, 2),
  c(3, 3),
  c(3, 4),
  c(4, 4)
)

summary_file <- file.path(outdir, "Output", "filter_totals_by_maxEE_pairs.tsv")
writeLines("maxEE_F\tmaxEE_R\tTotal_in\tTotal_out\tKept_ratio", summary_file)

for (pair in EE_PAIRS) {
  EE_F <- pair[1]
  EE_R <- pair[2]
  tag  <- paste0("maxEE", EE_F, "_", EE_R)

  cat("\n---- Running ", tag, " ----\n", sep = "")

  ee_dir <- file.path(outdir, "Filt", tag)
  dir.create(ee_dir, recursive = TRUE, showWarnings = FALSE)

  filtFs <- file.path(ee_dir, paste0(sample.names, "_R1_filt.fastq.gz"))
  filtRs <- file.path(ee_dir, paste0(sample.names, "_R2_filt.fastq.gz"))

  out <- filterAndTrim(
    fnFs, filtFs,
    fnRs, filtRs,
    truncLen = c(250, 200),
    maxN = 0,
    maxEE = c(EE_F, EE_R),
    truncQ = 2,
    rm.phix = TRUE,
    compress = TRUE,
    multithread = TRUE
  )

  # `out` is a matrix with columns reads.in / reads.out
  per_sample <- data.frame(
    Sample    = rownames(out),
    reads.in  = out[, "reads.in"],
    reads.out = out[, "reads.out"],
    maxEE_F   = EE_F,
    maxEE_R   = EE_R,
    row.names = NULL,
    check.names = FALSE
  )

  per_file <- file.path(outdir, "Output", paste0("filter_stats_", tag, ".tsv"))
  write.table(per_sample, per_file, sep = "\t", quote = FALSE, row.names = FALSE)

  total_in   <- sum(out[, "reads.in"])
  total_out  <- sum(out[, "reads.out"])
  kept_ratio <- if (total_in > 0) total_out / total_in else NA_real_

  cat("Total in :", total_in, "\n")
  cat("Total out:", total_out, "\n")
  cat("Kept ratio:", kept_ratio, "\n")
  cat("Per-sample stats:", per_file, "\n")

  write(
    paste(EE_F, EE_R, total_in, total_out, kept_ratio, sep = "\t"),
    file = summary_file,
    append = TRUE
  )
}

cat("\nDONE.\n")
cat("Summary:", summary_file, "\n")