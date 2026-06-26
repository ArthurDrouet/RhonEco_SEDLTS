library(phyloseq)
library(dplyr)
library(readr)

# -----------------------------
# 0) Paths
# -----------------------------
ps_file <- "D:/RhonEco_MicroBiome/Results/10_Normalisation/Dada2_Cluster97/phyloseq_objects/ps_raw_filt.rds"

outdir  <- "D:/RhonEco_MicroBiome/Scripts/9_Bactotrait/BACTOTRAITS_R_PROJECT_2026-01-28/INPUTS/PS_Filt"
out_tax <- file.path(outdir, "tax_table_BactoTraits_format.csv")
out_ab  <- file.path(outdir, "abund_table_BactoTraits_format.csv")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# 1) Load phyloseq
# -----------------------------
ps <- readRDS(ps_file)
stopifnot(inherits(ps, "phyloseq"))

# -----------------------------
# 2) Garder seulement Bacteria
# -----------------------------
tt0 <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)
dom_col <- intersect(c("Kingdom", "Domain"), colnames(tt0))[1]

if (!is.na(dom_col)) {
  dom <- trimws(as.character(tt0[[dom_col]]))
  keep_bact <- !is.na(dom) & tolower(dom) == "bacteria"
  
  cat("Taxa before Kingdom/Domain filter :", ntaxa(ps), "\n")
  cat("Taxa kept as Bacteria             :", sum(keep_bact), "\n")
  cat("Taxa removed (Archaea/other/NA)   :", sum(!keep_bact), "\n")
  
  ps <- prune_taxa(keep_bact, ps)
  cat("Taxa after Kingdom/Domain filter  :", ntaxa(ps), "\n")
} else {
  cat("No Kingdom/Domain column found. Exporting all taxa.\n")
}

# -----------------------------
# 2b) Supprimer taxa avec Phylum = NA ou vide
# -----------------------------
tt1 <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)
phy <- trimws(as.character(tt1$Phylum))

keep_phy <- !is.na(phy) & phy != ""

cat("Taxa before Phylum filter :", ntaxa(ps), "\n")
cat("Taxa removed (Phylum NA)  :", sum(!keep_phy), "\n")

ps <- prune_taxa(keep_phy, ps)

cat("Taxa after Phylum filter  :", ntaxa(ps), "\n")

# -----------------------------
# 3) Export taxonomy table (BactoTraits format)
# -----------------------------
tt <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)
tt$ASV_name <- taxa_names(ps)

need <- c("Phylum", "Class", "Order", "Family", "Genus", "Species")

if (!"Species" %in% colnames(tt)) tt$Species <- NA_character_

miss <- setdiff(need, colnames(tt))
if (length(miss) > 0) {
  stop("Colonnes manquantes dans tax_table(ps): ", paste(miss, collapse = ", "))
}

tax_export <- tt %>%
  select(ASV_name, all_of(need)) %>%
  mutate(across(everything(), ~ {
    x <- as.character(.)
    x <- trimws(x)
    x[x == ""] <- NA_character_
    x[x %in% c("Incertae", "uncultured", "unknown", "Unclassified", "Unidentified")] <- NA_character_
    x
  }))

write_delim(tax_export, out_tax, delim = ";", na = "NA")
cat("Wrote tax table:", out_tax, "\n")

# -----------------------------
# 4) Export abundance table (counts)
# -----------------------------
otu <- as(otu_table(ps), "matrix")
if (taxa_are_rows(ps)) otu <- t(otu)

abund_export <- data.frame(
  ASV_name = colnames(otu),
  t(otu),
  check.names = FALSE
)

colnames(abund_export)[-1] <- rownames(otu)

write_delim(abund_export, out_ab, delim = ";", na = "NA")
cat("Wrote abundance table:", out_ab, "\n")

# -----------------------------
# 5) Checks
# -----------------------------
cat("\nCHECKS\n")
cat("Tax rows:", nrow(tax_export), "\n")
cat("Abund ASV rows:", nrow(abund_export), "\n")
cat("Abund sample cols:", ncol(abund_export) - 1, "\n")

stopifnot(identical(tax_export$ASV_name, abund_export$ASV_name))
cat("ASV order is identical in both files ✅\n")

