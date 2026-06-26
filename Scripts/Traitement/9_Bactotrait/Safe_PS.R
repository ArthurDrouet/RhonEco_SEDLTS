# =========================================================
# Ajouter les CWM BactoTraits dans sample_data(ps)
# =========================================================

rm(list = ls())

library(phyloseq)
library(dplyr)
library(tibble)

# ---------------------------------------------------------
# 1) Chemins
# ---------------------------------------------------------
ps_path     <- "D:/RhonEco_MicroBiome/Results/10_Normalisation/Dada2_Cluster97/phyloseq_objects/ps_raw_filt.rds"
traits_path <- "D:/RhonEco_MicroBiome/Scripts/9_Bactotrait/BACTOTRAITS_R_PROJECT_2026-01-28/OUTPUTS/PS_Filt/DATA_TRAITS_PER_SAMPLE_TRUE.csv"
out_path    <- "D:/RhonEco_MicroBiome/Scripts/9_Bactotrait/BACTOTRAITS_R_PROJECT_2026-01-28/OUTPUTS/PS_Filt/PS_DADA2_CWM_Filt.rds"

# ---------------------------------------------------------
# 2) Lecture
# ---------------------------------------------------------
ps <- readRDS(ps_path)

traits <- read.csv2(
  traits_path,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA", "NaN")
)

# ---------------------------------------------------------
# 3) Vérifications
# ---------------------------------------------------------
if (!"samples" %in% colnames(traits)) {
  stop("La colonne 'samples' est absente du fichier DATA_TRAITS_PER_SAMPLE.csv")
}

meta <- data.frame(sample_data(ps), stringsAsFactors = FALSE)
meta$Sample_ID <- sample_names(ps)
rownames(meta) <- sample_names(ps)

cat("Phyloseq : ", nsamples(ps), "samples\n")
cat("Traits   : ", nrow(traits), "lignes\n")

# ---------------------------------------------------------
# 4) Colonnes CWM
# ---------------------------------------------------------
trait_cols <- setdiff(colnames(traits), "samples")

# conversion robuste en numérique
to_num <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA", "NaN", "VERIFIE")] <- NA
  x <- gsub(",", ".", x, fixed = TRUE)
  suppressWarnings(as.numeric(x))
}

traits[, trait_cols] <- lapply(traits[, trait_cols, drop = FALSE], to_num)

# ---------------------------------------------------------
# 5) Harmonisation IDs
# ---------------------------------------------------------
traits2 <- traits %>%
  rename(Sample_ID = samples)

cat("IDs communs :", sum(traits2$Sample_ID %in% meta$Sample_ID), "/", nrow(traits2), "\n")

# garder seulement les samples présents dans ps
traits2 <- traits2 %>%
  filter(Sample_ID %in% meta$Sample_ID)

# si doublons éventuels : moyenne par sample
traits2 <- traits2 %>%
  group_by(Sample_ID) %>%
  summarise(
    across(all_of(trait_cols), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  )

# remettre dans l’ordre du phyloseq
traits2 <- traits2[match(meta$Sample_ID, traits2$Sample_ID), , drop = FALSE]

# ---------------------------------------------------------
# 6) Préfixe pour éviter collisions de noms
# ---------------------------------------------------------
new_trait_names <- paste0("CWM_", trait_cols)
colnames(traits2)[colnames(traits2) %in% trait_cols] <- new_trait_names

# enlever Sample_ID pour bind
traits_mat <- traits2[, setdiff(colnames(traits2), "Sample_ID"), drop = FALSE]

# ---------------------------------------------------------
# 7) Ajouter à sample_data
# ---------------------------------------------------------
meta <- meta[, !grepl("^CWM", colnames(meta)), drop = FALSE]
meta2 <- bind_cols(meta, traits_mat)

# sécuriser les rownames
rownames(meta2) <- meta2$Sample_ID

# remplacement sample_data dans phyloseq
sample_data(ps) <- sample_data(meta2)

# ---------------------------------------------------------
# 8) Sauvegarde
# ---------------------------------------------------------
saveRDS(ps, out_path)

cat("\nCWM ajoutés à sample_data(ps).\n")
cat("Nouvel objet sauvegardé ici :\n", out_path, "\n\n")

cat("Exemples de nouvelles colonnes :\n")
print(head(grep("^CWM_", colnames(data.frame(sample_data(ps))), value = TRUE), 20))

cat("\nDimensions sample_data finales :\n")
print(dim(data.frame(sample_data(ps))))
ps

