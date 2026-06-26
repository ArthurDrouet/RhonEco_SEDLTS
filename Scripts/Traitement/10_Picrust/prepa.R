# =========================================================
# Script : prepare_picrust2_from_phyloseq.R
# Objet  : Préparer les entrées PICRUSt2 à partir d'un objet phyloseq
# Auteur : Arthur Drouet
#
# Étapes :
#   1) Charger l'objet phyloseq final
#   2) Filtrer les ASV par abondance relative (>= 0.1% dans >= 1 sample)
#   3) Sauvegarder l'objet filtré
#   4) Produire un contrôle visuel brut vs filtré (PCoA Jaccard)
#   5) Exporter :
#       - FASTA des ASV
#       - table d'abondance compatible PICRUSt2
#
# Remarque :
#   On filtre les taxons sur la base des abondances relatives,
#   mais on conserve ensuite les comptages bruts dans l'objet final exporté.
# =========================================================

suppressPackageStartupMessages({
  library(phyloseq)
  library(ggplot2)
  library(Biostrings)
})

# =========================================================
# 0) Paramètres
# =========================================================

path     <- "D:/RhonEco_MicroBiome"
indir    <- file.path(path, "Results", "7_Cleanning", "Dada2")
outdir   <- file.path(path, "Results", "10_FonctioPrediction", "PICRUSt2_input")
workflow <- "Dada2"

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

ps_file <- file.path(indir, "PS_Dada2_final.rds")

# Seuil d'abondance relative :
# on garde les ASV atteignant au moins 0.1% dans au moins 1 échantillon
threshold <- 0.001

# Fichiers de sortie
ps_filt_file   <- file.path(outdir, "PS_Dada2_final_RawFilt_0.001.rds")
fasta_out      <- file.path(outdir, "ASV_picrust2.fasta")
table_out      <- file.path(outdir, "SeqTable_ASV_picrust2.tsv")

# =========================================================
# 1) Fonctions utilitaires
# =========================================================

filter_by_relative_abundance <- function(ps, threshold = 0.001) {
  ps_rel <- transform_sample_counts(ps, function(x) {
    s <- sum(x, na.rm = TRUE)
    if (s == 0) x else x / s
  })
  
  otu_rel <- as(otu_table(ps_rel), "matrix")
  
  if (taxa_are_rows(ps_rel)) {
    otu_rel <- t(otu_rel)  # samples en lignes, taxa en colonnes
  }
  
  keep_taxa <- colSums(otu_rel >= threshold, na.rm = TRUE) > 0
  
  ps_filt <- prune_taxa(keep_taxa, ps)
  return(ps_filt)
}

coerce_metadata_numeric <- function(ps, vars = c("O2.", "PH_sediment", "Sable")) {
  meta <- data.frame(sample_data(ps), check.names = FALSE)
  
  vars_present <- vars[vars %in% colnames(meta)]
  for (v in vars_present) {
    meta[[v]] <- suppressWarnings(as.numeric(as.character(meta[[v]])))
  }
  
  sample_data(ps) <- sample_data(meta)
  return(ps)
}

make_jaccard_pcoa_plot <- function(ps, title_text = "PCoA - Jaccard", color_var = "Typologie") {
  dist_jacc <- phyloseq::distance(ps, method = "jaccard", binary = TRUE)
  ord <- ordinate(ps, method = "PCoA", distance = dist_jacc)
  
  p <- plot_ordination(ps, ord, color = color_var) +
    geom_point(size = 3, alpha = 0.8) +
    theme_classic() +
    labs(
      title = title_text,
      x = "PCoA 1",
      y = "PCoA 2"
    )
  
  return(p)
}

make_bray_pcoa_plot <- function(ps, title_text = "PCoA - Bray-Curtis", color_var = "Typologie") {
  dist_bray <- phyloseq::distance(ps, method = "bray")
  ord <- ordinate(ps, method = "PCoA", distance = dist_bray)
  
  p <- plot_ordination(ps, ord, color = color_var) +
    geom_point(size = 3, alpha = 0.8) +
    theme_classic() +
    labs(
      title = title_text,
      x = "PCoA 1",
      y = "PCoA 2"
    )
  
  return(p)
}

# =========================================================
# 2) Chargement de l'objet phyloseq
# =========================================================

cat("Lecture de l'objet phyloseq...\n")
ps <- readRDS(ps_file)

cat("Objet chargé :", ps_file, "\n")
cat("Nombre de samples :", nsamples(ps), "\n")
cat("Nombre de taxons  :", ntaxa(ps), "\n\n")

# =========================================================
# 3) Préparation des métadonnées de l'objet brut
# =========================================================

ps <- coerce_metadata_numeric(ps)

# =========================================================
# 4) Filtrage des ASV sur abondance relative
# =========================================================

cat("Filtrage des ASV (seuil =", threshold, ")...\n")
ps_filt <- filter_by_relative_abundance(ps, threshold = threshold)
ps_filt <- coerce_metadata_numeric(ps_filt)

cat("Nombre de taxons avant filtrage :", ntaxa(ps), "\n")
cat("Nombre de taxons après filtrage :", ntaxa(ps_filt), "\n\n")

saveRDS(ps_filt, ps_filt_file)
cat("Objet filtré sauvegardé :", ps_filt_file, "\n\n")

# =========================================================
# 5) Contrôle visuel brut vs filtré
# =========================================================

cat("Production des PCoA Jaccard brut et filtré...\n")

p_raw <- make_jaccard_pcoa_plot(
  ps,
  title_text = "PCoA - Jaccard (présence/absence) - données brutes"
)

p_filt <- make_jaccard_pcoa_plot(
  ps_filt,
  title_text = paste0("PCoA - Jaccard (présence/absence) - données filtrées - ", threshold)
)

ggsave(file.path(outdir, "PCoA_Jaccard_filt_0.001.pdf"), p_raw, width = 8, height = 6)
ggsave(file.path(outdir, "PCoA_Jaccard_filt_0.001.pdf"), p_filt, width = 8, height = 6)

p_filt_b <- make_bray_pcoa_plot(
  ps_filt,
  title_text = paste0("PCoA - Bray-curtis - données filtrées - ", threshold)
)

p_raw_b <- make_bray_pcoa_plot(
  ps,
  title_text = "PCoA - Bray-curtis - données brutes"
)


ggsave(file.path(outdir, "PCoA_Braycurtis_raw.pdf"), p_raw_b, width = 8, height = 6)
ggsave(file.path(outdir, "PCoA_Braycurtis_filt_0.001.pdf"), p_filt_b, width = 8, height = 6)

cat("Plots sauvegardés :\n")
cat(" -", plot_raw_pdf, "\n")
cat(" -", plot_filt_pdf, "\n\n")

# =========================================================
# 6) Export FASTA pour PICRUSt2
# =========================================================

if (is.null(refseq(ps_filt, errorIfNULL = FALSE))) {
  stop("Aucune séquence refseq dans l'objet phyloseq filtré. Impossible d'écrire le FASTA.")
}

seqs <- refseq(ps_filt)

# Harmoniser les noms du FASTA avec les taxa_names
names(seqs) <- taxa_names(ps_filt)

writeXStringSet(seqs, filepath = fasta_out, format = "fasta")

cat("FASTA exporté :", fasta_out, "\n")

# =========================================================
# 7) Export table d'abondance compatible PICRUSt2
#    Format attendu :
#      - lignes   = ASV
#      - colonnes = échantillons
#      - 1ère colonne = ASV_ID
# =========================================================

otu_mat <- as(otu_table(ps_filt), "matrix")

if (!taxa_are_rows(ps_filt)) {
  otu_mat <- t(otu_mat)
}

cat("Dimensions matrice PICRUSt2 (ASV x samples) :", dim(otu_mat), "\n")

otu_df <- as.data.frame(otu_mat, check.names = FALSE)
otu_df$ASV_ID <- rownames(otu_df)
otu_df <- otu_df[, c("ASV_ID", setdiff(colnames(otu_df), "ASV_ID")), drop = FALSE]

write.table(
  otu_df,
  file = table_out,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

cat("Table PICRUSt2 exportée :", table_out, "\n\n")

# =========================================================
# 8) Contrôle de cohérence des identifiants
# =========================================================

fasta_ids <- names(seqs)
table_ids <- otu_df$ASV_ID

n_overlap <- sum(fasta_ids %in% table_ids)

cat("Contrôle des IDs FASTA/table :\n")
cat(" - nb IDs FASTA  :", length(fasta_ids), "\n")
cat(" - nb IDs table  :", length(table_ids), "\n")
cat(" - nb en commun  :", n_overlap, "\n\n")

if (n_overlap != length(fasta_ids) || n_overlap != length(table_ids)) {
  warning("Attention : tous les IDs FASTA et table ne se recouvrent pas parfaitement.")
} else {
  cat("OK : les IDs FASTA et table correspondent parfaitement.\n")
}

# =========================================================
# 9) Aperçu final
# =========================================================

cat("\nAperçu de la table exportée :\n")
print(utils::head(otu_df[, 1:min(6, ncol(otu_df))]))

cat("\nTerminé.\n")

