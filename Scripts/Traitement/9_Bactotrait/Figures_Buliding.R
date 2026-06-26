# =========================================================
# Analyse BactoTraits + métadonnées depuis phyloseq
# =========================================================

rm(list = ls())

# -----------------------------
# 0) Packages
# -----------------------------
packages <- c(
  "phyloseq",
  "dplyr",
  "tibble",
  "ggplot2",
  "pheatmap",
  "ggrepel",
  "FactoMineR",
  "factoextra",
  "viridis"
)

to_install <- packages[!packages %in% installed.packages()[, "Package"]]
if (length(to_install) > 0) install.packages(to_install)

library(phyloseq)
library(dplyr)
library(tibble)
library(ggplot2)
library(pheatmap)
library(ggrepel)
library(FactoMineR)
library(factoextra)
library(viridis)

# -----------------------------
# 1) Paramètres
# -----------------------------
infile <- "Scripts/9_Bactotrait/BACTOTRAITS_R_PROJECT_2026-01-28/OUTPUTS/PS_Filt/DATA_TRAITS_PER_SAMPLE_TRUE.csv"
outdir <- "Results/9_Bactotrait/Dada2_Cluster97/PS_Filt/Figures_traits"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# IMPORTANT :
# ps doit déjà exister dans l'environnement
# sinon remplace par :
# ps <- readRDS("chemin/vers/ton_phyloseq.rds")

# -----------------------------
# 2) Lire la table BactoTraits
# -----------------------------
traits <- read.csv2(
  infile,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA", "NaN")
)

cat("Dimensions traits :", nrow(traits), "x", ncol(traits), "\n")
cat("Premières colonnes :\n")
print(colnames(traits)[1:min(10, ncol(traits))])

if (!"samples" %in% colnames(traits)) {
  stop("La colonne 'samples' est absente du fichier DATA_TRAITS_PER_SAMPLE.csv")
}

# -----------------------------
# 3) Métadonnées depuis phyloseq
# -----------------------------

ps <- readRDS("Scripts/9_Bactotrait/BACTOTRAITS_R_PROJECT_2026-01-28/OUTPUTS/PS_Filt/PS_DADA2_CWM_Filt.rds")
meta <- data.frame(sample_data(ps), stringsAsFactors = FALSE) %>%
  rownames_to_column("samples")

cat("Dimensions meta :", nrow(meta), "x", ncol(meta), "\n")

# Vérif IDs
cat("Exemples IDs traits :\n")
print(head(traits$samples, 5))
cat("Exemples IDs meta :\n")
print(head(meta$samples, 5))

cat("Nombre d'IDs communs :", sum(traits$samples %in% meta$samples), "/", nrow(traits), "\n")

# -----------------------------
# 4) Jointure traits + metadata
# -----------------------------
traits2 <- traits %>%
  left_join(meta, by = "samples")

# Diagnostic jointure
meta_cols_test <- c("Annee", "Secteur", "Lone", "PH_sediment", "Typologie", "Periode")
meta_cols_test <- meta_cols_test[meta_cols_test %in% colnames(traits2)]

if (length(meta_cols_test) > 0) {
  cat("Taux de NA dans quelques colonnes metadata après jointure :\n")
  print(sapply(traits2[, meta_cols_test, drop = FALSE], function(x) sum(is.na(x))))
}

# -----------------------------
# 5) Pool des réplicats au niveau du site
# -----------------------------
# Colonnes de traits
num_cols <- colnames(traits)
num_cols <- setdiff(num_cols, "samples")

# forcer les colonnes de traits en numérique
traits2[, num_cols] <- lapply(traits2[, num_cols, drop = FALSE], as.numeric)

# si Site_ID existe déjà, on le garde ; sinon on le crée
if (!"Site_ID" %in% colnames(traits2)) {
  traits2 <- traits2 %>%
    mutate(Site_ID = paste(Annee, Secteur, Lone, Site, sep = "__"))
}

cat("Nombre de samples avant pooling :", nrow(traits2), "\n")
cat("Nombre de sites après pooling attendu :", dplyr::n_distinct(traits2$Site_ID), "\n")

# Colonnes metadata quantitatives à convertir en numérique
meta_num_cols <- c(
  "Latitude", "Longitude", "PH_eau", "PH_sediment", "Temperature",
  "Cond", "O2_conc", "O2.", "Prof", "Taux_MO", "Teneur_globale",
  "Argile", "Limon", "Sable"
)

meta_num_cols <- intersect(meta_num_cols, colnames(traits2))

# fonction robuste de conversion
to_num <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA", "NaN", "VERIFIE")] <- NA
  x <- gsub(",", ".", x, fixed = TRUE)
  suppressWarnings(as.numeric(x))
}

traits2[, meta_num_cols] <- lapply(traits2[, meta_num_cols, drop = FALSE], to_num)

# -------- meta_df poolé : une ligne par site
meta_df <- traits2 %>%
  group_by(Site_ID) %>%
  summarise(
    samples_n      = dplyr::n(),
    Annee          = dplyr::first(Annee),
    Secteur        = dplyr::first(Secteur),
    Lone           = dplyr::first(Lone),
    Site           = dplyr::first(Site),
    Typologie      = dplyr::first(Typologie),
    Date           = dplyr::first(Date),
    Latitude       = mean(Latitude, na.rm = TRUE),
    Longitude      = mean(Longitude, na.rm = TRUE),
    PH_eau         = mean(PH_eau, na.rm = TRUE),
    PH_sediment    = mean(PH_sediment, na.rm = TRUE),
    Temperature    = mean(Temperature, na.rm = TRUE),
    Cond           = mean(Cond, na.rm = TRUE),
    O2_conc        = mean(O2_conc, na.rm = TRUE),
    O2.            = mean(O2., na.rm = TRUE),
    Prof           = mean(Prof, na.rm = TRUE),
    Taux_MO        = mean(Taux_MO, na.rm = TRUE),
    Teneur_globale = mean(Teneur_globale, na.rm = TRUE),
    Argile         = mean(Argile, na.rm = TRUE),
    Limon          = mean(Limon, na.rm = TRUE),
    Sable          = mean(Sable, na.rm = TRUE),
    Texture        = dplyr::first(Texture),
    .groups = "drop"
  ) %>%
  as.data.frame()

rownames(meta_df) <- meta_df$Site_ID
rownames(meta_df) <- meta_df$Site_ID

# -------- trait_df poolé : moyenne des traits par site
trait_df <- traits2 %>%
  group_by(Site_ID) %>%
  summarise(
    across(all_of(num_cols), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  as.data.frame()

rownames(trait_df) <- trait_df$Site_ID
trait_df$Site_ID <- NULL

# harmonisation
meta_df <- meta_df[rownames(trait_df), , drop = FALSE]

cat("Nb sites dans trait_df :", nrow(trait_df), "\n")
cat("Nb colonnes de traits :", ncol(trait_df), "\n")
cat("Nb lignes dans meta_df :", nrow(meta_df), "\n")
cat("Nb colonnes metadata :", ncol(meta_df), "\n")

stopifnot(identical(rownames(trait_df), rownames(meta_df)))

# -----------------------------
# 6) Imputation simple + scaling
# -----------------------------
trait_imp <- trait_df %>%
  mutate(across(everything(), ~ ifelse(is.na(.x), median(.x, na.rm = TRUE), .x)))

trait_scaled <- scale(trait_imp)
trait_scaled <- as.data.frame(trait_scaled)
rownames(trait_scaled) <- rownames(trait_imp)

# =========================================================
# FIGURE 1 — Heatmap des profils de traits par site
# =========================================================

# colonnes à annoter
ann_cols <- c("Annee", "Secteur", "Lone", "Site", "PH_sediment", "Taux_MO", "Temperature", "Typologie")
ann_cols <- ann_cols[ann_cols %in% colnames(meta_df)]

annotation_df <- NULL
if (length(ann_cols) > 0) {
  annotation_df <- meta_df[, ann_cols, drop = FALSE]
  rownames(annotation_df) <- rownames(meta_df)
}

# -----------------------------
# Palettes cohérentes
# -----------------------------

# couleurs "mères" par secteur
sector_anchors <- list(
  "Brégnier-Cordon"     = c("#08306b", "#6baed6"),  # bleus
  "Donzere-Mondragon"   = c("#00441b", "#74c476"),  # verts
  "Péage-de-Roussillon" = c("#7f2704", "#fd8d3c"),  # oranges
  "Pierre-Bénite"       = c("#4a1486", "#bcbddc")   # violets
)

# couleur simple par secteur
secteur_colors <- c(
  "Brégnier-Cordon"     = "#084594",
  "Donzere-Mondragon"   = "#006d2c",
  "Péage-de-Roussillon" = "#fd8d3c",
  "Pierre-Bénite"       = "#6a51a3"
)

# palette Lone : dégradé à l'intérieur de chaque secteur
final_lone_palette <- c()

if (all(c("Secteur", "Lone") %in% colnames(meta_df))) {
  for (sec in sort(unique(as.character(meta_df$Secteur)))) {
    lones_sec <- unique(as.character(meta_df$Lone[meta_df$Secteur == sec]))
    lones_sec <- lones_sec[!is.na(lones_sec)]
    n <- length(lones_sec)
    
    if (n > 0 && sec %in% names(sector_anchors)) {
      ramp <- colorRampPalette(sector_anchors[[sec]])(n)
      names(ramp) <- lones_sec
      final_lone_palette <- c(final_lone_palette, ramp)
    }
  }
}

# Typologie : couleurs plus contrastées et écologiquement lisibles
typology_colors <- c(
  "Eupotamon"     = "#1b9e77",  # vert/bleu
  "Parapotamon"   = "#d95f02",  # orange
  "Plesiopotamon" = "#7570b3"   # violet
)

# année
annee_colors <- c(
  "2024" = "#252525",
  "2025" = "#d9d9d9"
)

# palette pour pH_sediment continue (laisser pheatmap gérer si numérique)
annotation_colors <- list()

if ("Secteur" %in% colnames(annotation_df)) {
  annotation_colors$Secteur <- secteur_colors[names(secteur_colors) %in% unique(annotation_df$Secteur)]
}

if ("Lone" %in% colnames(annotation_df)) {
  annotation_colors$Lone <- final_lone_palette[names(final_lone_palette) %in% unique(annotation_df$Lone)]
}

if ("Typologie" %in% colnames(annotation_df)) {
  annotation_colors$Typologie <- typology_colors[names(typology_colors) %in% unique(annotation_df$Typologie)]
}

if ("Annee" %in% colnames(annotation_df)) {
  annotation_colors$Annee <- annee_colors[names(annee_colors) %in% unique(as.character(annotation_df$Annee))]
}

# heatmap
pheatmap::pheatmap(
  mat = as.matrix(trait_scaled),
  scale = "none",
  clustering_method = "ward.D2",
  show_rownames = FALSE,
  fontsize_col = 8,
  annotation_row = annotation_df,
  annotation_colors = annotation_colors,
  main = "Profils fonctionnels standardisés par site",
  color = colorRampPalette(c("#313695", "#f7f7f7", "#a50026"))(100),
  border_color = NA,
  filename = file.path(outdir, "Fig1_heatmap_traits_sites.pdf"),
  width = 13,
  height = 10
)

# =========================================================
# FIGURE 2 — PCA des sites avec palette cohérente
# =========================================================

# =========================================================
# FIGURE 2 — PCA des sites avec la même symbologie
# =========================================================


# -----------------------------
# 5) Garder les réplicats séparés
# -----------------------------
# Colonnes de traits = toutes les colonnes du fichier traits sauf l'identifiant sample
num_cols <- colnames(traits)
num_cols <- setdiff(num_cols, "samples")

# forcer les colonnes de traits en numérique
traits2[, num_cols] <- lapply(traits2[, num_cols, drop = FALSE], as.numeric)

# créer un Site_ID seulement comme information, sans pooling
if (!"Site_ID" %in% colnames(traits2)) {
  traits2 <- traits2 %>%
    mutate(Site_ID = paste(Annee, Secteur, Lone, Site, sep = "__"))
}

# Colonnes metadata quantitatives à convertir en numérique
meta_num_cols <- c(
  "Latitude", "Longitude", "PH_eau", "PH_sediment", "Temperature",
  "Cond", "O2_conc", "O2.", "Prof", "Taux_MO", "Teneur_globale",
  "Argile", "Limon", "Sable"
)

meta_num_cols <- intersect(meta_num_cols, colnames(traits2))

# fonction robuste de conversion
to_num <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA", "NaN", "VERIFIE")] <- NA
  x <- gsub(",", ".", x, fixed = TRUE)
  suppressWarnings(as.numeric(x))
}

traits2[, meta_num_cols] <- lapply(traits2[, meta_num_cols, drop = FALSE], to_num)

# -------- meta_df : une ligne par sample / réplicat
meta_df <- traits2 %>%
  dplyr::select(
    samples, Site_ID,
    any_of(c(
      "Annee", "Secteur", "Lone", "Site", "Typologie", "Date",
      "Latitude", "Longitude", "PH_eau", "PH_sediment", "Temperature",
      "Cond", "O2_conc", "O2.", "Prof", "Taux_MO", "Teneur_globale",
      "Argile", "Limon", "Sable", "Texture", "Replicat", "Periode"
    ))
  ) %>%
  distinct(samples, .keep_all = TRUE) %>%
  as.data.frame()

rownames(meta_df) <- meta_df$samples

# -------- trait_df : une ligne par sample / réplicat
trait_df <- traits2 %>%
  dplyr::select(samples, all_of(num_cols)) %>%
  distinct(samples, .keep_all = TRUE) %>%
  as.data.frame()

rownames(trait_df) <- trait_df$samples
trait_df$samples <- NULL

# harmonisation
meta_df <- meta_df[rownames(trait_df), , drop = FALSE]

cat("Nb samples dans trait_df :", nrow(trait_df), "\n")
cat("Nb colonnes de traits :", ncol(trait_df), "\n")
cat("Nb lignes dans meta_df :", nrow(meta_df), "\n")
cat("Nb colonnes metadata :", ncol(meta_df), "\n")

stopifnot(identical(rownames(trait_df), rownames(meta_df)))

# -----------------------------
# 6) Imputation simple + scaling
# -----------------------------
trait_imp <- trait_df %>%
  mutate(across(everything(), ~ ifelse(is.na(.x), median(.x, na.rm = TRUE), .x)))

trait_scaled <- scale(trait_imp)
trait_scaled <- as.data.frame(trait_scaled)
rownames(trait_scaled) <- rownames(trait_imp)


# =========================================================
# FIGURE 2 — PCA des samples avec symbologie cohérente
# =========================================================

res_pca <- FactoMineR::PCA(trait_scaled, graph = FALSE)

# coordonnées PCA
pca_ind <- as.data.frame(res_pca$ind$coord)
pca_ind$samples <- rownames(pca_ind)

# vérifier que les IDs existent bien
cat("Exemples rownames PCA :\n")
print(head(rownames(pca_ind), 10))

cat("\nExemples samples meta_df :\n")
print(head(meta_df$samples, 10))

cat("\nNombre d'IDs communs PCA/meta : ",
    sum(pca_ind$samples %in% meta_df$samples), "/", nrow(pca_ind), "\n")

# jointure propre
pca_ind <- pca_ind %>%
  left_join(meta_df, by = "samples")

# variance expliquée
var_exp1 <- round(res_pca$eig[1, 2], 1)
var_exp2 <- round(res_pca$eig[2, 2], 1)

# ---------------------------------------------------------
# Nettoyage
# ---------------------------------------------------------
clean_chr <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x == ""] <- NA
  x
}

pca_ind <- pca_ind %>%
  mutate(
    Secteur   = clean_chr(Secteur),
    Lone      = clean_chr(Lone),
    Typologie = clean_chr(Typologie)
  )

# harmonisation de quelques libellés
pca_ind$Secteur <- dplyr::recode(
  pca_ind$Secteur,
  "Donzère-Mondragon" = "Donzere-Mondragon"
)

pca_ind$Typologie <- dplyr::recode(
  pca_ind$Typologie,
  "Plésiopotamon" = "Plesiopotamon",
  "plesiopotamon" = "Plesiopotamon",
  "parapotamon"   = "Parapotamon",
  "eupotamon"     = "Eupotamon"
)

# garder seulement les lignes complètes pour le plot
pca_plot <- pca_ind %>%
  filter(
    !is.na(Dim.1),
    !is.na(Dim.2),
    !is.na(Secteur),
    !is.na(Lone),
    !is.na(Typologie)
  )

cat("\nNb lignes retenues pour le plot :", nrow(pca_plot), "\n")

# ---------------------------------------------------------
# Symbologie
# ---------------------------------------------------------
shape_vals <- c(
  "Eupotamon"     = 16,
  "Parapotamon"   = 17,
  "Plesiopotamon" = 15
)

# restreindre les palettes aux niveaux présents
secteur_colors_plot <- secteur_colors[names(secteur_colors) %in% unique(pca_plot$Secteur)]
shape_vals_plot     <- shape_vals[names(shape_vals) %in% unique(pca_plot$Typologie)]
lone_palette_plot   <- final_lone_palette[names(final_lone_palette) %in% unique(pca_plot$Lone)]

cat("\nSecteurs retenus :\n")
print(sort(unique(pca_plot$Secteur)))

cat("\nLônes retenues :\n")
print(sort(unique(pca_plot$Lone)))

cat("\nTypologies retenues :\n")
print(sort(unique(pca_plot$Typologie)))

# ---------------------------------------------------------
# Plot
# ---------------------------------------------------------
p_pca <- ggplot(pca_plot, aes(x = Dim.1, y = Dim.2)) +
  stat_ellipse(
    aes(group = Secteur, fill = Secteur),
    geom = "polygon",
    color = NA,
    alpha = 0.12,
    level = 0.80,
    show.legend = FALSE
  ) +
  stat_ellipse(
    aes(group = Secteur),
    color = "grey50",
    linewidth = 0.5,
    level = 0.80,
    show.legend = FALSE
  ) +
  geom_point(
    aes(color = Lone, shape = Typologie),
    size = 4,
    alpha = 0.9,
    stroke = 1
  ) +
  scale_color_manual(
    values = lone_palette_plot,
    name = "Lône",
    drop = FALSE
  ) +
  scale_fill_manual(
    values = secteur_colors_plot,
    drop = FALSE
  ) +
  scale_shape_manual(
    values = shape_vals_plot,
    name = "Typologie",
    drop = FALSE
  ) +
  labs(
    title = "PCA des profils fonctionnels BactoTraits par sample",
    subtitle = "Ellipses = secteurs ; couleurs = lônes ; formes = typologies",
    x = paste0("PC1 (", var_exp1, " %)"),
    y = paste0("PC2 (", var_exp2, " %)")
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(face = "bold", size = 18),
    plot.subtitle = element_text(size = 12, colour = "grey35"),
    axis.title = element_text(face = "bold", size = 14),
    axis.text = element_text(size = 12, colour = "black"),
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10),
    legend.position = "right"
  ) +
  guides(
    shape = guide_legend(order = 1),
    color = guide_legend(order = 2)
  )

print(p_pca)

# sauvegarde
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

ggsave(
  filename = file.path(outdir, "Fig2_PCA_samples_pretty.pdf"),
  plot = p_pca,
  width = 11,
  height = 8
)

# =========================================================
# FIGURE 3 — Traits les plus structurants dans la PCA
# =========================================================
var_coord <- as.data.frame(res_pca$var$coord) %>%
  rownames_to_column("Trait")

var_contrib <- as.data.frame(res_pca$var$contrib) %>%
  rownames_to_column("Trait") %>%
  mutate(Contribution12 = Dim.1 + Dim.2)

top_traits <- var_contrib %>%
  arrange(desc(Contribution12)) %>%
  slice(1:25) %>%
  pull(Trait)

var_plot <- var_coord %>%
  filter(Trait %in% top_traits)

p_var <- ggplot(var_plot, aes(x = Dim.1, y = Dim.2, label = Trait)) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey70") +
  geom_vline(xintercept = 0, linetype = 2, color = "grey70") +
  geom_point(size = 2) +
  ggrepel::geom_text_repel(size = 3, max.overlaps = Inf) +
  theme_bw() +
  labs(
    title = "Traits les plus contributifs à la PCA",
    x = paste0("PC1 (", var_exp1, " %)"),
    y = paste0("PC2 (", var_exp2, " %)")
  )

ggsave(file.path(outdir, "Fig3_PCA_traits.pdf"), p_var, width = 11, height = 9)

# =========================================================
# FIGURE 4 — Heatmap des moyennes par Lone
# =========================================================
group_var <- "Lone"

if (group_var %in% colnames(meta_df)) {
  group_means <- bind_cols(meta_df[, group_var, drop = FALSE], trait_imp) %>%
    group_by(.data[[group_var]]) %>%
    summarise(across(where(is.numeric), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
  
  group_mat <- as.data.frame(group_means)
  rownames(group_mat) <- make.unique(as.character(group_mat[[group_var]]))
  group_mat[[group_var]] <- NULL
  group_mat <- as.matrix(group_mat)
  
  keep_var <- apply(group_mat, 2, function(x) is.finite(sd(x, na.rm = TRUE)) && sd(x, na.rm = TRUE) > 0)
  group_mat <- group_mat[, keep_var, drop = FALSE]
  
  if (nrow(group_mat) >= 2 && ncol(group_mat) >= 2) {
    group_mat_scaled <- scale(group_mat)
    rownames(group_mat_scaled) <- rownames(group_mat)
    
    pheatmap::pheatmap(
      mat = group_mat_scaled,
      scale = "none",
      clustering_method = "ward.D2",
      fontsize_col = 8,
      main = "Profils fonctionnels moyens par Lone",
      filename = file.path(outdir, "Fig4_heatmap_mean_traits_by_Lone.pdf"),
      width = 10,
      height = 7
    )
  }
}

# =========================================================
# FIGURE 5 — Boxplots des traits les plus variables par Lone
# =========================================================
if ("Lone" %in% colnames(meta_df)) {
  trait_var <- apply(trait_imp, 2, var, na.rm = TRUE)
  top6 <- names(sort(trait_var, decreasing = TRUE))[1:6]
  
  box_df <- bind_cols(meta_df[, "Lone", drop = FALSE], trait_imp[, top6, drop = FALSE]) %>%
    pivot_longer(cols = all_of(top6), names_to = "Trait", values_to = "Value")
  
  p_box <- ggplot(box_df, aes(x = Lone, y = Value, fill = Lone)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.8) +
    geom_jitter(width = 0.15, alpha = 0.4, size = 1) +
    facet_wrap(~ Trait, scales = "free_y", ncol = 3) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    guides(fill = "none") +
    labs(
      title = "Traits les plus variables selon les lônes",
      x = "Lone",
      y = "Valeur du trait"
    )
  
  ggsave(file.path(outdir, "Fig5_boxplots_top_traits_by_Lone.pdf"), p_box, width = 12, height = 8)
}

# =========================================================
# FIGURE 6 — Corrélation entre traits
# =========================================================
cor_mat <- cor(trait_imp, use = "pairwise.complete.obs", method = "spearman")

pheatmap::pheatmap(
  cor_mat,
  clustering_method = "ward.D2",
  fontsize_row = 6,
  fontsize_col = 6,
  main = "Corrélations entre traits",
  filename = file.path(outdir, "Fig6_trait_correlation_heatmap.pdf"),
  width = 11,
  height = 10
)

# =========================================================
# TABLES DE SORTIE
# =========================================================
write.csv2(pca_ind, file.path(outdir, "PCA_sample_coordinates.csv"), row.names = FALSE)
write.csv2(var_contrib, file.path(outdir, "PCA_trait_contributions.csv"), row.names = FALSE)

cat("\nAnalyse terminée.\n")
cat("Résultats écrits dans :", outdir, "\n")






# =========================================================
# PCoA sur table de contingence + flèches environnementales
# =========================================================

#rm(list = ls())

# ---------------------------------------------------------
# 0) Packages
# ---------------------------------------------------------
# packages <- c(
#   "phyloseq",
#   "vegan",
#   "ape",
#   "dplyr",
#   "tibble",
#   "ggplot2",
#   "ggrepel",
#   "grid"
# )
# 
# to_install <- packages[!packages %in% installed.packages()[, "Package"]]
# if (length(to_install) > 0) install.packages(to_install)

library(phyloseq)
library(vegan)
library(ape)
library(dplyr)
library(tibble)
library(ggplot2)
library(ggrepel)
library(grid)

# ---------------------------------------------------------
# 1) Paramètres
# ---------------------------------------------------------
# TRUE = pool des réplicats au niveau Site_ID
pool_to_site <- TRUE

# méthode de distance
dist_method <- "bray"

# nombre de permutations pour envfit
nperm <- 999

# seuils pour afficher les flèches
pmax_arrow <- 0.05
r2min_arrow <- 0.10

# nombre max de flèches affichées (pour éviter un plot illisible)
max_arrows <- 20

# ---------------------------------------------------------
# 2) Lecture phyloseq
# ---------------------------------------------------------
ps

cat("Objet phyloseq chargé :\n")
print(ps)
cat("\n")

# ---------------------------------------------------------
# 3) Extraction OTU + metadata
# ---------------------------------------------------------
otu <- as(otu_table(ps), "matrix")
if (!taxa_are_rows(ps)) otu <- t(otu)

meta <- data.frame(sample_data(ps), stringsAsFactors = FALSE)
meta$Sample_ID <- sample_names(ps)
rownames(meta) <- sample_names(ps)

cat("Dimensions OTU :", nrow(otu), "taxa x", ncol(otu), "samples\n")
cat("Dimensions meta :", nrow(meta), "samples x", ncol(meta), "variables\n\n")

# vérification correspondance
stopifnot(identical(colnames(otu), rownames(meta)))

# ---------------------------------------------------------
# 4) Création Site_ID si besoin
# ---------------------------------------------------------
if (pool_to_site) {
  if (!"Site_ID" %in% colnames(meta)) {
    required_cols <- c("Annee", "Secteur", "Lone", "Site")
    miss_req <- setdiff(required_cols, colnames(meta))
    if (length(miss_req) > 0) {
      stop("Colonnes manquantes pour construire Site_ID : ",
           paste(miss_req, collapse = ", "))
    }
    
    meta <- meta %>%
      mutate(Site_ID = paste(Annee, Secteur, Lone, Site, sep = "__"))
  }
}

# ---------------------------------------------------------
# 5) Conversion robuste des variables environnementales
# ---------------------------------------------------------
to_num <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA", "NaN", "VERIFIE", "verifie", "unknown", "Unknown")] <- NA
  x <- gsub(",", ".", x, fixed = TRUE)
  suppressWarnings(as.numeric(x))
}

# adapte cette liste à tes vraies colonnes
env_candidates <- c(
  "PH_eau", "PH_sediment",
  "Temperature", "Cond", "O2.", "O2_percent", "O2_pct",
  "Taux_MO", "Sable",
  "CWM_Gram_positive", "CWM_Cell_length", "CWM_Cell_width", "CWM_Cell_shape_rod", "CWM_Motility", "CWM_Pigment", "CWM_Temperature_pref",
"CWM_PH_pref", "CWM_Spore", "CWM_Halophily", "CWM_Oxygen", "CWM_Energy_source", "CWM_Electron_donor",  
"CWM_Carbon_source",    "CWM_Biosafety",        "CWM_GC",              
"CWM_Copy16S",          "CWM_Genome_size"
)

env_cols <- intersect(env_candidates, colnames(meta))

if (length(env_cols) == 0) {
  stop("Aucune variable environnementale candidate trouvée dans sample_data(ps).")
}

meta[, env_cols] <- lapply(meta[, env_cols, drop = FALSE], to_num)

cat("Variables environnementales trouvées :\n")
print(env_cols)
cat("\n")

# ---------------------------------------------------------
# 6) Pooling éventuel au niveau site
# ---------------------------------------------------------
if (pool_to_site) {
  
  # -------- OTU poolé : somme des abondances par site
  site_index <- split(seq_len(ncol(otu)), meta$Site_ID)
  
  otu_pool <- sapply(site_index, function(idx) rowSums(otu[, idx, drop = FALSE]))
  otu_pool <- as.matrix(otu_pool)
  
  # -------- metadata poolée : 1 ligne / site
  # variables qualitatives = first()
  # variables quantitatives = mean()
  meta_pool <- meta %>%
    group_by(Site_ID) %>%
    summarise(
      n_samples = dplyr::n(),
      Annee     = dplyr::first(Annee),
      Secteur   = dplyr::first(Secteur),
      Lone      = dplyr::first(Lone),
      Site      = dplyr::first(Site),
      Typologie = dplyr::first(Typologie),
      across(all_of(env_cols), ~ mean(.x, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    as.data.frame()
  
  rownames(meta_pool) <- meta_pool$Site_ID
  
  otu_use  <- otu_pool
  meta_use <- meta_pool
  
} else {
  
  otu_use  <- otu
  meta_use <- meta
  rownames(meta_use) <- meta_use$Sample_ID
}

cat("Après pooling :\n")
cat("- OTU  :", nrow(otu_use), "taxa x", ncol(otu_use), ifelse(pool_to_site, "sites", "samples"), "\n")
cat("- META :", nrow(meta_use), "lignes x", ncol(meta_use), "colonnes\n\n")

# ---------------------------------------------------------
# 7) Matrice communauté samples x taxa
# ---------------------------------------------------------
comm <- t(otu_use)
comm <- t(otu)

meta_use <- meta
# retirer otu# retirer taxons absents partout
keep_taxa <- colSums(comm, na.rm = TRUE) > 0
comm <- comm[, keep_taxa, drop = FALSE]

cat("Matrice communauté finale :", nrow(comm), "sites/samples x", ncol(comm), "taxa\n\n")

# diagnostic profondeur
depths <- rowSums(comm)
cat("Résumé profondeur de séquençage :\n")
print(summary(depths))
cat("\n")

# ---------------------------------------------------------
# 8) Distance Bray-Curtis + PCoA
# ---------------------------------------------------------
dist_obj <- vegan::vegdist(comm, method = dist_method)

pcoa <- ape::pcoa(dist_obj)

site_scores <- as.data.frame(pcoa$vectors[, 1:2, drop = FALSE])
colnames(site_scores) <- c("Axis1", "Axis2")
site_scores$ID <- rownames(site_scores)

var_exp1 <- round(pcoa$values$Relative_eig[1] * 100, 1)
var_exp2 <- round(pcoa$values$Relative_eig[2] * 100, 1)

cat("Variance expliquée :\n")
cat("- Axe 1 :", var_exp1, "%\n")
cat("- Axe 2 :", var_exp2, "%\n\n")

# ---------------------------------------------------------
# 9) Préparation des variables environnementales pour envfit
# ---------------------------------------------------------
env_df <- meta_use %>%
  select(any_of(env_cols)) %>%
  as.data.frame()

# enlever variables sans variance ou trop de NA
keep_env <- sapply(env_df, function(x) {
  sum(!is.na(x)) >= 3 && is.finite(sd(x, na.rm = TRUE)) && sd(x, na.rm = TRUE) > 0
})

env_df <- env_df[, keep_env, drop = FALSE]

cat("Variables environnementales gardées pour envfit :\n")
print(colnames(env_df))
cat("\n")

if (ncol(env_df) == 0) {
  stop("Aucune variable environnementale exploitable après filtrage.")
}

# imputation médiane simple pour envfit
env_imp <- env_df
for (j in seq_len(ncol(env_imp))) {
  medj <- median(env_imp[[j]], na.rm = TRUE)
  env_imp[[j]][is.na(env_imp[[j]])] <- medj
}

# ---------------------------------------------------------
# 10) Envfit
# ---------------------------------------------------------
fit <- vegan::envfit(
  site_scores[, c("Axis1", "Axis2")],
  env_imp,
  permutations = nperm
)

vec <- as.data.frame(scores(fit, display = "vectors"))
vec$Variable <- rownames(vec)

fit_tab <- data.frame(
  Variable = names(fit$vectors$r),
  r2       = unname(fit$vectors$r),
  pval     = unname(fit$vectors$pvals),
  stringsAsFactors = FALSE
)

vec <- vec %>%
  left_join(fit_tab, by = "Variable") %>%
  arrange(pval, desc(r2))

cat("Résumé envfit :\n")
print(head(vec, 20))
cat("\n")

write.csv2(vec, file.path(outdir, "PCoA_envfit_vectors_all.csv"), row.names = FALSE)

# flèches retenues
vec_plot <- vec %>%
  filter(pval <= pmax_arrow, r2 >= r2min_arrow) %>%
  slice_head(n = max_arrows)

cat("Variables retenues pour affichage des flèches :\n")
print(vec_plot[, c("Variable", "r2", "pval")])
cat("\n")

# ---------------------------------------------------------
# 11) Données de plot
# ---------------------------------------------------------
plot_df <- site_scores %>%
  left_join(
    meta_use %>% rownames_to_column("ID"),
    by = "ID"
  )

# centroïdes par lone si dispo
centroids <- NULL
if (all(c("Secteur", "Lone", "Typologie") %in% colnames(plot_df))) {
  centroids <- plot_df %>%
    group_by(Secteur, Lone, Typologie) %>%
    summarise(
      Axis1 = mean(Axis1, na.rm = TRUE),
      Axis2 = mean(Axis2, na.rm = TRUE),
      .groups = "drop"
    )
}

# ---------------------------------------------------------
# 12) Palette cohérente
# ---------------------------------------------------------
sector_anchors <- list(
  "Brégnier-Cordon"     = c("#08306b", "#6baed6"),
  "Donzere-Mondragon"   = c("#00441b", "#74c476"),
  "Péage-de-Roussillon" = c("#7f2704", "#fd8d3c"),
  "Pierre-Bénite"       = c("#4a1486", "#bcbddc")
)

secteur_colors <- c(
  "Brégnier-Cordon"     = "#084594",
  "Donzere-Mondragon"   = "#006d2c",
  "Péage-de-Roussillon" = "#fd8d3c",
  "Pierre-Bénite"       = "#6a51a3"
)

final_lone_palette <- c()
if (all(c("Secteur", "Lone") %in% colnames(plot_df))) {
  for (sec in sort(unique(as.character(plot_df$Secteur)))) {
    lones_sec <- unique(as.character(plot_df$Lone[plot_df$Secteur == sec]))
    lones_sec <- lones_sec[!is.na(lones_sec)]
    n <- length(lones_sec)
    
    if (n > 0 && sec %in% names(sector_anchors)) {
      ramp <- colorRampPalette(sector_anchors[[sec]])(n)
      names(ramp) <- lones_sec
      final_lone_palette <- c(final_lone_palette, ramp)
    }
  }
}

shape_vals <- c(
  "Eupotamon"     = 16,
  "Parapotamon"   = 17,
  "Plesiopotamon" = 15
)

# ---------------------------------------------------------
# 13) Mise à l’échelle des flèches
# ---------------------------------------------------------
if (nrow(vec_plot) > 0) {
  mult <- min(
    (max(plot_df$Axis1, na.rm = TRUE) - min(plot_df$Axis1, na.rm = TRUE)) /
      (max(vec_plot$Axis1, na.rm = TRUE) - min(vec_plot$Axis1, na.rm = TRUE)),
    (max(plot_df$Axis2, na.rm = TRUE) - min(plot_df$Axis2, na.rm = TRUE)) /
      (max(vec_plot$Axis2, na.rm = TRUE) - min(vec_plot$Axis2, na.rm = TRUE))
  ) * 0.7
  
  vec_plot$Axis1_plot <- vec_plot$Axis1 * mult
  vec_plot$Axis2_plot <- vec_plot$Axis2 * mult
}

# ---------------------------------------------------------
# 14) Plot PCoA
# ---------------------------------------------------------
p <- ggplot(plot_df, aes(x = Axis1, y = Axis2, color = Lone)) +
  
  geom_hline(yintercept = 0, linetype = 2, color = "grey85") +
  geom_vline(xintercept = 0, linetype = 2, color = "grey85") +
  
  stat_ellipse(
    aes(group = Secteur, fill = Secteur),
    geom = "polygon",
    color = NA,
    alpha = 0.12,
    level = 0.80,
    show.legend = FALSE
  ) +
  
  stat_ellipse(
    aes(group = Secteur),
    color = "grey60",
    linewidth = 0.5,
    level = 0.80,
    show.legend = FALSE
  ) +
  
  geom_point(aes(shape = Typologie), size = 4, alpha = 0.9, stroke = 1) +
  
  theme_classic() +
  theme(
    plot.title = element_text(face = "bold", size = 18),
    plot.subtitle = element_text(size = 11, colour = "grey35"),
    axis.title = element_text(face = "bold", size = 14),
    axis.text = element_text(size = 12, colour = "black"),
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10),
    legend.position = "right"
  ) +
  labs(
    title = "PCoA Bray-Curtis des communautés microbiennes",
    subtitle = paste0(
      "Ordination sur la table de contingence ; flèches = variables environnementales (envfit)\n",
      "Variables affichées : p ≤ ", pmax_arrow, " et R² ≥ ", r2min_arrow
    ),
    x = paste0("PCoA1 (", var_exp1, " %)"),
    y = paste0("PCoA2 (", var_exp2, " %)")
  )

if ("Lone" %in% colnames(plot_df) && length(final_lone_palette) > 0) {
  p <- p + scale_color_manual(values = final_lone_palette, name = "Lône")
}

if ("Secteur" %in% colnames(plot_df)) {
  p <- p + scale_fill_manual(values = secteur_colors)
}

if ("Typologie" %in% colnames(plot_df)) {
  present_shapes <- intersect(unique(as.character(plot_df$Typologie)), names(shape_vals))
  if (length(present_shapes) > 0) {
    p <- p + scale_shape_manual(values = shape_vals[present_shapes], name = "Typologie")
  }
}

if (!is.null(centroids) && nrow(centroids) > 0) {
  p <- p +
    geom_label_repel(
      data = centroids,
      aes(x = Axis1, y = Axis2, label = Lone),
      inherit.aes = FALSE,
      color = "black",
      fill = "white",
      fontface = "bold",
      size = 3.3,
      label.size = 0.25,
      box.padding = 0.4,
      point.padding = 0.25,
      segment.color = "grey50"
    )
}

if (nrow(vec_plot) > 0) {
  p <- p +
    geom_segment(
      data = vec_plot,
      aes(x = 0, y = 0, xend = Axis1_plot, yend = Axis2_plot),
      inherit.aes = FALSE,
      arrow = arrow(length = unit(0.20, "cm")),
      linewidth = 0.6,
      color = "black"
    ) +
    geom_text_repel(
      data = vec_plot,
      aes(x = Axis1_plot, y = Axis2_plot, label = Variable),
      inherit.aes = FALSE,
      size = 3.2,
      color = "black",
      box.padding = 0.3,
      point.padding = 0.2,
      min.segment.length = 0,
      segment.color = "grey50"
    )
}

print(p)
p

# ---------------------------------------------------------
# 15) Sauvegardes
# ---------------------------------------------------------
ggsave(
  file.path(outdir, "Fig_PCoA_OTU_envfit.pdf"),
  p,
  width = 12,
  height = 9
)

ggsave(
  file.path(outdir, "Fig_PCoA_OTU_envfit.png"),
  p,
  width = 12,
  height = 9,
  dpi = 300
)

write.csv2(plot_df, file.path(outdir, "PCoA_scores_sites.csv"), row.names = FALSE)
write.csv2(vec, file.path(outdir, "PCoA_envfit_summary.csv"), row.names = FALSE)

cat("Analyse terminée.\n")
cat("Résultats écrits dans :\n", outdir, "\n")




