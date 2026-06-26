## Composition générale

# Exemple : composition au Phylum par Lône,
# avec séparation Secteur × Typologie

library(phyloseq)
library(dplyr)
library(tidyr)
library(ggplot2)
library(forcats)
library(viridisLite)

ps <- readRDS("D:/RhonEco_MicroBiome/Results/9_TraitPredict/Dada2_Cluster97/PS_DADA2_CWM.rds")

sample_data(ps)$Annee <- as.factor(sample_data(ps)$Annee)
sample_data(ps)$Typologie <- as.factor(sample_data(ps)$Typologie)
sample_data(ps)$Secteur <- as.factor(sample_data(ps)$Secteur)
sample_data(ps)$Lone <- as.factor(sample_data(ps)$Lone)
sample_data(ps)$Site <- as.factor(sample_data(ps)$Site)

# =========================================================
# COMPOSITION (niveau Phylum) — Lône 2024 vs 2025
# Tri : Secteur puis Typologie puis Lône
# =========================================================

cat("\n=== COMPOSITION PHYLUM PAR LONE ===\n")

outdir <- "D:/RhonEco_MicroBiome/Results/Compo"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

tt <- as.data.frame(tax_table(ps))

phylum_vec <- as.character(tt$Phylum)
phylum_vec[is.na(phylum_vec) | phylum_vec == ""] <- "Unclassified"
names(phylum_vec) <- rownames(tt)

otu_tax_samp <- as(otu_table(ps), "matrix")
if (!taxa_are_rows(ps)) otu_tax_samp <- t(otu_tax_samp)

phylum_mat <- rowsum(otu_tax_samp, group = phylum_vec)

meta <- data.frame(sample_data(ps))
meta$Sample_ID <- rownames(meta)

phylum_rel <- sweep(phylum_mat, 2, colSums(phylum_mat), "/")
phylum_rel[is.na(phylum_rel)] <- 0

# ---------------------------------------------------------
# Moyenne par Lône × Année
# ---------------------------------------------------------

meta_ord <- meta[colnames(phylum_rel), ]

group_id <- paste(
  meta_ord$Secteur,
  meta_ord$Typologie,
  meta_ord$Lone,
  meta_ord$Annee,
  sep = "___"
)

phylum_group <- t(rowsum(t(phylum_rel), group = group_id))
group_n <- as.numeric(table(group_id)[colnames(phylum_group)])
phylum_group <- sweep(phylum_group, 2, group_n, "/")

group_info <- do.call(rbind, strsplit(colnames(phylum_group), "___")) |> 
  as.data.frame()

colnames(group_info) <- c("Secteur", "Typologie", "Lone", "Annee")
group_info$group_id <- colnames(phylum_group)

# ---------------------------------------------------------
# Top N + Other
# ---------------------------------------------------------

top_n_phylum <- 15

phylum_sum <- rowSums(phylum_group)
top_phylum <- names(sort(phylum_sum, decreasing = TRUE))[seq_len(top_n_phylum)]

phylum_top <- phylum_group[top_phylum, , drop = FALSE]

rest <- setdiff(rownames(phylum_group), top_phylum)
if (length(rest) > 0) {
  phylum_top <- rbind(
    phylum_top,
    Other = colSums(phylum_group[rest, , drop = FALSE])
  )
}

# ---------------------------------------------------------
# Ordre : Secteur puis Typologie puis Lône puis Année
# ---------------------------------------------------------

typo_order <- c("Eupotamon", "Parapotamon", "Plesiopotamon")

group_info$Typologie <- factor(group_info$Typologie, levels = typo_order)

ord <- order(
  group_info$Secteur,
  group_info$Typologie,
  group_info$Lone,
  group_info$Annee
)

group_info <- group_info[ord, ]
phylum_top <- phylum_top[, group_info$group_id, drop = FALSE]

labels_bar <- paste0(group_info$Lone, "\n", group_info$Annee)

# ---------------------------------------------------------
# Couleurs + sauvegarde PNG
# ---------------------------------------------------------

pal <- grDevices::hcl.colors(nrow(phylum_top), palette = "Spectral")

# ---------------------------------------------------------
# Position des séparations et titres
# ---------------------------------------------------------

sector_id <- as.character(group_info$Secteur)
typo_id   <- as.character(group_info$Typologie)

sector_rle <- rle(sector_id)
sector_end <- cumsum(sector_rle$lengths)
sector_start <- c(1, head(sector_end, -1) + 1)

typo_rle <- rle(paste(sector_id, typo_id, sep = "___"))
typo_end <- cumsum(typo_rle$lengths)
typo_start <- c(1, head(typo_end, -1) + 1)

# Labels : Lône et année sur la même ligne verticale
labels_bar <- paste(group_info$Lone, group_info$Annee)

# ---------------------------------------------------------
# Sauvegarde PNG améliorée
# ---------------------------------------------------------

png(
  filename = file.path(outdir, "Composition_Phylum_Lone_2024_2025_tri_typologie_annotated.png"),
  width = 5200,
  height = 2400,
  res = 300
)

par(
  mar = c(12, 5, 8, 16),
  xpd = NA
)

bp <- barplot(
  phylum_top,
  col = pal,
  border = NA,
  las = 2,
  names.arg = labels_bar,
  cex.names = 0.62,
  main = "Composition (Phylum) par Lône — 2024 vs 2025",
  ylab = "Abondance relative totale",
  ylim = c(0, 1),
  space = 0.35
)

# ---------------------------------------------------------
# Lignes verticales entre typologies et secteurs
# ---------------------------------------------------------

# Fines lignes entre typologies dans chaque secteur
for (i in typo_end[-length(typo_end)]) {
  if (sector_id[i] == sector_id[i + 1]) {
    abline(
      v = mean(c(bp[i], bp[i + 1])),
      lty = 3,
      lwd = 1,
      col = "grey55"
    )
  }
}

# Lignes plus épaisses entre secteurs
for (i in sector_end[-length(sector_end)]) {
  abline(
    v = mean(c(bp[i], bp[i + 1])),
    lty = 1,
    lwd = 2.2,
    col = "black"
  )
}

# ---------------------------------------------------------
# Titres des secteurs et typologies au-dessus des barplots
# ---------------------------------------------------------

# Titres des secteurs
for (k in seq_along(sector_start)) {
  mid <- mean(bp[sector_start[k]:sector_end[k]])
  text(
    x = mid,
    y = 1.15,
    labels = sector_rle$values[k],
    font = 2,
    cex = 1.05
  )
}

# Titres des typologies
typo_names <- sub(".*___", "", typo_rle$values)

for (k in seq_along(typo_start)) {
  mid <- mean(bp[typo_start[k]:typo_end[k]])
  text(
    x = mid,
    y = 1.07,
    labels = typo_names[k],
    font = 2,
    cex = 0.75
  )
}

# Sous-titre
mtext(
  "Tri : Secteur → Typologie → Lône → Année",
  side = 3,
  line = 4.5,
  cex = 0.85
)

# ---------------------------------------------------------
# Légende
# ---------------------------------------------------------

legend(
  "right",
  inset = c(-0.20, 0),
  legend = rownames(phylum_top),
  fill = pal,
  cex = 0.68,
  bty = "n",
  title = "Phylum"
)

dev.off()





# ---------------------------------------------------------
# Ordre fixe des lônes, commun à 2024 et 2025
# ---------------------------------------------------------

typo_order <- c("Eupotamon", "Parapotamon", "Plesiopotamon")

layout_info <- group_info %>%
  mutate(
    Typologie = factor(Typologie, levels = typo_order),
    Annee = as.character(Annee)
  ) %>%
  distinct(Secteur, Typologie, Lone) %>%
  arrange(Secteur, Typologie, Lone) %>%
  mutate(
    layout_id = paste(Secteur, Typologie, Lone, sep = "___")
  )

# ---------------------------------------------------------
# Fonction de plot propre avec emplacements fixes
# ---------------------------------------------------------

plot_year <- function(year_plot) {
  
  year_plot <- as.character(year_plot)
  
  info_y <- layout_info %>%
    mutate(
      Annee = year_plot,
      group_id = paste(Secteur, Typologie, Lone, Annee, sep = "___")
    )
  
  # matrice vide avec toutes les positions
  mat_y <- matrix(
    0,
    nrow = nrow(phylum_top),
    ncol = nrow(info_y),
    dimnames = list(rownames(phylum_top), info_y$layout_id)
  )
  
  # remplir uniquement les lônes présentes cette année-là
  present_cols <- intersect(info_y$group_id, colnames(phylum_top))
  
  if (length(present_cols) > 0) {
    idx_layout <- match(
      present_cols,
      info_y$group_id
    )
    
    mat_y[, idx_layout] <- phylum_top[, present_cols, drop = FALSE]
  }
  
  sector_id <- as.character(info_y$Secteur)
  typo_id   <- as.character(info_y$Typologie)
  
  sector_rle <- rle(sector_id)
  sector_end <- cumsum(sector_rle$lengths)
  sector_start <- c(1, head(sector_end, -1) + 1)
  
  typo_rle <- rle(paste(sector_id, typo_id, sep = "___"))
  typo_end <- cumsum(typo_rle$lengths)
  typo_start <- c(1, head(typo_end, -1) + 1)
  typo_names <- sub(".*___", "", typo_rle$values)
  
  labels_bar <- info_y$Lone
  
  par(mar = c(7.5, 5, 5.5, 1), xpd = NA)
  
  bp <- barplot(
    mat_y,
    col = pal[rownames(mat_y)],
    border = NA,
    las = 2,
    names.arg = labels_bar,
    cex.names = 0.62,
    ylab = "Abondance relative totale",
    ylim = c(0, 1.18),
    space = 0.35,
    main = paste0("Année ", year_plot)
  )
  
  # axe y limité visuellement à 1
  segments(par("usr")[1], 1, par("usr")[2], 1, col = "grey75", lwd = 0.8)
  
  # lignes fines entre typologies
  for (i in typo_end[-length(typo_end)]) {
    if (sector_id[i] == sector_id[i + 1]) {
      segments(
        x0 = mean(c(bp[i], bp[i + 1])),
        y0 = 0,
        x1 = mean(c(bp[i], bp[i + 1])),
        y1 = 1.02,
        lty = 3,
        lwd = 1,
        col = "grey55"
      )
    }
  }
  
  # lignes épaisses entre secteurs
  for (i in sector_end[-length(sector_end)]) {
    segments(
      x0 = mean(c(bp[i], bp[i + 1])),
      y0 = 0,
      x1 = mean(c(bp[i], bp[i + 1])),
      y1 = 1.08,
      lty = 1,
      lwd = 2.2,
      col = "black"
    )
  }
  
  # noms des secteurs
  for (k in seq_along(sector_start)) {
    mid <- mean(bp[sector_start[k]:sector_end[k]])
    text(
      x = mid,
      y = 1.14,
      labels = sector_rle$values[k],
      font = 2,
      cex = 1
    )
  }
  
  # noms des typologies
  for (k in seq_along(typo_start)) {
    mid <- mean(bp[typo_start[k]:typo_end[k]])
    text(
      x = mid,
      y = 1.065,
      labels = typo_names[k],
      font = 2,
      cex = 0.72
    )
  }
  
  box()
}

# ---------------------------------------------------------
# Sauvegarde PNG : 2024 au-dessus, 2025 en dessous
# ---------------------------------------------------------

png(
  filename = file.path(outdir, "Composition_Phylum_Lones_2024_2025_facette_sans_PierreBenite_ordre_fixe.png"),
  width = 5400,
  height = 3000,
  res = 300
)

layout(
  matrix(c(1, 3,
           2, 3), nrow = 2, byrow = TRUE),
  widths = c(5.5, 1.2),
  heights = c(1, 1)
)

par(oma = c(0, 0, 4, 0))

plot_year(2024)
plot_year(2025)

# légende unique
par(mar = c(0, 0, 0, 0))
plot.new()

legend(
  "center",
  legend = rownames(phylum_top),
  fill = pal[rownames(phylum_top)],
  cex = 0.75,
  bty = "n",
  title = "Phylum"
)

mtext(
  "Composition (Phylum) par Lône — 2024 vs 2025",
  outer = TRUE,
  side = 3,
  line = 1,
  font = 2,
  cex = 1.4
)

dev.off()









# =========================================================
# COMPOSITION PHYLUM — 2024 vs 2025 en deux panneaux
# Sans Pierre-Bénite
# Plot base R optimisé avec axe X fixe
# Tri : Secteur → Typologie → Lône
# =========================================================

library(phyloseq)
library(dplyr)
library(stringr)

outdir <- "D:/RhonEco_MicroBiome/Results/Compo"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------
# 1) Extraction taxonomie et abondances
# ---------------------------------------------------------

tt <- as.data.frame(tax_table(ps))

phylum_vec <- as.character(tt$Phylum)
phylum_vec[is.na(phylum_vec) | phylum_vec == ""] <- "Unclassified"
names(phylum_vec) <- rownames(tt)

otu_tax_samp <- as(otu_table(ps), "matrix")

# On veut : taxa x samples
if (!taxa_are_rows(ps)) {
  otu_tax_samp <- t(otu_tax_samp)
}

# Agrégation au phylum
phylum_mat <- rowsum(otu_tax_samp, group = phylum_vec)

# ---------------------------------------------------------
# 2) Métadonnées + retrait Pierre-Bénite
# ---------------------------------------------------------

# ---------------------------------------------------------
# 2) Métadonnées + retrait Pierre-Bénite
# Version robuste : on utilise les rownames/sample_names
# ---------------------------------------------------------

meta <- data.frame(sample_data(ps)) %>%
  mutate(
    Sample_ID_plot = rownames(.),
    Annee = as.character(Annee),
    Secteur = str_squish(as.character(Secteur)),
    Typologie = str_squish(as.character(Typologie)),
    Lone = str_squish(as.character(Lone))
  ) %>%
  filter(Secteur != "Pierre-Bénite")

# Vérification rapide
cat("Nombre de samples après retrait Pierre-Bénite :", nrow(meta), "\n")
cat("Nombre de colonnes dans phylum_mat :", ncol(phylum_mat), "\n")

missing_samples <- setdiff(meta$Sample_ID_plot, colnames(phylum_mat))

if (length(missing_samples) > 0) {
  cat("Samples absents de phylum_mat :\n")
  print(missing_samples)
  stop("Certains samples de meta ne sont pas présents dans la matrice d'abondance.")
}

# Sécuriser l'ordre des colonnes
phylum_mat <- phylum_mat[, meta$Sample_ID_plot, drop = FALSE]

# Abondances relatives par sample
phylum_rel <- sweep(phylum_mat, 2, colSums(phylum_mat), "/")
phylum_rel[is.na(phylum_rel)] <- 0

# ---------------------------------------------------------
# 3) Moyenne par Secteur × Typologie × Lône × Année
# ---------------------------------------------------------

meta_ord <- meta[match(colnames(phylum_rel), meta$Sample_ID), ]

group_id <- paste(
  meta_ord$Secteur,
  meta_ord$Typologie,
  meta_ord$Lone,
  meta_ord$Annee,
  sep = "___"
)

phylum_group <- t(rowsum(t(phylum_rel), group = group_id))

group_n <- as.numeric(table(group_id)[colnames(phylum_group)])
phylum_group <- sweep(phylum_group, 2, group_n, "/")

group_info <- do.call(rbind, strsplit(colnames(phylum_group), "___")) %>%
  as.data.frame()

colnames(group_info) <- c("Secteur", "Typologie", "Lone", "Annee")
group_info$group_id <- colnames(phylum_group)

# ---------------------------------------------------------
# 4) Top 15 phyla + Other
# ---------------------------------------------------------

top_n_phylum <- 15

phylum_sum <- rowSums(phylum_group)
top_phylum <- names(sort(phylum_sum, decreasing = TRUE))[seq_len(top_n_phylum)]

phylum_top <- phylum_group[top_phylum, , drop = FALSE]

rest <- setdiff(rownames(phylum_group), top_phylum)

if (length(rest) > 0) {
  phylum_top <- rbind(
    phylum_top,
    Other = colSums(phylum_group[rest, , drop = FALSE])
  )
}

pal <- grDevices::hcl.colors(nrow(phylum_top), palette = "Spectral")
names(pal) <- rownames(phylum_top)

# ---------------------------------------------------------
# 5) Layout fixe commun aux deux années
# ---------------------------------------------------------

typo_order <- c("Eupotamon", "Parapotamon", "Plesiopotamon")

layout_info <- meta %>%
  mutate(
    Typologie = factor(Typologie, levels = typo_order)
  ) %>%
  distinct(Secteur, Typologie, Lone) %>%
  arrange(Secteur, Typologie, Lone) %>%
  mutate(
    Position = row_number(),
    layout_id = paste(Secteur, Typologie, Lone, sep = "___")
  )

print(layout_info)

# ---------------------------------------------------------
# 6) Fonction de plot pour une année
# ---------------------------------------------------------

plot_year_fixed <- function(year_plot) {
  
  year_plot <- as.character(year_plot)
  
  info_y <- layout_info %>%
    mutate(
      Annee = year_plot,
      group_id = paste(Secteur, Typologie, Lone, Annee, sep = "___"),
      present = group_id %in% colnames(phylum_top)
    )
  
  # Matrice vide avec toutes les positions fixes
  mat_y <- matrix(
    0,
    nrow = nrow(phylum_top),
    ncol = nrow(info_y),
    dimnames = list(rownames(phylum_top), info_y$layout_id)
  )
  
  # Remplir uniquement les lônes présentes pour l'année
  present_cols <- which(info_y$present)
  
  if (length(present_cols) > 0) {
    mat_y[, present_cols] <- phylum_top[, info_y$group_id[present_cols], drop = FALSE]
  }
  
  sector_id <- as.character(info_y$Secteur)
  typo_id   <- as.character(info_y$Typologie)
  
  # Espacement : normal entre lônes, moyen entre typologies, large entre secteurs
  space_vec <- rep(0.35, nrow(info_y))
  space_vec[1] <- 0.4
  
  for (i in 2:nrow(info_y)) {
    if (sector_id[i] != sector_id[i - 1]) {
      space_vec[i] <- 1.6
    } else if (typo_id[i] != typo_id[i - 1]) {
      space_vec[i] <- 0.95
    }
  }
  
  # Groupes secteurs
  sector_rle <- rle(sector_id)
  sector_end <- cumsum(sector_rle$lengths)
  sector_start <- c(1, head(sector_end, -1) + 1)
  
  # Groupes typologies dans secteur
  typo_rle <- rle(paste(sector_id, typo_id, sep = "___"))
  typo_end <- cumsum(typo_rle$lengths)
  typo_start <- c(1, head(typo_end, -1) + 1)
  typo_names <- sub(".*___", "", typo_rle$values)
  
  par(mar = c(8.5, 5, 5.5, 1), xpd = NA)
  
  bp <- barplot(
    mat_y,
    col = pal[rownames(mat_y)],
    border = NA,
    names.arg = rep("", ncol(mat_y)),
    ylim = c(0, 1.22),
    space = space_vec,
    axes = FALSE,
    ylab = "Abondance relative totale",
    main = paste0("Année ", year_plot),
    cex.main = 1.15
  )
  
  # Axe Y propre, limité visuellement à 1
  axis(
    side = 2,
    at = seq(0, 1, by = 0.25),
    labels = seq(0, 1, by = 0.25),
    las = 1,
    cex.axis = 0.85
  )
  
  segments(
    x0 = par("usr")[1],
    y0 = 1,
    x1 = par("usr")[2],
    y1 = 1,
    col = "grey75",
    lwd = 0.8
  )
  
  # Labels des lônes en bas
  label_col <- ifelse(info_y$present, "black", "grey70")
  
  text(
    x = bp,
    y = -0.045,
    labels = info_y$Lone,
    srt = 90,
    adj = 1,
    cex = 0.62,
    col = label_col
  )
  
  # Marquer les absences
  if (any(!info_y$present)) {
    text(
      x = bp[!info_y$present],
      y = 0.08,
      labels = "abs.",
      srt = 90,
      cex = 0.55,
      col = "grey65"
    )
  }
  
  # Lignes fines entre typologies
  for (i in typo_end[-length(typo_end)]) {
    if (sector_id[i] == sector_id[i + 1]) {
      x_sep <- mean(c(bp[i], bp[i + 1]))
      segments(
        x0 = x_sep,
        y0 = 0,
        x1 = x_sep,
        y1 = 1.05,
        lty = 3,
        lwd = 1,
        col = "grey55"
      )
    }
  }
  
  # Lignes épaisses entre secteurs
  for (i in sector_end[-length(sector_end)]) {
    x_sep <- mean(c(bp[i], bp[i + 1]))
    segments(
      x0 = x_sep,
      y0 = 0,
      x1 = x_sep,
      y1 = 1.12,
      lty = 1,
      lwd = 2.3,
      col = "black"
    )
  }
  
  # Noms des secteurs
  for (k in seq_along(sector_start)) {
    mid <- mean(bp[sector_start[k]:sector_end[k]])
    text(
      x = mid,
      y = 1.18,
      labels = sector_rle$values[k],
      font = 2,
      cex = 0.95
    )
  }
  
  # Noms des typologies
  for (k in seq_along(typo_start)) {
    mid <- mean(bp[typo_start[k]:typo_end[k]])
    text(
      x = mid,
      y = 1.085,
      labels = typo_names[k],
      font = 2,
      cex = 0.68
    )
  }
  
  box()
}

# ---------------------------------------------------------
# 7) Sauvegarde PNG final
# ---------------------------------------------------------

png(
  filename = file.path(outdir, "Composition_Phylum_Lones_2024_2025_sans_PierreBenite_optimise.png"),
  width = 5400,
  height = 3200,
  res = 300
)

layout(
  matrix(
    c(1, 3,
      2, 3),
    nrow = 2,
    byrow = TRUE
  ),
  widths = c(5.5, 1.1),
  heights = c(1, 1)
)

par(oma = c(0, 0, 4, 0))

plot_year_fixed(2024)
plot_year_fixed(2025)

# Légende unique
par(mar = c(0, 0, 0, 0))
plot.new()

legend(
  "center",
  legend = rownames(phylum_top),
  fill = pal[rownames(phylum_top)],
  cex = 0.72,
  bty = "n",
  title = "Phylum"
)

mtext(
  "Composition (Phylum) par Lône — 2024 vs 2025",
  outer = TRUE,
  side = 3,
  line = 1,
  font = 2,
  cex = 1.45
)

dev.off()








# =========================================================
# COMPOSITION PHYLUM — barres jumelles 2024 / 2025
# Sans Pierre-Bénite
# Légende séparée Bacteria / Archaea
# =========================================================

library(phyloseq)
library(dplyr)
library(stringr)
library(tidyr)

outdir <- "D:/RhonEco_MicroBiome/Results/Compo"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------
# 1) Extraction taxonomie et abondances
# ---------------------------------------------------------

tt <- as.data.frame(tax_table(ps))

if (!"Kingdom" %in% colnames(tt)) {
  stop("La colonne 'Kingdom' est absente de tax_table(ps).")
}
if (!"Phylum" %in% colnames(tt)) {
  stop("La colonne 'Phylum' est absente de tax_table(ps).")
}

kingdom_vec <- as.character(tt$Kingdom)
kingdom_vec[is.na(kingdom_vec) | kingdom_vec == ""] <- "Unclassified_Kingdom"

phylum_vec <- as.character(tt$Phylum)
phylum_vec[is.na(phylum_vec) | phylum_vec == ""] <- "Unclassified"

tax_key <- paste(kingdom_vec, phylum_vec, sep = "___")
names(tax_key) <- rownames(tt)

otu_tax_samp <- as(otu_table(ps), "matrix")

# On veut : taxa x samples
if (!taxa_are_rows(ps)) {
  otu_tax_samp <- t(otu_tax_samp)
}

# Agrégation par Kingdom + Phylum
kp_mat <- rowsum(otu_tax_samp, group = tax_key)

# ---------------------------------------------------------
# 2) Métadonnées + retrait Pierre-Bénite
# ---------------------------------------------------------

meta <- data.frame(sample_data(ps)) %>%
  mutate(
    Sample_ID_plot = rownames(.),
    Annee = as.character(Annee),
    Secteur = str_squish(as.character(Secteur)),
    Typologie = str_squish(as.character(Typologie)),
    Lone = str_squish(as.character(Lone))
  ) %>%
  filter(Secteur != "Pierre-Bénite")

missing_samples <- setdiff(meta$Sample_ID_plot, colnames(kp_mat))

if (length(missing_samples) > 0) {
  print(missing_samples)
  stop("Certains samples des métadonnées sont absents de la matrice d'abondance.")
}

kp_mat <- kp_mat[, meta$Sample_ID_plot, drop = FALSE]

# Abondance relative par sample
kp_rel <- sweep(kp_mat, 2, colSums(kp_mat), "/")
kp_rel[is.na(kp_rel)] <- 0

# ---------------------------------------------------------
# 3) Moyenne par Secteur × Typologie × Lône × Année
# ---------------------------------------------------------

meta_ord <- meta[match(colnames(kp_rel), meta$Sample_ID_plot), ]

group_id <- paste(
  meta_ord$Secteur,
  meta_ord$Typologie,
  meta_ord$Lone,
  meta_ord$Annee,
  sep = "___"
)

kp_group <- t(rowsum(t(kp_rel), group = group_id))

group_n <- as.numeric(table(group_id)[colnames(kp_group)])
kp_group <- sweep(kp_group, 2, group_n, "/")

group_info <- do.call(rbind, strsplit(colnames(kp_group), "___")) %>%
  as.data.frame()

colnames(group_info) <- c("Secteur", "Typologie", "Lone", "Annee")
group_info$group_id <- colnames(kp_group)

# ---------------------------------------------------------
# 4) Identifier top phyla Bacteria / Archaea
# ---------------------------------------------------------

tax_info <- data.frame(
  tax_key = rownames(kp_group),
  stringsAsFactors = FALSE
)

tmp <- do.call(rbind, strsplit(tax_info$tax_key, "___"))
tax_info$Kingdom <- tmp[, 1]
tax_info$Phylum  <- tmp[, 2]
tax_info$Abondance_totale <- rowSums(kp_group)

top_bact <- tax_info %>%
  filter(Kingdom == "Bacteria") %>%
  arrange(desc(Abondance_totale)) %>%
  slice_head(n = 15) %>%
  pull(Phylum)

top_arch <- tax_info %>%
  filter(Kingdom == "Archaea") %>%
  arrange(desc(Abondance_totale)) %>%
  slice_head(n = 4) %>%
  pull(Phylum)

cat("\nTop 15 phyla bactériens :\n")
print(top_bact)

cat("\nTop 4 phyla archéens :\n")
print(top_arch)

# ---------------------------------------------------------
# 5) Regrouper en catégories finales pour le plot
# ---------------------------------------------------------

plot_group <- case_when(
  tax_info$Kingdom == "Bacteria" & tax_info$Phylum %in% top_bact ~ tax_info$Phylum,
  tax_info$Kingdom == "Bacteria" ~ "Other Bacteria",
  tax_info$Kingdom == "Archaea" & tax_info$Phylum %in% top_arch ~ tax_info$Phylum,
  tax_info$Kingdom == "Archaea" ~ "Other Archaea",
  TRUE ~ "Other / Unassigned"
)

kp_plot <- rowsum(kp_group, group = plot_group)

# Ordre final des catégories dans les barres
bact_levels <- c(top_bact, "Other Bacteria")
arch_levels <- c(top_arch, "Other Archaea")

extra_levels <- character(0)
if ("Other / Unassigned" %in% rownames(kp_plot)) {
  extra_levels <- "Other / Unassigned"
}

plot_levels <- c(bact_levels, arch_levels, extra_levels)
plot_levels <- plot_levels[plot_levels %in% rownames(kp_plot)]

kp_plot <- kp_plot[plot_levels, , drop = FALSE]

# ---------------------------------------------------------
# 6) Palettes de couleurs
# ---------------------------------------------------------

# Palette bactérienne : même esprit que le plot actuel
pal_bact <- grDevices::hcl.colors(length(bact_levels), palette = "Spectral")
names(pal_bact) <- bact_levels

# Palette archéenne : teintes vert/bleu adaptées
arch_base <- c("#0B3C49", "#137177", "#4E9F8A", "#93C9A1", "#D7EDE2")
pal_arch <- arch_base[seq_len(length(arch_levels))]
names(pal_arch) <- arch_levels

pal_extra <- c()
if (length(extra_levels) > 0) {
  pal_extra <- c("Other / Unassigned" = "#D9D9D9")
}

pal_all <- c(pal_bact, pal_arch, pal_extra)

# ---------------------------------------------------------
# 7) Layout fixe : Secteur → Typologie → Lône
# ---------------------------------------------------------

typo_order <- c("Eupotamon", "Parapotamon", "Plesiopotamon")
year_order <- c("2024", "2025")

layout_info <- meta %>%
  mutate(
    Typologie = factor(Typologie, levels = typo_order)
  ) %>%
  distinct(Secteur, Typologie, Lone) %>%
  arrange(Secteur, Typologie, Lone) %>%
  mutate(
    Lone_position = row_number(),
    layout_id = paste(Secteur, Typologie, Lone, sep = "___")
  )

bar_layout <- layout_info %>%
  tidyr::crossing(Annee = year_order) %>%
  arrange(Lone_position, Annee) %>%
  mutate(
    group_id = paste(Secteur, Typologie, Lone, Annee, sep = "___"),
    present = group_id %in% colnames(kp_plot),
    bar_id = paste(layout_id, Annee, sep = "___")
  )

# ---------------------------------------------------------
# 8) Matrice finale avec positions fixes
# ---------------------------------------------------------

mat_pair <- matrix(
  0,
  nrow = nrow(kp_plot),
  ncol = nrow(bar_layout),
  dimnames = list(rownames(kp_plot), bar_layout$bar_id)
)

present_cols <- which(bar_layout$present)

mat_pair[, present_cols] <- kp_plot[
  ,
  bar_layout$group_id[present_cols],
  drop = FALSE
]

# ---------------------------------------------------------
# 9) Espacements
# ---------------------------------------------------------

space_vec <- rep(0.18, nrow(bar_layout))

for (i in 2:nrow(bar_layout)) {
  
  same_lone <- bar_layout$layout_id[i] == bar_layout$layout_id[i - 1]
  same_typo <- paste(bar_layout$Secteur[i], bar_layout$Typologie[i]) ==
    paste(bar_layout$Secteur[i - 1], bar_layout$Typologie[i - 1])
  same_sector <- bar_layout$Secteur[i] == bar_layout$Secteur[i - 1]
  
  if (same_lone) {
    space_vec[i] <- 0.08
  } else if (same_typo) {
    space_vec[i] <- 0.45
  } else if (same_sector) {
    space_vec[i] <- 0.90
  } else {
    space_vec[i] <- 1.45
  }
}

space_vec[1] <- 0.30

# ---------------------------------------------------------
# 10) Groupes pour annotations
# ---------------------------------------------------------

sector_id_lone <- as.character(layout_info$Secteur)
typo_id_lone   <- as.character(layout_info$Typologie)

sector_rle <- rle(sector_id_lone)
sector_end_lone <- cumsum(sector_rle$lengths)
sector_start_lone <- c(1, head(sector_end_lone, -1) + 1)

typo_rle <- rle(paste(sector_id_lone, typo_id_lone, sep = "___"))
typo_end_lone <- cumsum(typo_rle$lengths)
typo_start_lone <- c(1, head(typo_end_lone, -1) + 1)
typo_names <- sub(".*___", "", typo_rle$values)

lone_to_bar_start <- function(i) 2 * i - 1
lone_to_bar_end   <- function(i) 2 * i

# ---------------------------------------------------------
# 11) Export PNG compact mémoire
# ---------------------------------------------------------

png(
  filename = file.path(outdir, "Composition_Phylum_barres_jumelles_2024_2025_legende_Bacteria_Archaea.png"),
  width = 3900,
  height = 2000,
  res = 300
)

layout(
  matrix(c(1, 2), nrow = 1),
  widths = c(5.7, 1.65)
)

# ---------------------------------------------------------
# Graphique principal
# ---------------------------------------------------------

par(
  mar = c(5.8, 4.2, 4.6, 0.5),
  xpd = NA
)

bp <- barplot(
  mat_pair,
  col = pal_all[rownames(mat_pair)],
  border = NA,
  names.arg = rep("", ncol(mat_pair)),
  ylim = c(0, 1.19),
  space = space_vec,
  axes = FALSE,
  ylab = "Abondance relative",
  main = "",
  cex.lab = 0.9
)

axis(
  side = 2,
  at = seq(0, 1, by = 0.25),
  labels = c("0", "0.25", "0.50", "0.75", "1"),
  las = 1,
  cex.axis = 0.72
)

segments(
  x0 = par("usr")[1],
  y0 = 1,
  x1 = par("usr")[2],
  y1 = 1,
  col = "grey75",
  lwd = 0.8
)

# Séparations typologies
for (i in typo_end_lone[-length(typo_end_lone)]) {
  
  if (sector_id_lone[i] == sector_id_lone[i + 1]) {
    
    bar_i <- lone_to_bar_end(i)
    bar_next <- lone_to_bar_start(i + 1)
    x_sep <- mean(c(bp[bar_i], bp[bar_next]))
    
    segments(
      x0 = x_sep, y0 = 0,
      x1 = x_sep, y1 = 1.045,
      lty = 3, lwd = 0.9, col = "grey55"
    )
  }
}

# Séparations secteurs
for (i in sector_end_lone[-length(sector_end_lone)]) {
  
  bar_i <- lone_to_bar_end(i)
  bar_next <- lone_to_bar_start(i + 1)
  x_sep <- mean(c(bp[bar_i], bp[bar_next]))
  
  segments(
    x0 = x_sep, y0 = 0,
    x1 = x_sep, y1 = 1.095,
    lty = 1, lwd = 1.8, col = "black"
  )
}

# Titres secteurs
for (k in seq_along(sector_start_lone)) {
  
  bar_start <- lone_to_bar_start(sector_start_lone[k])
  bar_end   <- lone_to_bar_end(sector_end_lone[k])
  mid <- mean(bp[bar_start:bar_end])
  
  text(
    x = mid,
    y = 1.145,
    labels = sector_rle$values[k],
    font = 2,
    cex = 0.78
  )
}

# Titres typologies
for (k in seq_along(typo_start_lone)) {
  
  bar_start <- lone_to_bar_start(typo_start_lone[k])
  bar_end   <- lone_to_bar_end(typo_end_lone[k])
  mid <- mean(bp[bar_start:bar_end])
  
  text(
    x = mid,
    y = 1.075,
    labels = typo_names[k],
    font = 2,
    cex = 0.58
  )
}

# Années
year_labels <- ifelse(bar_layout$Annee == "2024", "24", "25")

text(
  x = bp,
  y = -0.035,
  labels = year_labels,
  cex = 0.48,
  col = ifelse(bar_layout$present, "grey20", "grey75")
)

# Lônes
for (i in seq_len(nrow(layout_info))) {
  
  bar_start <- lone_to_bar_start(i)
  bar_end   <- lone_to_bar_end(i)
  mid <- mean(bp[bar_start:bar_end])
  
  text(
    x = mid,
    y = -0.083,
    labels = layout_info$Lone[i],
    srt = 90,
    adj = 1,
    cex = 0.50,
    col = "black"
  )
}

# Absences
if (any(!bar_layout$present)) {
  text(
    x = bp[!bar_layout$present],
    y = 0.07,
    labels = "abs.",
    srt = 90,
    cex = 0.42,
    col = "grey65"
  )
}

box()

# Titres
mtext(
  "Composition taxonomique au niveau Phylum",
  side = 3,
  line = 2.7,
  font = 2,
  cex = 0.95
)

mtext(
  "Boxplot par lône par année (top 15 Bacteria + top 4 Archaea)",
  side = 3,
  line = 1.6,
  cex = 0.62
)

# ---------------------------------------------------------
# Légendes séparées à droite
# ---------------------------------------------------------

par(mar = c(0, 0, 0, 0))
plot.new()
plot.window(xlim = c(0, 1), ylim = c(0, 1))

# Légende bactérienne
legend(
  x = 0.02, y = 0.98,
  legend = bact_levels,
  fill = pal_all[bact_levels],
  title = "Bacteria (Top 15 + Other)",
  bty = "n",
  xjust = 0,
  yjust = 1,
  cex = 0.82,
  y.intersp = 0.88,
  x.intersp = 0.55,
  border = "black"
)

# Légende archéenne
legend(
  x = 0.02, y = 0.34,
  legend = arch_levels,
  fill = pal_all[arch_levels],
  title = "Archaea (Top 4 + Other)",
  bty = "n",
  xjust = 0,
  yjust = 1,
  cex = 0.82,
  y.intersp = 0.95,
  x.intersp = 0.55,
  border = "black"
)

# Optionnel : afficher les non-assignés séparément, plus bas
if (length(extra_levels) > 0) {
  legend(
    x = 0.02, y = 0.045,
    legend = extra_levels,
    fill = pal_all[extra_levels],
    bty = "n",
    xjust = 0,
    yjust = 0,
    cex = 0.82,
    y.intersp = 0.90,
    x.intersp = 0.55,
    border = "black"
  )
}

dev.off()


# =========================================================
# POURCENTAGE BACTERIA / ARCHAEA
# Par Lône, Typologie, Secteur et Année
# Sans Pierre-Bénite
# =========================================================

library(phyloseq)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)

outdir <- "D:/RhonEco_MicroBiome/Results/Compo"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------
# 1) Extraction taxonomie
# ---------------------------------------------------------

tt <- as.data.frame(tax_table(ps))

kingdom_vec <- as.character(tt$Kingdom)
kingdom_vec[is.na(kingdom_vec) | kingdom_vec == ""] <- "Unclassified"

names(kingdom_vec) <- rownames(tt)

# ---------------------------------------------------------
# 2) Matrice OTU
# ---------------------------------------------------------

otu_tax_samp <- as(otu_table(ps), "matrix")

if (!taxa_are_rows(ps)) {
  otu_tax_samp <- t(otu_tax_samp)
}

# Agrégation au niveau Kingdom
kingdom_mat <- rowsum(otu_tax_samp, group = kingdom_vec)

# ---------------------------------------------------------
# 3) Métadonnées
# ---------------------------------------------------------

meta <- data.frame(sample_data(ps)) %>%
  mutate(
    Sample_ID_plot = rownames(.),
    Annee = as.character(Annee),
    Secteur = str_squish(as.character(Secteur)),
    Typologie = str_squish(as.character(Typologie)),
    Lone = str_squish(as.character(Lone))
  ) %>%
  filter(Secteur != "Pierre-Bénite")

kingdom_mat <- kingdom_mat[, meta$Sample_ID_plot, drop = FALSE]

# ---------------------------------------------------------
# 4) Abondances relatives par échantillon
# ---------------------------------------------------------

kingdom_rel <- sweep(kingdom_mat, 2, colSums(kingdom_mat), "/")
kingdom_rel[is.na(kingdom_rel)] <- 0

kingdom_df <- as.data.frame(t(kingdom_rel)) %>%
  mutate(Sample_ID_plot = rownames(.)) %>%
  left_join(meta, by = "Sample_ID_plot")

# Sécuriser colonnes si absentes
if (!"Bacteria" %in% colnames(kingdom_df)) kingdom_df$Bacteria <- 0
if (!"Archaea" %in% colnames(kingdom_df)) kingdom_df$Archaea <- 0

kingdom_df <- kingdom_df %>%
  mutate(
    Bacteria_pct = Bacteria * 100,
    Archaea_pct = Archaea * 100,
    Other_pct = pmax(0, 100 - Bacteria_pct - Archaea_pct)
  )

# ---------------------------------------------------------
# 5) Résumé par Lône × Année
# ---------------------------------------------------------

kingdom_lone_year <- kingdom_df %>%
  group_by(Secteur, Typologie, Lone, Annee) %>%
  summarise(
    Bacteria_mean = mean(Bacteria_pct, na.rm = TRUE),
    Bacteria_sd   = sd(Bacteria_pct, na.rm = TRUE),
    Archaea_mean  = mean(Archaea_pct, na.rm = TRUE),
    Archaea_sd    = sd(Archaea_pct, na.rm = TRUE),
    Other_mean    = mean(Other_pct, na.rm = TRUE),
    n_samples     = n(),
    .groups = "drop"
  ) %>%
  arrange(Secteur, Typologie, Lone, Annee)

print(kingdom_lone_year, n = Inf)

write.csv(
  kingdom_lone_year,
  file.path(outdir, "Pourcentage_Bacteria_Archaea_par_Lone_Annee.csv"),
  row.names = FALSE
)

# ---------------------------------------------------------
# 6) Résumé par Typologie
# ---------------------------------------------------------

kingdom_typologie <- kingdom_df %>%
  group_by(Typologie, Annee) %>%
  summarise(
    Bacteria_mean = mean(Bacteria_pct, na.rm = TRUE),
    Bacteria_sd   = sd(Bacteria_pct, na.rm = TRUE),
    Archaea_mean  = mean(Archaea_pct, na.rm = TRUE),
    Archaea_sd    = sd(Archaea_pct, na.rm = TRUE),
    n_samples     = n(),
    .groups = "drop"
  ) %>%
  arrange(Typologie, Annee)

print(kingdom_typologie, n = Inf)

write.csv(
  kingdom_typologie,
  file.path(outdir, "Pourcentage_Bacteria_Archaea_par_Typologie_Annee.csv"),
  row.names = FALSE
)

# ---------------------------------------------------------
# 7) Résumé par Secteur
# ---------------------------------------------------------

kingdom_secteur <- kingdom_df %>%
  group_by(Secteur, Annee) %>%
  summarise(
    Bacteria_mean = mean(Bacteria_pct, na.rm = TRUE),
    Bacteria_sd   = sd(Bacteria_pct, na.rm = TRUE),
    Archaea_mean  = mean(Archaea_pct, na.rm = TRUE),
    Archaea_sd    = sd(Archaea_pct, na.rm = TRUE),
    n_samples     = n(),
    .groups = "drop"
  ) %>%
  arrange(Secteur, Annee)

print(kingdom_secteur, n = Inf)

write.csv(
  kingdom_secteur,
  file.path(outdir, "Pourcentage_Bacteria_Archaea_par_Secteur_Annee.csv"),
  row.names = FALSE
)

# ---------------------------------------------------------
# 8) Résumé global par année
# ---------------------------------------------------------

kingdom_year <- kingdom_df %>%
  group_by(Annee) %>%
  summarise(
    Bacteria_mean = mean(Bacteria_pct, na.rm = TRUE),
    Bacteria_sd   = sd(Bacteria_pct, na.rm = TRUE),
    Archaea_mean  = mean(Archaea_pct, na.rm = TRUE),
    Archaea_sd    = sd(Archaea_pct, na.rm = TRUE),
    n_samples     = n(),
    .groups = "drop"
  )

print(kingdom_year)

write.csv(
  kingdom_year,
  file.path(outdir, "Pourcentage_Bacteria_Archaea_par_Annee.csv"),
  row.names = FALSE
)

# =========================================================
# Boxplot du pourcentage d'archées
# =========================================================

p_archaea <- ggplot(
  kingdom_df,
  aes(x = Typologie, y = Archaea_pct, fill = Typologie)
) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_jitter(
    aes(shape = Annee),
    width = 0.15,
    size = 2,
    alpha = 0.7
  ) +
  facet_wrap(~ Secteur, scales = "free_x") +
  theme_bw(base_size = 12) +
  labs(
    title = "Contribution relative des archées selon les typologies de lônes",
    x = NULL,
    y = "Archées (%)",
    fill = "Typologie",
    shape = "Année"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

p_archaea

ggsave(
  file.path(outdir, "Pourcentage_Archaea_Typologie_Secteur.png"),
  p_archaea,
  width = 9,
  height = 5,
  dpi = 300,
  bg = "white"
)

# =========================================================
# Pourcentages globaux des phyla dans tout le jeu de données
# Sans Pierre-Bénite
# Bacteria et Archaea séparés
# =========================================================

library(phyloseq)
library(dplyr)
library(stringr)

tt <- as.data.frame(tax_table(ps))

kingdom_vec <- as.character(tt$Kingdom)
kingdom_vec[is.na(kingdom_vec) | kingdom_vec == ""] <- "Unclassified"

phylum_vec <- as.character(tt$Phylum)
phylum_vec[is.na(phylum_vec) | phylum_vec == ""] <- "Unclassified"

tax_key <- paste(kingdom_vec, phylum_vec, sep = "___")
names(tax_key) <- rownames(tt)

otu <- as(otu_table(ps), "matrix")
if (!taxa_are_rows(ps)) otu <- t(otu)

meta <- data.frame(sample_data(ps)) %>%
  mutate(
    Sample_ID_plot = rownames(.),
    Secteur = str_squish(as.character(Secteur))
  ) %>%
  filter(Secteur != "Pierre-Bénite")

otu <- otu[, meta$Sample_ID_plot, drop = FALSE]

kp_mat <- rowsum(otu, group = tax_key)

res_global <- data.frame(
  tax_key = rownames(kp_mat),
  Reads = rowSums(kp_mat),
  stringsAsFactors = FALSE
) %>%
  mutate(
    Kingdom = sub("___.*", "", tax_key),
    Phylum = sub(".*___", "", tax_key),
    Percent = Reads / sum(Reads) * 100
  ) %>%
  arrange(desc(Percent))

print(res_global, row.names = FALSE)

write.csv(
  res_global,
  "D:/RhonEco_MicroBiome/Results/Compo/Pourcentage_global_Kingdom_Phylum.csv",
  row.names = FALSE
)

# Top Bacteria
top_bacteria_global <- res_global %>%
  filter(Kingdom == "Bacteria") %>%
  arrange(desc(Percent)) %>%
  slice_head(n = 15)

print(top_bacteria_global, row.names = FALSE)

# Top Archaea
top_archaea_global <- res_global %>%
  filter(Kingdom == "Archaea") %>%
  arrange(desc(Percent)) %>%
  slice_head(n = 4)

print(top_archaea_global, row.names = FALSE)

# Pourcentage total Bacteria / Archaea
kingdom_global <- res_global %>%
  group_by(Kingdom) %>%
  summarise(
    Percent = sum(Percent),
    .groups = "drop"
  ) %>%
  arrange(desc(Percent))

print(kingdom_global, row.names = FALSE)

# =========================================================
# Moyennes ± SD des variables environnementales par typologie
# Sans Pierre-Bénite
# =========================================================

library(dplyr)
library(stringr)

meta_env <- data.frame(sample_data(ps)) %>%
  mutate(
    Annee = as.character(Annee),
    Secteur = str_squish(as.character(Secteur)),
    Typologie = str_squish(as.character(Typologie)),
    Lone = str_squish(as.character(Lone)),
    PH_sediment = as.numeric(as.character(PH_sediment)),
    Taux_MO = as.numeric(as.character(Taux_MO)),
    Sable = as.numeric(as.character(Sable)),
    Limon = as.numeric(as.character(Limon)),
    Argile = as.numeric(as.character(Argile)),
    Cond = as.numeric(as.character(Cond)),
    O2_conc = as.numeric(as.character(O2_conc)),
    Temperature = as.numeric(as.character(Temperature))
  ) %>%
  filter(Secteur != "Pierre-Bénite")

env_summary_typo <- meta_env %>%
  group_by(Typologie) %>%
  summarise(
    n = n(),
    
    PH_sediment_mean = mean(PH_sediment, na.rm = TRUE),
    PH_sediment_sd   = sd(PH_sediment, na.rm = TRUE),
    
    Taux_MO_mean = mean(Taux_MO, na.rm = TRUE),
    Taux_MO_sd   = sd(Taux_MO, na.rm = TRUE),
    
    Sable_mean = mean(Sable, na.rm = TRUE),
    Sable_sd   = sd(Sable, na.rm = TRUE),
    
    Limon_mean = mean(Limon, na.rm = TRUE),
    Limon_sd   = sd(Limon, na.rm = TRUE),
    
    Argile_mean = mean(Argile, na.rm = TRUE),
    Argile_sd   = sd(Argile, na.rm = TRUE),
    
    Cond_mean = mean(Cond, na.rm = TRUE),
    Cond_sd   = sd(Cond, na.rm = TRUE),
    
    O2_conc_mean = mean(O2_conc, na.rm = TRUE),
    O2_conc_sd   = sd(O2_conc, na.rm = TRUE),
    
    Temperature_mean = mean(Temperature, na.rm = TRUE),
    Temperature_sd   = sd(Temperature, na.rm = TRUE),
    
    .groups = "drop"
  )

print(env_summary_typo, width = Inf)

write.csv(
  env_summary_typo,
  "D:/RhonEco_MicroBiome/Results/Compo/Resume_environnement_typologie.csv",
  row.names = FALSE
)