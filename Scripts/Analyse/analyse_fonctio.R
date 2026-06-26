# =========================================================
# Script : 10_PICRUSt2_import_NSTI_PCoA.R
# Objet  : Importer les sorties PICRUSt2 au niveau échantillon
# =========================================================

suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(ggplot2)
  library(dplyr)
  library(tibble)
})



# =========================================================
# 0) Chemins
# =========================================================
path <- "D:/RhonEco_MicroBiome"

indir_picrust <- file.path(path, "Results", "10_GenePredict", "PICRUSt2_output")
ps_file <- file.path(path, "Results", "7_Cleanning", "Dada2", "PS_Dada2_final.rds")

outdir <- file.path(path, "Results", "10_GenePredict", "R_Analyses")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)


ko_file      <- file.path(indir_picrust, "KO_metagenome_out", "pred_metagenome_unstrat.tsv")
ec_file      <- file.path(indir_picrust, "EC_metagenome_out", "pred_metagenome_unstrat.tsv")
nsti_file    <- file.path(indir_picrust, "KO_metagenome_out", "weighted_nsti.tsv")
pathway_file <- file.path(indir_picrust, "pathways_out", "path_abun_unstrat.tsv")

# =========================================================
# 1) Fonctions utilitaires
# =========================================================
read_picrust_table <- function(file) {
  read.delim(
    file,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    quote = "",
    comment.char = ""
  )
}

make_relative_abundance <- function(mat) {
  sweep(mat, 2, colSums(mat, na.rm = TRUE), FUN = "/")
}

make_bray_pcoa_plot <- function(ps, title_text = "PCoA - Bray-Curtis", color_var = "Secteur") {
  dist_bray <- phyloseq::distance(ps, method = "bray")
  ord <- ordinate(ps, method = "PCoA", distance = dist_bray)
  
  eig_vals <- ord$values$Eigenvalues
  pct <- round(100 * eig_vals / sum(eig_vals), 1)
  
  p <- plot_ordination(ps, ord, color = color_var) +
    geom_point(size = 3, alpha = 0.8) +
    theme_classic() +
    labs(
      title = title_text,
      x = paste0("PCoA 1 (", pct[1], " %)"),
      y = paste0("PCoA 2 (", pct[2], " %)")
    )
  
  return(list(plot = p, ord = ord, pct = pct))
}

prepare_picrust_sample_matrix <- function(tab) {
  # suppose que la première colonne contient les IDs de fonctions
  mat <- as.matrix(tab[, -1, drop = FALSE])
  rownames(mat) <- tab[[1]]
  mode(mat) <- "numeric"
  return(mat)
}

# =========================================================
# 2) Chargement
# =========================================================
cat("Chargement du phyloseq...\n")
ps <- readRDS(ps_file)

cat("Chargement des sorties PICRUSt2...\n")
ko_raw   <- read_picrust_table(ko_file)
ec_raw   <- read_picrust_table(ec_file)
nsti_raw <- read_picrust_table(nsti_file)

cat("Dimensions KO brut :", dim(ko_raw), "\n")
cat("Dimensions EC brut :", dim(ec_raw), "\n")
cat("Dimensions NSTI brut :", dim(nsti_raw), "\n\n")

cat("Premières colonnes KO :\n")
print(colnames(ko_raw)[1:min(10, ncol(ko_raw))])

cat("Premières colonnes NSTI :\n")
print(colnames(nsti_raw))

# =========================================================
# 3) Matrices fonctions x samples
# =========================================================
ko_mat <- prepare_picrust_sample_matrix(ko_raw)
ec_mat <- prepare_picrust_sample_matrix(ec_raw)

cat("Dimensions matrice KO :", dim(ko_mat), "\n")
cat("Dimensions matrice EC :", dim(ec_mat), "\n\n")

# =========================================================
# 4) Samples communs
# =========================================================
samples_ps <- sample_names(ps)
samples_ko <- colnames(ko_mat)

common_samples <- intersect(samples_ps, samples_ko)

cat("Nb samples phyloseq :", length(samples_ps), "\n")
cat("Nb samples KO       :", length(samples_ko), "\n")
cat("Nb samples communs  :", length(common_samples), "\n\n")

if (length(common_samples) == 0) {
  stop("Aucun échantillon commun entre le phyloseq et la table KO metagenome.")
}

ps_sub <- prune_samples(common_samples, ps)
ko_mat_sub <- ko_mat[, sample_names(ps_sub), drop = FALSE]
ec_mat_sub <- ec_mat[, sample_names(ps_sub), drop = FALSE]

# =========================================================
# 5) Construire un phyloseq fonctionnel KO
# =========================================================
OTU_KO <- otu_table(ko_mat_sub, taxa_are_rows = TRUE)
SAM_KO <- sample_data(ps_sub)

ps_ko <- phyloseq(OTU_KO, SAM_KO)

cat("Phyloseq KO construit :\n")
print(ps_ko)
cat("\n")

# =========================================================
# 6) PCoA Bray sur KO
# =========================================================
res_bray_ko <- make_bray_pcoa_plot(
  ps = ps_ko,
  title_text = "PCoA - Bray-Curtis - KO PICRUSt2",
  color_var = "Sable"
)

res_bray_ko$plot

ggsave(
  filename = file.path(outdir, "PCoA_Bray_KO_PICRUSt2.pdf"),
  plot = res_bray_ko$plot,
  width = 8,
  height = 6
)

adonis2(dist_bray ~ Typologie + Annee + Secteur, data = meta)

# =========================================================
# 7) Richesse fonctionnelle
# =========================================================
ko_richness <- colSums(ko_mat_sub > 0, na.rm = TRUE)

df_rich <- data.frame(
  Sample_ID = names(ko_richness),
  KO_richness = as.numeric(ko_richness),
  stringsAsFactors = FALSE
)

meta_df <- data.frame(sample_data(ps_sub), check.names = FALSE)
meta_df$Sample_ID <- rownames(meta_df)

df_rich <- left_join(df_rich, meta_df, by = "Sample_ID")

p_rich <- ggplot(df_rich, aes(x = Typologie, y = KO_richness, fill = Typologie)) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.6, size = 2) +
  theme_classic() +
  labs(
    title = "Richesse fonctionnelle KO par typologie",
    x = "Typologie",
    y = "Nombre de KO détectés"
  ) +
  theme(legend.position = "none")

ggsave(
  filename = file.path(outdir, "KO_richness_by_Typologie.pdf"),
  plot = p_rich,
  width = 8,
  height = 6
)

# =========================================================
# 8) NSTI par sample
# =========================================================
cat("Aperçu NSTI :\n")
print(head(nsti_raw))

# weighted_nsti.tsv a souvent :
# sample   weighted_nsti
if (ncol(nsti_raw) >= 2) {
  df_nsti <- data.frame(
    Sample_ID = nsti_raw[[1]],
    NSTI = as.numeric(nsti_raw[[2]]),
    stringsAsFactors = FALSE
  )
  
  df_nsti <- left_join(df_nsti, meta_df, by = "Sample_ID")
  
  p_nsti <- ggplot(df_nsti, aes(x = Typologie, y = NSTI, fill = Typologie)) +
    geom_boxplot(alpha = 0.8, outlier.shape = NA) +
    geom_jitter(width = 0.15, alpha = 0.6, size = 2) +
    theme_classic() +
    labs(
      title = "NSTI pondéré par typologie",
      x = "Typologie",
      y = "Weighted NSTI"
    ) +
    theme(legend.position = "none")
  
  ggsave(
    filename = file.path(outdir, "Weighted_NSTI_by_Typologie.pdf"),
    plot = p_nsti,
    width = 8,
    height = 6
  )
  
  write.csv(df_nsti, file.path(outdir, "Weighted_NSTI_table.csv"), row.names = FALSE)
}

# =========================================================
# 9) Sauvegardes
# =========================================================
saveRDS(ps_ko, file.path(outdir, "PS_KO_PICRUSt2.rds"))
saveRDS(ko_mat_sub, file.path(outdir, "KO_matrix_raw.rds"))
saveRDS(ec_mat_sub, file.path(outdir, "EC_matrix_raw.rds"))

cat("Analyses terminées.\n")
cat("Résultats écrits dans :", outdir, "\n")

kruskal.test(NSTI ~ Typologie, data = df_nsti)
pairwise.wilcox.test(df_nsti$NSTI, df_nsti$Typologie, p.adjust.method = "BH")








suppressPackageStartupMessages({
  library(phyloseq)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(pheatmap)
})

# =========================================================
# 0) Chemins
# =========================================================
path <- "D:/RhonEco_MicroBiome"

ps_file <- file.path(path, "Results", "7_Cleanning", "Dada2", "PS_Dada2_final.rds")
ko_file <- file.path(path, "Results", "10_GenePredict", "PICRUSt2_output", "KO_metagenome_out", "pred_metagenome_unstrat.tsv")

outdir <- file.path(path, "Results", "10_GenePredict", "R_Analyses_Azote")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# =========================================================
# 1) Charger données
# =========================================================
ps <- readRDS(ps_file)

ko_raw <- read.delim(
  ko_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  comment.char = ""
)

# =========================================================
# 2) KO du cycle de l'azote
# =========================================================
nitrogen_ko_map <- data.frame(
  KO = c(
    "K10944","K10945","K10946","K10535",
    "K00370","K00371","K00374","K02567","K02568",
    "K00362","K00363","K03385","K15876",
    "K00368","K15864",
    "K04561","K02305",
    "K00376",
    "K02586","K02588","K02591",
    "K01915","K00265","K00266"
  ),
  Gene = c(
    "amoA","amoB","amoC","hao",
    "narG","narH","narI","napA","napB",
    "nirB","nirD","nrfA","nrfH",
    "nirK","nirS",
    "norB","norC",
    "nosZ",
    "nifH","nifD","nifK",
    "glnA","gltB","gltD"
  ),
  Process = c(
    "Nitrification","Nitrification","Nitrification","Nitrification",
    "Nitrate reduction","Nitrate reduction","Nitrate reduction","Nitrate reduction","Nitrate reduction",
    "DNRA","DNRA","DNRA","DNRA",
    "Denitrification","Denitrification",
    "Denitrification","Denitrification",
    "Denitrification",
    "N fixation","N fixation","N fixation",
    "Ammonium assimilation","Ammonium assimilation","Ammonium assimilation"
  ),
  stringsAsFactors = FALSE
)

# =========================================================
# 3) Préparer matrice KO
# =========================================================

ko_ids_raw <- ko_raw[[1]]
ko_ids_clean <- sub("^ko:", "", ko_ids_raw)

ko_mat <- as.matrix(ko_raw[, -1, drop = FALSE])
rownames(ko_mat) <- ko_ids_clean
mode(ko_mat) <- "numeric"

# garder seulement les KO d'intérêt présents
ko_present <- intersect(nitrogen_ko_map$KO, rownames(ko_mat))
ko_absent  <- setdiff(nitrogen_ko_map$KO, rownames(ko_mat))

cat("KO azote présents :", length(ko_present), "\n")
cat("KO azote absents  :", length(ko_absent), "\n")
print(ko_absent)

nitro_mat <- ko_mat[ko_present, , drop = FALSE]

if (nrow(nitro_mat) == 0) {
  stop("Aucun KO du cycle de l'azote trouvé après nettoyage des identifiants.")
}
# =========================================================
# 4) Métadonnées
# =========================================================
meta <- data.frame(sample_data(ps), check.names = FALSE)
meta$Sample_ID <- rownames(meta)

# garder uniquement les samples communs
common_samples <- intersect(colnames(nitro_mat), meta$Sample_ID)
nitro_mat <- nitro_mat[, common_samples, drop = FALSE]
meta <- meta[match(common_samples, meta$Sample_ID), , drop = FALSE]

# coercition numérique utile
for (v in c("O2.", "Taux_MO", "PH_sediment", "Sable")) {
  if (v %in% colnames(meta)) {
    meta[[v]] <- suppressWarnings(as.numeric(as.character(meta[[v]])))
  }
}

# =========================================================
# 5) Table longue
# =========================================================
nitro_df <- as.data.frame(nitro_mat, check.names = FALSE)
nitro_df$KO <- rownames(nitro_df)

nitro_long <- nitro_df %>%
  pivot_longer(
    cols = -KO,
    names_to = "Sample_ID",
    values_to = "Abundance"
  ) %>%
  left_join(nitrogen_ko_map, by = "KO") %>%
  left_join(meta, by = "Sample_ID")

write.csv(nitro_long, file.path(outdir, "PICRUSt2_KO_cycle_azote_long.csv"), row.names = FALSE)

# =========================================================
# 6) Heatmap des KO azote
#    abondances relatives par sample puis z-score par KO
# =========================================================
nitro_rel <- sweep(nitro_mat, 2, colSums(nitro_mat, na.rm = TRUE), "/")
nitro_rel[is.na(nitro_rel)] <- 0

# nommer les lignes plus proprement
row_labels <- nitrogen_ko_map %>%
  filter(KO %in% rownames(nitro_rel)) %>%
  distinct(KO, Gene, Process)

row_labels <- row_labels[match(rownames(nitro_rel), row_labels$KO), ]
rownames(nitro_rel) <- paste(row_labels$Gene, row_labels$KO, sep = " | ")

annotation_col <- data.frame(
  Typologie = meta$Typologie,
  row.names = meta$Sample_ID
)

pheatmap(
  mat = log10(nitro_rel + 1e-8),
  scale = "row",
  annotation_col = annotation_col,
  clustering_method = "complete",
  filename = file.path(outdir, "Heatmap_KO_cycle_azote_log10_rowScaled.pdf"),
  width = 12,
  height = 8
)

# =========================================================
# 7) Boxplots par KO et typologie
# =========================================================
p_ko_typo <- ggplot(nitro_long, aes(x = Typologie, y = Abundance, fill = Typologie)) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.2) +
  facet_wrap(~ Gene, scales = "free_y") +
  theme_classic() +
  labs(
    title = "KO du cycle de l'azote par typologie",
    x = "Typologie",
    y = "Abondance prédite PICRUSt2"
  ) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

p_ko_typo
ggsave(
  file.path(outdir, "Boxplots_KO_cycle_azote_par_typologie.pdf"),
  p_ko_typo,
  width = 14,
  height = 10
)

# =========================================================
# 8) Agrégation par processus
# =========================================================
process_df <- nitro_long %>%
  group_by(Sample_ID, Process) %>%
  summarise(Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop") %>%
  left_join(meta, by = "Sample_ID")

write.csv(process_df, file.path(outdir, "PICRUSt2_process_cycle_azote_by_sample.csv"), row.names = FALSE)

p_process_typo <- ggplot(process_df, aes(x = Typologie, y = Abundance, fill = Typologie)) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.2) +
  facet_wrap(~ Process, scales = "free_y") +
  theme_classic() +
  labs(
    title = "Processus du cycle de l'azote par typologie",
    x = "Typologie",
    y = "Somme des abondances prédites"
  ) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  file.path(outdir, "Boxplots_process_cycle_azote_par_typologie.pdf"),
  p_process_typo,
  width = 14,
  height = 8
)

# =========================================================
# 9) Corrélations avec O2
# =========================================================
if ("O2." %in% colnames(process_df)) {
  
  cor_results <- process_df %>%
    group_by(Process) %>%
    summarise(
      rho = suppressWarnings(cor(Abundance, O2., method = "spearman", use = "complete.obs")),
      p.value = suppressWarnings(cor.test(Abundance, O2., method = "spearman", exact = FALSE)$p.value),
      .groups = "drop"
    )
  
  write.csv(cor_results, file.path(outdir, "Spearman_process_vs_O2.csv"), row.names = FALSE)
  
  p_o2 <- ggplot(process_df, aes(x = O2., y = Abundance, color = Typologie)) +
    geom_point(alpha = 0.8, size = 2) +
    geom_smooth(method = "lm", se = FALSE) +
    facet_wrap(~ Process, scales = "free_y") +
    theme_classic() +
    labs(
      title = "Relations entre processus du cycle de l'azote et O2",
      x = "O2",
      y = "Somme des abondances prédites"
    )
  
  ggsave(
    file.path(outdir, "Scatter_process_cycle_azote_vs_O2.pdf"),
    p_o2,
    width = 14,
    height = 8
  )
}

# =========================================================
# 10) Tests par typologie
# =========================================================
kw_results <- process_df %>%
  group_by(Process) %>%
  summarise(
    p.value = kruskal.test(Abundance ~ Typologie)$p.value,
    .groups = "drop"
  ) %>%
  mutate(p.adj = p.adjust(p.value, method = "BH"))

write.csv(kw_results, file.path(outdir, "Kruskal_process_cycle_azote_by_typologie.csv"), row.names = FALSE)

cat("Terminé. Résultats écrits dans :\n", outdir, "\n")


suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(phyloseq)
  library(vegan)
  library(rstatix)
  library(ggrepel)
  library(patchwork)
})

# =========================================================
# 0) Préparation générale
# =========================================================

# ordre écologique
typology_order <- c("Eupotamon", "Parapotamon", "Plesiopotamon")
process_order <- c(
  "Nitrification",
  "Nitrate reduction",
  "Denitrification",
  "DNRA",
  "N fixation",
  "Ammonium assimilation"
)

nitro_long$Typologie <- factor(nitro_long$Typologie, levels = typology_order)
process_df$Typologie <- factor(process_df$Typologie, levels = typology_order)

nitro_long$Process <- factor(nitro_long$Process, levels = process_order)
process_df$Process <- factor(process_df$Process, levels = process_order)

# couleurs propres
cols_typo <- c(
  "Eupotamon" = "#E7867E",
  "Parapotamon" = "#31C25B",
  "Plesiopotamon" = "#7EA6E8"
)

# =========================================================
# 1) TESTS STATS PROPRES
#    Kruskal + post-hoc Dunn par processus
# =========================================================

kw_process <- process_df %>%
  group_by(Process) %>%
  kruskal_test(Abundance ~ Typologie) %>%
  ungroup() %>%
  mutate(p.adj = p.adjust(p, method = "BH"))

dunn_process <- process_df %>%
  group_by(Process) %>%
  dunn_test(Abundance ~ Typologie, p.adjust.method = "BH") %>%
  ungroup()

write.csv(kw_process, file.path(outdir, "stats_kw_process_typologie.csv"), row.names = FALSE)
write.csv(dunn_process, file.path(outdir, "stats_dunn_process_typologie.csv"), row.names = FALSE)

print(kw_process)
print(dunn_process)

# Optionnel : tests par KO
kw_ko <- nitro_long %>%
  group_by(Gene, KO, Process) %>%
  kruskal_test(Abundance ~ Typologie) %>%
  ungroup() %>%
  mutate(p.adj = p.adjust(p, method = "BH"))

dunn_ko <- nitro_long %>%
  group_by(Gene, KO, Process) %>%
  dunn_test(Abundance ~ Typologie, p.adjust.method = "BH") %>%
  ungroup()

write.csv(kw_ko, file.path(outdir, "stats_kw_KO_typologie.csv"), row.names = FALSE)
write.csv(dunn_ko, file.path(outdir, "stats_dunn_KO_typologie.csv"), row.names = FALSE)

# =========================================================
# 2) EFFET O2 DIRECT
#    Corrélation process vs O2 et KO vs O2
# =========================================================

# Processus
process_df$O2 <- as.numeric(process_df$O2)
cor_process_o2 <- process_df %>%
  filter(!is.na(O2)) %>%
  group_by(Process) %>%
  summarise(
    n = sum(complete.cases(Abundance, O2)),
    rho = suppressWarnings(cor(Abundance, O2, method = "spearman", use = "complete.obs")),
    p.value = suppressWarnings(cor.test(Abundance, O2, method = "spearman", exact = FALSE)$p.value),
    .groups = "drop"
  ) %>%
  mutate(p.adj = p.adjust(p.value, method = "BH"))

write.csv(cor_process_o2, file.path(outdir, "stats_spearman_process_O2.csv"), row.names = FALSE)
print(cor_process_o2)

# KO
nitro_long$O2 <- as.numeric(nitro_long$`O2%`)
cor_ko_o2 <- nitro_long %>%
  filter(!is.na(O2)) %>%
  group_by(Gene, KO, Process) %>%
  summarise(
    n = sum(complete.cases(Abundance, O2)),
    rho = suppressWarnings(cor(Abundance, O2, method = "spearman", use = "complete.obs")),
    p.value = suppressWarnings(cor.test(Abundance, O2, method = "spearman", exact = FALSE)$p.value),
    .groups = "drop"
  ) %>%
  mutate(p.adj = p.adjust(p.value, method = "BH"))

write.csv(cor_ko_o2, file.path(outdir, "stats_spearman_KO_O2.csv"), row.names = FALSE)

# =========================================================
# 3) ORDINATION FONCTIONNELLE AZOTE UNIQUEMENT
# =========================================================

# Matrice KO azote : lignes = KO, colonnes = samples
# nitro_mat existe déjà
# on passe en samples x KO pour vegan
nitro_comm <- t(nitro_mat)

# vérifier l'alignement meta / samples
meta_az <- meta
meta_az <- meta_az[match(rownames(nitro_comm), meta_az$Sample_ID), , drop = FALSE]

# Hellinger pour ordination fonctionnelle
nitro_hel <- decostand(nitro_comm, method = "hellinger")

# PCoA Bray
dist_nitro <- vegdist(nitro_hel, method = "bray")
ord_nitro <- cmdscale(dist_nitro, eig = TRUE, k = 2)

scores_nitro <- as.data.frame(ord_nitro$points)
colnames(scores_nitro) <- c("PCoA1", "PCoA2")
scores_nitro$Sample_ID <- rownames(scores_nitro)

scores_nitro <- left_join(scores_nitro, meta_az, by = "Sample_ID")

# % variance
pct_var <- round(100 * ord_nitro$eig / sum(ord_nitro$eig[ord_nitro$eig > 0]), 1)

# centroides par typologie
centroids <- scores_nitro %>%
  group_by(Typologie) %>%
  summarise(
    PCoA1 = mean(PCoA1, na.rm = TRUE),
    PCoA2 = mean(PCoA2, na.rm = TRUE),
    .groups = "drop"
  )

# envfit
scores_nitro$O2 <- as.numeric(scores_nitro$`O2%`)

env_vars <- scores_nitro %>%
  dplyr::select(Sample_ID, O2, Taux_MO, PH_sediment, Sable)

envfit_df <- left_join(
  scores_nitro %>% dplyr::select(Sample_ID, PCoA1, PCoA2),
  env_vars,
  by = "Sample_ID"
)

envfit_df <- envfit_df %>%
  mutate(
    O2 = as.numeric(as.character(O2)),
    Taux_MO = as.numeric(as.character(Taux_MO)),
    PH_sediment = as.numeric(as.character(PH_sediment)),
    Sable = as.numeric(as.character(Sable))
  )

envfit_df <- envfit_df[complete.cases(envfit_df[, c("PCoA1", "PCoA2", "O2", "Taux_MO", "PH_sediment", "Sable")]), ]

fit <- envfit(
  as.matrix(envfit_df[, c("PCoA1", "PCoA2")]),
  envfit_df[, c("O2", "Taux_MO", "PH_sediment", "Sable")],
  permutations = 999
)

vec <- as.data.frame(scores(fit, display = "vectors"))
vec$Variable <- rownames(vec)
vec$r2 <- fit$vectors$r
vec$pval <- fit$vectors$pvals

# petite mise à l'échelle des flèches pour ggplot
arrow_mult <- 0.25 * max(abs(c(scores_nitro$PCoA1, scores_nitro$PCoA2)), na.rm = TRUE)

vec$PCoA1_arrow <- vec$PCoA1 * arrow_mult
vec$PCoA2_arrow <- vec$PCoA2 * arrow_mult

# PERMANOVA sur les KO azote
adonis_nitro <- adonis2(dist_nitro ~ Typologie + Annee + Secteur, data = meta_az)
write.csv(as.data.frame(adonis_nitro), file.path(outdir, "PERMANOVA_KO_azote.csv"))
print(adonis_nitro)

# dispersion
bd_nitro <- betadisper(dist_nitro, meta_az$Typologie)
anova_bd_nitro <- anova(bd_nitro)
capture.output(anova_bd_nitro, file = file.path(outdir, "betadisper_KO_azote.txt"))

# =========================================================
# 4) FIGURES PUBLICATION-READY
# =========================================================

# --------
# 4A. Figure synthèse processus
# --------
p_process <- ggplot(
  process_df,
  aes(x = Typologie, y = Abundance + 1, fill = Typologie)
) +
  geom_boxplot(alpha = 0.9, outlier.shape = NA, width = 0.7, color = "black") +
  geom_jitter(width = 0.14, alpha = 0.35, size = 1.3, color = "black") +
  scale_fill_manual(values = cols_typo) +
  scale_y_log10() +
  facet_wrap(~ Process, scales = "free_y", ncol = 3) +
  theme_classic(base_size = 13) +
  labs(
    title = "Processus du cycle de l’azote selon la typologie",
    x = "Typologie",
    y = "Somme des abondances prédites PICRUSt2 (log10)"
  ) +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "grey95", color = "black"),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 35, hjust = 1)
  )

# --------
# 4B. Corrélation O2
# --------
p_o2 <- ggplot(
  process_df,
  aes(x = O2, y = Abundance + 1, color = Typologie)
) +
  geom_point(alpha = 0.75, size = 2) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.7) +
  scale_color_manual(values = cols_typo) +
  scale_y_log10() +
  facet_wrap(~ Process, scales = "free_y", ncol = 3) +
  theme_classic(base_size = 13) +
  labs(
    title = "Relations entre processus du cycle de l’azote et O2",
    x = "O2",
    y = "Somme des abondances prédites PICRUSt2 (log10)"
  ) +
  theme(
    strip.background = element_rect(fill = "grey95", color = "black"),
    strip.text = element_text(face = "bold")
  )

# --------
# 4C. Ordination azote
# --------
p_ord <- ggplot(scores_nitro, aes(x = PCoA1, y = PCoA2, color = Typologie)) +
  geom_point(size = 2.7, alpha = 0.85) +
  geom_point(
    data = centroids,
    aes(x = PCoA1, y = PCoA2, color = Typologie),
    size = 5,
    shape = 4,
    stroke = 1.4
  ) +
  geom_segment(
    data = vec,
    aes(x = 0, y = 0, xend = PCoA1_arrow, yend = PCoA2_arrow),
    inherit.aes = FALSE,
    arrow = arrow(length = unit(0.22, "cm")),
    color = "black",
    linewidth = 0.7
  ) +
  geom_text_repel(
    data = vec,
    aes(
      x = PCoA1_arrow,
      y = PCoA2_arrow,
      label = paste0(Variable, "\nR²=", round(r2, 2), "\np=", signif(pval, 2))
    ),
    inherit.aes = FALSE,
    size = 3.3,
    color = "black"
  ) +
  scale_color_manual(values = cols_typo) +
  theme_classic(base_size = 13) +
  labs(
    title = "Ordination fonctionnelle des KO du cycle de l’azote",
    x = paste0("PCoA 1 (", pct_var[1], " %)"),
    y = paste0("PCoA 2 (", pct_var[2], " %)")
  )

# --------
# 4D. Figure combinée
# --------
fig_finale <- (p_process / p_o2) | p_ord

ggsave(
  file.path(outdir, "Figure_publication_ready_cycle_azote.pdf"),
  fig_finale,
  width = 18,
  height = 12
)

ggsave(
  file.path(outdir, "Figure_process_cycle_azote_typologie.pdf"),
  p_process,
  width = 13,
  height = 8
)

ggsave(
  file.path(outdir, "Figure_process_cycle_azote_vs_O2.pdf"),
  p_o2,
  width = 13,
  height = 8
)

ggsave(
  file.path(outdir, "Figure_ordination_KO_azote.pdf"),
  p_ord,
  width = 9,
  height = 7
)

# =========================================================
# 5) Tables résumé utiles
# =========================================================

summary_process <- process_df %>%
  group_by(Process, Typologie) %>%
  summarise(
    n = n(),
    median = median(Abundance, na.rm = TRUE),
    mean = mean(Abundance, na.rm = TRUE),
    sd = sd(Abundance, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(summary_process, file.path(outdir, "resume_process_typologie.csv"), row.names = FALSE)

summary_ko <- nitro_long %>%
  group_by(Process, Gene, KO, Typologie) %>%
  summarise(
    n = n(),
    median = median(Abundance, na.rm = TRUE),
    mean = mean(Abundance, na.rm = TRUE),
    sd = sd(Abundance, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(summary_ko, file.path(outdir, "resume_KO_typologie.csv"), row.names = FALSE)












# =========================================================
# ANALYSE PICRUSt2 - CYCLE DU CARBONE
# Même logique que la partie azote
# =========================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
  library(rstatix)
  library(vegan)
  library(ggrepel)
  library(patchwork)
})

# =========================================================
# 0) Chemins
# =========================================================
path <- "D:/RhonEco_MicroBiome"

ps_file <- file.path(path, "Results", "7_Cleanning", "Dada2", "PS_Dada2_final.rds")
ko_file <- file.path(path, "Results", "10_GenePredict", "PICRUSt2_output", "KO_metagenome_out", "pred_metagenome_unstrat.tsv")

outdir <- file.path(path, "Results", "10_GenePredict", "R_Analyses_Carbone")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# =========================================================
# 1) Charger données
# =========================================================
ps <- readRDS(ps_file)

ko_raw <- read.delim(
  ko_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  comment.char = ""
)

# =========================================================
# 2) KO du cycle du carbone
# =========================================================
carbon_ko_map <- data.frame(
  KO = c(
    # CO2 fixation - Calvin cycle
    "K01601", "K01602", "K00855", "K00927", "K05298", "K00150", "K00134",
    
    # CO2 fixation - Wood-Ljungdahl / acetogenesis
    "K00194", "K00197", "K00198", "K14138", "K15023", "K01938", "K01491",
    
    # Methanogenesis
    "K00399", "K00401", "K00402", "K03388", "K03389", "K03390",
    "K08264", "K08265", "K08266", "K00577", "K00578", "K00579",
    
    # Methane oxidation
    "K10944", "K10945", "K10946", "K16157", "K16158", "K16159",
    
    # Carbon degradation / central metabolism
    "K01810", "K01689", "K00873", "K01803", "K01647",
    
    # Fermentation
    "K00625", "K00925", "K01067", "K04072", "K13953"
  ),
  Gene = c(
    # CO2 fixation - Calvin cycle
    "rbcL", "rbcS", "prkB", "pgk", "gap2", "gapA", "gap",
    
    # CO2 fixation - Wood-Ljungdahl / acetogenesis
    "cooS", "acsB", "acsC", "acsE", "acsA", "fhs", "folD",
    
    # Methanogenesis
    "mcrA", "mcrB", "mcrG", "hdrA", "hdrB", "hdrC",
    "mtrA", "mtrB", "mtrC", "mtaA", "mtaB", "mtaC",
    
    # Methane oxidation
    "pmoA/amoA", "pmoB/amoB", "pmoC/amoC", "mmoX", "mmoY", "mmoZ",
    
    # Carbon degradation / central metabolism
    "tpiA", "fbp", "pgi", "fba", "pdhA",
    
    # Fermentation
    "pta", "ackA", "adhE", "ldh", "pflD"
  ),
  Process = c(
    rep("CO2 fixation - Calvin cycle", 7),
    rep("CO2 fixation - Wood-Ljungdahl", 7),
    rep("Methanogenesis", 12),
    rep("Methane oxidation", 6),
    rep("Carbon degradation / central metabolism", 5),
    rep("Fermentation", 5)
  ),
  stringsAsFactors = FALSE
)

# =========================================================
# 3) Préparer matrice KO
# =========================================================

ko_ids_raw <- ko_raw[[1]]
ko_ids_clean <- sub("^ko:", "", ko_ids_raw)

ko_mat <- as.matrix(ko_raw[, -1, drop = FALSE])
rownames(ko_mat) <- ko_ids_clean
mode(ko_mat) <- "numeric"

# garder seulement les KO d'intérêt présents
ko_present <- intersect(carbon_ko_map$KO, rownames(ko_mat))
ko_absent  <- setdiff(carbon_ko_map$KO, rownames(ko_mat))

cat("KO carbone présents :", length(ko_present), "\n")
cat("KO carbone absents  :", length(ko_absent), "\n")
print(ko_absent)

carbon_mat <- ko_mat[ko_present, , drop = FALSE]

if (nrow(carbon_mat) == 0) {
  stop("Aucun KO du cycle du carbone trouvé après nettoyage des identifiants.")
}

# =========================================================
# 4) Métadonnées
# =========================================================
meta <- data.frame(sample_data(ps), check.names = FALSE)
meta$Sample_ID <- rownames(meta)

# garder uniquement les samples communs
common_samples <- intersect(colnames(carbon_mat), meta$Sample_ID)
carbon_mat <- carbon_mat[, common_samples, drop = FALSE]
meta <- meta[match(common_samples, meta$Sample_ID), , drop = FALSE]

# coercition numérique utile
for (v in c("O2.", "O2", "O2%", "Taux_MO", "PH_sediment", "Sable")) {
  if (v %in% colnames(meta)) {
    meta[[v]] <- suppressWarnings(as.numeric(as.character(meta[[v]])))
  }
}

# =========================================================
# 5) Table longue
# =========================================================
carbon_df <- as.data.frame(carbon_mat, check.names = FALSE)
carbon_df$KO <- rownames(carbon_df)

carbon_long <- carbon_df %>%
  pivot_longer(
    cols = -KO,
    names_to = "Sample_ID",
    values_to = "Abundance"
  ) %>%
  left_join(carbon_ko_map, by = "KO") %>%
  left_join(meta, by = "Sample_ID")

write.csv(
  carbon_long,
  file.path(outdir, "PICRUSt2_KO_cycle_carbone_long.csv"),
  row.names = FALSE
)

# =========================================================
# 6) Heatmap des KO carbone
#    abondances relatives par sample puis z-score par KO
# =========================================================
carbon_rel <- sweep(carbon_mat, 2, colSums(carbon_mat, na.rm = TRUE), "/")
carbon_rel[is.na(carbon_rel)] <- 0

# nommer les lignes plus proprement
row_labels <- carbon_ko_map %>%
  filter(KO %in% rownames(carbon_rel)) %>%
  distinct(KO, Gene, Process)

row_labels <- row_labels[match(rownames(carbon_rel), row_labels$KO), ]
rownames(carbon_rel) <- paste(row_labels$Gene, row_labels$KO, sep = " | ")

annotation_col <- data.frame(
  Typologie = meta$Typologie,
  row.names = meta$Sample_ID
)

pheatmap(
  mat = log10(carbon_rel + 1e-8),
  scale = "row",
  annotation_col = annotation_col,
  clustering_method = "complete",
  filename = file.path(outdir, "Heatmap_KO_cycle_carbone_log10_rowScaled.pdf"),
  width = 12,
  height = 8
)

# =========================================================
# 7) Boxplots par KO et typologie
# =========================================================
p_ko_typo <- ggplot(carbon_long, aes(x = Typologie, y = Abundance, fill = Typologie)) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.2) +
  facet_wrap(~ Gene, scales = "free_y") +
  theme_classic() +
  labs(
    title = "KO du cycle du carbone par typologie",
    x = "Typologie",
    y = "Abondance prédite PICRUSt2"
  ) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

p_ko_typo

ggsave(
  file.path(outdir, "Boxplots_KO_cycle_carbone_par_typologie.pdf"),
  p_ko_typo,
  width = 14,
  height = 10
)

# =========================================================
# 8) Agrégation par processus
# =========================================================
process_df <- carbon_long %>%
  group_by(Sample_ID, Process) %>%
  summarise(Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop") %>%
  left_join(meta, by = "Sample_ID")

write.csv(
  process_df,
  file.path(outdir, "PICRUSt2_process_cycle_carbone_by_sample.csv"),
  row.names = FALSE
)

p_process_typo <- ggplot(process_df, aes(x = Typologie, y = Abundance, fill = Typologie)) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.2) +
  facet_wrap(~ Process, scales = "free_y") +
  theme_classic() +
  labs(
    title = "Processus du cycle du carbone par typologie",
    x = "Typologie",
    y = "Somme des abondances prédites"
  ) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  file.path(outdir, "Boxplots_process_cycle_carbone_par_typologie.pdf"),
  p_process_typo,
  width = 14,
  height = 8
)

# =========================================================
# 9) Corrélations avec matière organique
# =========================================================
if ("Taux_MO" %in% colnames(process_df)) {
  
  cor_results <- process_df %>%
    group_by(Process) %>%
    summarise(
      rho = suppressWarnings(cor(Abundance, Taux_MO, method = "spearman", use = "complete.obs")),
      p.value = suppressWarnings(cor.test(Abundance, Taux_MO, method = "spearman", exact = FALSE)$p.value),
      .groups = "drop"
    )
  
  write.csv(
    cor_results,
    file.path(outdir, "Spearman_process_carbone_vs_Taux_MO.csv"),
    row.names = FALSE
  )
  
  p_mo <- ggplot(process_df, aes(x = Taux_MO, y = Abundance, color = Typologie)) +
    geom_point(alpha = 0.8, size = 2) +
    geom_smooth(method = "lm", se = FALSE) +
    facet_wrap(~ Process, scales = "free_y") +
    theme_classic() +
    labs(
      title = "Relations entre processus du cycle du carbone et matière organique",
      x = "Taux de matière organique",
      y = "Somme des abondances prédites"
    )
  
  ggsave(
    file.path(outdir, "Scatter_process_cycle_carbone_vs_Taux_MO.pdf"),
    p_mo,
    width = 14,
    height = 8
  )
}

# =========================================================
# 10) Tests par typologie
# =========================================================
kw_results <- process_df %>%
  group_by(Process) %>%
  summarise(
    p.value = kruskal.test(Abundance ~ Typologie)$p.value,
    .groups = "drop"
  ) %>%
  mutate(p.adj = p.adjust(p.value, method = "BH"))

write.csv(
  kw_results,
  file.path(outdir, "Kruskal_process_cycle_carbone_by_typologie.csv"),
  row.names = FALSE
)

cat("Terminé. Résultats écrits dans :\n", outdir, "\n")

# =========================================================
# Publication-ready carbone
# =========================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(phyloseq)
  library(vegan)
  library(rstatix)
  library(ggrepel)
  library(patchwork)
})

# =========================================================
# 0) Préparation générale
# =========================================================

typology_order <- c("Eupotamon", "Parapotamon", "Plesiopotamon")

process_order <- c(
  "CO2 fixation - Calvin cycle",
  "CO2 fixation - Wood-Ljungdahl",
  "Methanogenesis",
  "Methane oxidation",
  "Carbon degradation / central metabolism",
  "Fermentation"
)

carbon_long$Typologie <- factor(carbon_long$Typologie, levels = typology_order)
process_df$Typologie <- factor(process_df$Typologie, levels = typology_order)

carbon_long$Process <- factor(carbon_long$Process, levels = process_order)
process_df$Process <- factor(process_df$Process, levels = process_order)

cols_typo <- c(
  "Eupotamon" = "#E7867E",
  "Parapotamon" = "#31C25B",
  "Plesiopotamon" = "#7EA6E8"
)

# =========================================================
# 1) TESTS STATS PROPRES
# =========================================================

kw_process <- process_df %>%
  group_by(Process) %>%
  kruskal_test(Abundance ~ Typologie) %>%
  ungroup() %>%
  mutate(p.adj = p.adjust(p, method = "BH"))

dunn_process <- process_df %>%
  group_by(Process) %>%
  dunn_test(Abundance ~ Typologie, p.adjust.method = "BH") %>%
  ungroup()

write.csv(kw_process, file.path(outdir, "stats_kw_process_typologie.csv"), row.names = FALSE)
write.csv(dunn_process, file.path(outdir, "stats_dunn_process_typologie.csv"), row.names = FALSE)

print(kw_process)
print(dunn_process)

kw_ko <- carbon_long %>%
  group_by(Gene, KO, Process) %>%
  kruskal_test(Abundance ~ Typologie) %>%
  ungroup() %>%
  mutate(p.adj = p.adjust(p, method = "BH"))

dunn_ko <- carbon_long %>%
  group_by(Gene, KO, Process) %>%
  dunn_test(Abundance ~ Typologie, p.adjust.method = "BH") %>%
  ungroup()

write.csv(kw_ko, file.path(outdir, "stats_kw_KO_typologie.csv"), row.names = FALSE)
write.csv(dunn_ko, file.path(outdir, "stats_dunn_KO_typologie.csv"), row.names = FALSE)

# =========================================================
# 2) EFFET MATIÈRE ORGANIQUE DIRECT
# =========================================================

process_df$Taux_MO <- as.numeric(process_df$Taux_MO)

cor_process_mo <- process_df %>%
  filter(!is.na(Taux_MO)) %>%
  group_by(Process) %>%
  summarise(
    n = sum(complete.cases(Abundance, Taux_MO)),
    rho = suppressWarnings(cor(Abundance, Taux_MO, method = "spearman", use = "complete.obs")),
    p.value = suppressWarnings(cor.test(Abundance, Taux_MO, method = "spearman", exact = FALSE)$p.value),
    .groups = "drop"
  ) %>%
  mutate(p.adj = p.adjust(p.value, method = "BH"))

write.csv(
  cor_process_mo,
  file.path(outdir, "stats_spearman_process_Taux_MO.csv"),
  row.names = FALSE
)

print(cor_process_mo)

carbon_long$Taux_MO <- as.numeric(carbon_long$Taux_MO)

cor_ko_mo <- carbon_long %>%
  filter(!is.na(Taux_MO)) %>%
  group_by(Gene, KO, Process) %>%
  summarise(
    n = sum(complete.cases(Abundance, Taux_MO)),
    rho = suppressWarnings(cor(Abundance, Taux_MO, method = "spearman", use = "complete.obs")),
    p.value = suppressWarnings(cor.test(Abundance, Taux_MO, method = "spearman", exact = FALSE)$p.value),
    .groups = "drop"
  ) %>%
  mutate(p.adj = p.adjust(p.value, method = "BH"))

write.csv(
  cor_ko_mo,
  file.path(outdir, "stats_spearman_KO_Taux_MO.csv"),
  row.names = FALSE
)

# =========================================================
# 3) ORDINATION FONCTIONNELLE CARBONE UNIQUEMENT
# =========================================================

carbon_comm <- t(carbon_mat)

meta_carbon <- meta
meta_carbon <- meta_carbon[match(rownames(carbon_comm), meta_carbon$Sample_ID), , drop = FALSE]

carbon_hel <- decostand(carbon_comm, method = "hellinger")

dist_carbon <- vegdist(carbon_hel, method = "bray")
ord_carbon <- cmdscale(dist_carbon, eig = TRUE, k = 2)

scores_carbon <- as.data.frame(ord_carbon$points)
colnames(scores_carbon) <- c("PCoA1", "PCoA2")
scores_carbon$Sample_ID <- rownames(scores_carbon)

scores_carbon <- left_join(scores_carbon, meta_carbon, by = "Sample_ID")

pct_var <- round(
  100 * ord_carbon$eig / sum(ord_carbon$eig[ord_carbon$eig > 0]),
  1
)

centroids <- scores_carbon %>%
  group_by(Typologie) %>%
  summarise(
    PCoA1 = mean(PCoA1, na.rm = TRUE),
    PCoA2 = mean(PCoA2, na.rm = TRUE),
    .groups = "drop"
  )

env_vars <- scores_carbon %>%
  dplyr::select(Sample_ID, Taux_MO, PH_sediment, Sable)

envfit_df <- left_join(
  scores_carbon %>% dplyr::select(Sample_ID, PCoA1, PCoA2),
  env_vars,
  by = "Sample_ID"
)

envfit_df <- envfit_df %>%
  mutate(
    Taux_MO = as.numeric(as.character(Taux_MO)),
    PH_sediment = as.numeric(as.character(PH_sediment)),
    Sable = as.numeric(as.character(Sable))
  )

envfit_df <- envfit_df[
  complete.cases(envfit_df[, c("PCoA1", "PCoA2", "Taux_MO", "PH_sediment", "Sable")]),
]

fit <- envfit(
  as.matrix(envfit_df[, c("PCoA1", "PCoA2")]),
  envfit_df[, c("Taux_MO", "PH_sediment", "Sable")],
  permutations = 999
)

vec <- as.data.frame(scores(fit, display = "vectors"))
vec$Variable <- rownames(vec)
vec$r2 <- fit$vectors$r
vec$pval <- fit$vectors$pvals

arrow_mult <- 0.25 * max(abs(c(scores_carbon$PCoA1, scores_carbon$PCoA2)), na.rm = TRUE)

vec$PCoA1_arrow <- vec$PCoA1 * arrow_mult
vec$PCoA2_arrow <- vec$PCoA2 * arrow_mult

adonis_carbon <- adonis2(dist_carbon ~ Typologie + Annee + Secteur, data = meta_carbon)
write.csv(as.data.frame(adonis_carbon), file.path(outdir, "PERMANOVA_KO_carbone.csv"))
print(adonis_carbon)

bd_carbon <- betadisper(dist_carbon, meta_carbon$Typologie)
anova_bd_carbon <- anova(bd_carbon)

capture.output(
  anova_bd_carbon,
  file = file.path(outdir, "betadisper_KO_carbone.txt")
)

# =========================================================
# 4) FIGURES PUBLICATION-READY
# =========================================================

p_process <- ggplot(
  process_df,
  aes(x = Typologie, y = Abundance + 1, fill = Typologie)
) +
  geom_boxplot(alpha = 0.9, outlier.shape = NA, width = 0.7, color = "black") +
  geom_jitter(width = 0.14, alpha = 0.35, size = 1.3, color = "black") +
  scale_fill_manual(values = cols_typo) +
  scale_y_log10() +
  facet_wrap(~ Process, scales = "free_y", ncol = 3) +
  theme_classic(base_size = 13) +
  labs(
    title = "Processus du cycle du carbone selon la typologie",
    x = "Typologie",
    y = "Somme des abondances prédites PICRUSt2 (log10)"
  ) +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "grey95", color = "black"),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 35, hjust = 1)
  )

p_mo <- ggplot(
  process_df,
  aes(x = Taux_MO, y = Abundance + 1, color = Typologie)
) +
  geom_point(alpha = 0.75, size = 2) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.7) +
  scale_color_manual(values = cols_typo) +
  scale_y_log10() +
  facet_wrap(~ Process, scales = "free_y", ncol = 3) +
  theme_classic(base_size = 13) +
  labs(
    title = "Relations entre processus du cycle du carbone et matière organique",
    x = "Taux de matière organique",
    y = "Somme des abondances prédites PICRUSt2 (log10)"
  ) +
  theme(
    strip.background = element_rect(fill = "grey95", color = "black"),
    strip.text = element_text(face = "bold")
  )

p_ord <- ggplot(scores_carbon, aes(x = PCoA1, y = PCoA2, color = Typologie)) +
  geom_point(size = 2.7, alpha = 0.85) +
  geom_point(
    data = centroids,
    aes(x = PCoA1, y = PCoA2, color = Typologie),
    size = 5,
    shape = 4,
    stroke = 1.4
  ) +
  geom_segment(
    data = vec,
    aes(x = 0, y = 0, xend = PCoA1_arrow, yend = PCoA2_arrow),
    inherit.aes = FALSE,
    arrow = arrow(length = unit(0.22, "cm")),
    color = "black",
    linewidth = 0.7
  ) +
  geom_text_repel(
    data = vec,
    aes(
      x = PCoA1_arrow,
      y = PCoA2_arrow,
      label = paste0(Variable, "\nR²=", round(r2, 2), "\np=", signif(pval, 2))
    ),
    inherit.aes = FALSE,
    size = 3.3,
    color = "black"
  ) +
  scale_color_manual(values = cols_typo) +
  theme_classic(base_size = 13) +
  labs(
    title = "Ordination fonctionnelle des KO du cycle du carbone",
    x = paste0("PCoA 1 (", pct_var[1], " %)"),
    y = paste0("PCoA 2 (", pct_var[2], " %)")
  )

fig_finale <- (p_process / p_mo) | p_ord

ggsave(
  file.path(outdir, "Figure_publication_ready_cycle_carbone.pdf"),
  fig_finale,
  width = 18,
  height = 12
)

ggsave(
  file.path(outdir, "Figure_process_cycle_carbone_typologie.pdf"),
  p_process,
  width = 13,
  height = 8
)

ggsave(
  file.path(outdir, "Figure_process_cycle_carbone_vs_Taux_MO.pdf"),
  p_mo,
  width = 13,
  height = 8
)

ggsave(
  file.path(outdir, "Figure_ordination_KO_carbone.pdf"),
  p_ord,
  width = 9,
  height = 7
)

# =========================================================
# 5) Tables résumé utiles
# =========================================================

summary_process <- process_df %>%
  group_by(Process, Typologie) %>%
  summarise(
    n = n(),
    median = median(Abundance, na.rm = TRUE),
    mean = mean(Abundance, na.rm = TRUE),
    sd = sd(Abundance, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  summary_process,
  file.path(outdir, "resume_process_typologie.csv"),
  row.names = FALSE
)

summary_ko <- carbon_long %>%
  group_by(Process, Gene, KO, Typologie) %>%
  summarise(
    n = n(),
    median = median(Abundance, na.rm = TRUE),
    mean = mean(Abundance, na.rm = TRUE),
    sd = sd(Abundance, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  summary_ko,
  file.path(outdir, "resume_KO_typologie.csv"),
  row.names = FALSE
)

cat("Analyse carbone terminée. Résultats écrits dans :\n", outdir, "\n")


# =========================================================
# Relation processus carbone ~ pH sédiment
# =========================================================

process_df$PH_sediment <- suppressWarnings(
  as.numeric(as.character(process_df$PH_sediment))
)

df_ph_carbone <- process_df %>%
  filter(
    !is.na(PH_sediment),
    !is.na(Abundance)
  )

# Corrélations Spearman par processus
cor_process_ph <- df_ph_carbone %>%
  group_by(Process) %>%
  summarise(
    n = sum(complete.cases(Abundance, PH_sediment)),
    rho = suppressWarnings(cor(Abundance, PH_sediment, method = "spearman", use = "complete.obs")),
    p.value = suppressWarnings(cor.test(Abundance, PH_sediment, method = "spearman", exact = FALSE)$p.value),
    .groups = "drop"
  ) %>%
  mutate(p.adj = p.adjust(p.value, method = "BH"))

write.csv(
  cor_process_ph,
  file.path(outdir, "stats_spearman_process_carbone_PH_sediment.csv"),
  row.names = FALSE
)

print(cor_process_ph)

# Figure
p_ph_carbone <- ggplot(
  df_ph_carbone,
  aes(x = PH_sediment, y = Abundance + 1)
) +
  geom_point(alpha = 0.65, size = 2) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.8) +
  scale_y_log10() +
  facet_wrap(~ Process, scales = "free_y", ncol = 3) +
  theme_classic(base_size = 13) +
  labs(
    title = "Relation entre pH du sédiment et processus du cycle du carbone",
    x = "pH du sédiment",
    y = "Somme des abondances prédites PICRUSt2 (log10)"
  ) +
  theme(
    strip.background = element_rect(fill = "grey95", color = "black"),
    strip.text = element_text(face = "bold")
  )

p_ph_carbone

ggsave(
  file.path(outdir, "Figure_process_cycle_carbone_vs_PH_sediment.pdf"),
  p_ph_carbone,
  width = 13,
  height = 8
)


















process_df_C <- carbon_long %>%
  group_by(Sample_ID, Process) %>%
  summarise(Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop") %>%
  left_join(meta, by = "Sample_ID")

process_df_N <- nitro_long %>%
  group_by(Sample_ID, Process) %>%
  summarise(Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop") %>%
  left_join(meta, by = "Sample_ID")








# =========================================================
# Heatmap environnement × processus carbone
# 2025 uniquement + exclusion Pierre-Bénite
# Version améliorée
# =========================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(grid)

# ---------------------------------------------------------
# 1) Préparer les données
# ---------------------------------------------------------

process_df_C_2 <- process_df_C %>%
  filter(Annee == 2025) %>%
  filter(Secteur != "Pierre-Bénite") %>%
  mutate(
    Abundance   = as.numeric(Abundance),
    Cond        = as.numeric(as.character(Cond)),
    O2_conc     = as.numeric(as.character(O2_conc)),
    PH_sediment = as.numeric(as.character(PH_sediment)),
    Sable       = as.numeric(as.character(Sable)),
    Taux_MO     = as.numeric(as.character(Taux_MO)),
    Temperature = as.numeric(as.character(Temperature))
  )

# ---------------------------------------------------------
# 2) Variables environnementales
# ---------------------------------------------------------

env_vars <- c(
  "Cond",
  "O2_conc",
  "PH_sediment",
  "Sable",
  "Taux_MO",
  "Temperature"
)

# ---------------------------------------------------------
# 3) Corrélations Spearman
# ---------------------------------------------------------

cor_process_env <- expand.grid(
  Process = unique(process_df_C_2$Process),
  Variable_env = env_vars,
  stringsAsFactors = FALSE
) %>%
  rowwise() %>%
  mutate(
    Statistic = suppressWarnings(
      cor(
        process_df_C_2$Abundance[process_df_C_2$Process == Process],
        process_df_C_2[[Variable_env]][process_df_C_2$Process == Process],
        method = "spearman",
        use = "complete.obs"
      )
    ),
    p.value = suppressWarnings(
      cor.test(
        process_df_C_2$Abundance[process_df_C_2$Process == Process],
        process_df_C_2[[Variable_env]][process_df_C_2$Process == Process],
        method = "spearman",
        exact = FALSE
      )$p.value
    )
  ) %>%
  ungroup() %>%
  mutate(
    p.adj = p.adjust(p.value, method = "BH"),
    sig = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01  ~ "**",
      p.adj < 0.05  ~ "*",
      TRUE ~ ""
    ),
    label = paste0(round(Statistic, 2), sig)
  )
# ---------------------------------------------------------
# 4) Garder toutes les relations mais masquer les non significatives
# ---------------------------------------------------------

fc_sig_complete <- cor_process_env %>%
  mutate(
    Statistic_plot = ifelse(p.adj < 0.05, Statistic, NA_real_),
    label = ifelse(p.adj < 0.05, as.character(round(Statistic, 2)), "")
  )

# ---------------------------------------------------------
# 5) Noms propres et ordre
# ---------------------------------------------------------

process_labels <- c(
  "CO2 fixation - Calvin cycle" = "Calvin cycle",
  "CO2 fixation - Wood-Ljungdahl" = "Wood–Ljungdahl",
  "Methanogenesis" = "Methanogenesis",
  "Methane oxidation" = "Methane oxidation",
  "Carbon degradation / central metabolism" = "Carbon degradation",
  "Fermentation" = "Fermentation"
)

variable_labels <- c(
  "Cond" = "Conductivity",
  "O2_conc" = "O₂",
  "PH_sediment" = "Sediment pH",
  "Sable" = "Sand",
  "Taux_MO" = "Organic matter",
  "Temperature" = "Temperature"
)

process_order <- c(
  "Calvin cycle",
  "Wood–Ljungdahl",
  "Methanogenesis",
  "Methane oxidation",
  "Carbon degradation",
  "Fermentation"
)

variable_order <- c(
  "Conductivity",
  "O₂",
  "Sediment pH",
  "Sand",
  "Organic matter",
  "Temperature"
)

fc_sig_complete <- fc_sig_complete %>%
  mutate(
    Process_label = recode(Process, !!!process_labels),
    Variable_label = recode(Variable_env, !!!variable_labels),
    Process_label = factor(Process_label, levels = rev(process_order)),
    Variable_label = factor(Variable_label, levels = variable_order)
  )

# ---------------------------------------------------------
# 6) Figure améliorée
# ---------------------------------------------------------

p_C <- ggplot(
  fc_sig_complete,
  aes(
    x = Variable_label,
    y = Process_label,
    fill = Statistic_plot
  )
) +
  geom_tile(
    color = "white",
    linewidth = 0.35
  ) +
  geom_text(
    aes(label = label),
    size = 2.2,
    color = "black"
  ) +
  scale_fill_gradient2(
    low = "#5E4FA2",
    mid = "#F7F4EA",
    high = "#8C9A3E",
    midpoint = 0,
    limits = c(-0.7, 0.7),
    na.value = "white",
    name = expression(rho)
  ) +
  theme_classic(base_size = 8) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 7.5,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 7.2,
      color = "black"
    ),
    axis.title = element_text(size = 8),
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 6.5),
    legend.key.height = unit(0.45, "cm"),
    legend.key.width = unit(0.25, "cm"),
    plot.title = element_text(size = 9.5, face = "bold"),
    plot.subtitle = element_text(size = 7.5),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  labs(
    title = "Relations environnement–processus carbone significatives",
    subtitle = "2025 | Spearman, p ajusté < 0,05",
    x = NULL,
    y = NULL
  )

p_C

ggsave(
  file.path(outdir, "Figure_heatmap_processus_carbone_env_2025_noPierreBenite_pretty.png"),
  p_C,
  width = 6.8,
  height = 3.6,
  dpi = 600
)







# =========================================================
# Heatmap environnement × processus azote
# 2025 uniquement + exclusion Pierre-Bénite
# Relations non significatives invisibles/blanches
# =========================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(grid)

# ---------------------------------------------------------
# 1) Préparer les données azote
# ---------------------------------------------------------

process_df2_N <- process_df_N %>%
  filter(Annee == 2025) %>%
  filter(Secteur != "Pierre-Bénite") %>%
  mutate(
    Abundance   = as.numeric(Abundance),
    Cond        = as.numeric(as.character(Cond)),
    O2_conc     = as.numeric(as.character(O2_conc)),
    PH_sediment = as.numeric(as.character(PH_sediment)),
    Sable       = as.numeric(as.character(Sable)),
    Taux_MO     = as.numeric(as.character(Taux_MO)),
    Temperature = as.numeric(as.character(Temperature))
  )

# ---------------------------------------------------------
# 2) Variables environnementales
# ---------------------------------------------------------

env_vars_N <- c(
  "Cond",
  "O2_conc",
  "PH_sediment",
  "Sable",
  "Taux_MO",
  "Temperature"
)

# ---------------------------------------------------------
# 3) Corrélations Spearman
# ---------------------------------------------------------

cor_process_env_N <- expand.grid(
  Process = unique(process_df2_N$Process),
  Variable_env = env_vars_N,
  stringsAsFactors = FALSE
) %>%
  rowwise() %>%
  mutate(
    Statistic = suppressWarnings(
      cor(
        process_df2_N$Abundance[process_df2_N$Process == Process],
        process_df2_N[[Variable_env]][process_df2_N$Process == Process],
        method = "spearman",
        use = "complete.obs"
      )
    ),
    p.value = suppressWarnings(
      cor.test(
        process_df2_N$Abundance[process_df2_N$Process == Process],
        process_df2_N[[Variable_env]][process_df2_N$Process == Process],
        method = "spearman",
        exact = FALSE
      )$p.value
    )
  ) %>%
  ungroup() %>%
  mutate(
    p.adj = p.adjust(p.value, method = "BH"),
    Statistic_plot = ifelse(p.adj < 0.05, Statistic, NA_real_),
    label = ifelse(p.adj < 0.05, as.character(round(Statistic, 2)), "")
  )

write.csv(
  cor_process_env_N,
  file.path(outdir, "stats_spearman_processus_azote_environnement_2025_noPierreBenite.csv"),
  row.names = FALSE
)

# ---------------------------------------------------------
# 4) Noms propres et ordre
# ---------------------------------------------------------

process_labels_N <- c(
  "Nitrification" = "Nitrification",
  "Nitrate reduction" = "Nitrate reduction",
  "Denitrification" = "Denitrification",
  "DNRA" = "DNRA",
  "N fixation" = "N fixation",
  "Ammonium assimilation" = "NH₄⁺ assimilation"
)

variable_labels_N <- c(
  "Cond" = "Conductivity",
  "O2_conc" = "O₂",
  "PH_sediment" = "Sediment pH",
  "Sable" = "Sand",
  "Taux_MO" = "Organic matter",
  "Temperature" = "Temperature"
)

process_order_N <- c(
  "Nitrification",
  "Nitrate reduction",
  "Denitrification",
  "DNRA",
  "N fixation",
  "NH₄⁺ assimilation"
)

variable_order_N <- c(
  "Conductivity",
  "O₂",
  "Sediment pH",
  "Sand",
  "Organic matter",
  "Temperature"
)

cor_process_env_N <- cor_process_env_N %>%
  mutate(
    Process_label = recode(Process, !!!process_labels_N),
    Variable_label = recode(Variable_env, !!!variable_labels_N),
    Process_label = factor(Process_label, levels = rev(process_order_N)),
    Variable_label = factor(Variable_label, levels = variable_order_N)
  )

# ---------------------------------------------------------
# 5) Figure heatmap azote
# ---------------------------------------------------------

p_N <- ggplot(
  cor_process_env_N,
  aes(
    x = Variable_label,
    y = Process_label,
    fill = Statistic_plot
  )
) +
  geom_tile(
    color = "white",
    linewidth = 0.35
  ) +
  geom_text(
    aes(label = label),
    size = 2.2,
    color = "black"
  ) +
  scale_fill_gradient2(
    low = "#5E4FA2",
    mid = "#F7F4EA",
    high = "#8C9A3E",
    midpoint = 0,
    limits = c(-0.7, 0.7),
    na.value = "white",
    name = expression(rho)
  ) +
  theme_classic(base_size = 8) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 7.5,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 7.2,
      color = "black"
    ),
    axis.title = element_text(size = 8),
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 6.5),
    legend.key.height = unit(0.45, "cm"),
    legend.key.width = unit(0.25, "cm"),
    plot.title = element_text(size = 9.5, face = "bold"),
    plot.subtitle = element_text(size = 7.5),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  labs(
    title = "D. Relations environnement–processus azote significatives",
    subtitle = "2025 uniquement, hors Pierre-Bénite | Spearman, p ajusté < 0,05",
    x = NULL,
    y = NULL
  )

p_N

ggsave(
  file.path(outdir, "Figure_heatmap_processus_azote_env_2025_noPierreBenite_pretty.png"),
  p_N,
  width = 6.8,
  height = 3.6,
  dpi = 600
)


# =========================================================
# Heatmap gradient ACP1 environnemental × processus carbone
# 2025 uniquement + exclusion Pierre-Bénite
# =========================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(grid)

# ---------------------------------------------------------
# 0) Import du gradient synthétique de connectivité
# ---------------------------------------------------------

gradient_file <- file.path(
  out_env,
  "env_gradient_connectivite_ACP1_2025.rds"
)

env_gradient <- readRDS(gradient_file)

# Vérifications rapides
cat("\nAperçu du gradient importé :\n")
print(head(env_gradient))

cat("\nDimensions env_gradient :\n")
print(dim(env_gradient))

cat("\nNombre de Site_ID uniques dans env_gradient :\n")
print(length(unique(env_gradient$Site_ID)))

# ---------------------------------------------------------
# 1) Sécuriser Site_ID dans process_df_C
# ---------------------------------------------------------

process_df_C_grad <- process_df_C %>%
  mutate(
    Annee = as.character(Annee)
  )

if (!"Site_ID" %in% colnames(process_df_C_grad)) {
  process_df_C_grad <- process_df_C_grad %>%
    mutate(
      Site_ID = paste(Annee, Secteur, Lone, Site, sep = "_")
    )
}

# ---------------------------------------------------------
# 2) Préparer la table de gradient
# ---------------------------------------------------------

env_gradient_clean <- env_gradient %>%
  mutate(
    Gradient_connectivite = as.numeric(Gradient_connectivite)
  ) %>%
  select(
    Site_ID,
    Gradient_connectivite
  ) %>%
  distinct()

# Vérification des doublons éventuels
cat("\nNombre de doublons Site_ID dans env_gradient_clean :\n")
print(sum(duplicated(env_gradient_clean$Site_ID)))

# ---------------------------------------------------------
# 3) Ajouter le gradient aux processus carbone
# ---------------------------------------------------------

process_df_C_2 <- process_df_C_grad %>%
  filter(Annee == "2025") %>%
  filter(Secteur != "Pierre-Bénite") %>%
  mutate(
    Abundance = as.numeric(Abundance)
  ) %>%
  left_join(
    env_gradient_clean,
    by = "Site_ID"
  )

# Vérification de la jointure
cat("\nNombre de lignes sans gradient :\n")
print(sum(is.na(process_df_C_2$Gradient_connectivite)))

if (sum(is.na(process_df_C_2$Gradient_connectivite)) > 0) {
  warning("Certaines lignes n'ont pas reçu de Gradient_connectivite. Vérifie la construction de Site_ID.")
  
  cat("\nExemples de Site_ID non appariés :\n")
  print(
    process_df_C_2 %>%
      filter(is.na(Gradient_connectivite)) %>%
      distinct(Site_ID, Secteur, Lone, Site) %>%
      head(20)
  )
}

# ---------------------------------------------------------
# 4) Agrégation à l'échelle Site_ID × Process
# ---------------------------------------------------------
# Important : ton gradient ACP est calculé à l'échelle du site.
# On moyenne donc les abondances des réplicats par site pour éviter
# de pseudo-répliquer la même valeur de gradient.

process_df_C_site <- process_df_C_2 %>%
  filter(!is.na(Gradient_connectivite)) %>%
  group_by(
    Site_ID,
    Process,
    Typologie,
    Secteur,
    Lone,
    Site,
    Gradient_connectivite
  ) %>%
  summarise(
    Abundance = mean(Abundance, na.rm = TRUE),
    .groups = "drop"
  )

cat("\nNombre de sites utilisés :\n")
print(length(unique(process_df_C_site$Site_ID)))

cat("\nNombre de lignes site × processus :\n")
print(nrow(process_df_C_site))

# ---------------------------------------------------------
# 5) Corrélations Spearman :
#    processus carbone ~ gradient ACP1
# ---------------------------------------------------------

cor_process_gradient <- process_df_C_site %>%
  group_by(Process) %>%
  summarise(
    n = sum(complete.cases(Abundance, Gradient_connectivite)),
    Statistic = suppressWarnings(
      cor(
        Abundance,
        Gradient_connectivite,
        method = "spearman",
        use = "complete.obs"
      )
    ),
    p.value = suppressWarnings(
      cor.test(
        Abundance,
        Gradient_connectivite,
        method = "spearman",
        exact = FALSE
      )$p.value
    ),
    .groups = "drop"
  ) %>%
  mutate(
    p.adj = p.adjust(p.value, method = "BH"),
    sig = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01  ~ "**",
      p.adj < 0.05  ~ "*",
      TRUE ~ ""
    ),
    Statistic_plot = ifelse(p.adj < 0.05, Statistic, NA_real_),
    label = ifelse(
      p.adj < 0.05,
      paste0(round(Statistic, 2), sig),
      ""
    ),
    Variable_env = "Gradient_connectivite"
  )

write.csv(
  cor_process_gradient,
  file.path(outdir, "Spearman_process_carbone_vs_gradient_connectivite_ACP1.csv"),
  row.names = FALSE
)

print(cor_process_gradient)

# ---------------------------------------------------------
# 6) Noms propres et ordre
# ---------------------------------------------------------

process_labels <- c(
  "CO2 fixation - Calvin cycle" = "Calvin cycle",
  "CO2 fixation - Wood-Ljungdahl" = "Wood–Ljungdahl",
  "Methanogenesis" = "Methanogenesis",
  "Methane oxidation" = "Methane oxidation",
  "Carbon degradation / central metabolism" = "Carbon degradation",
  "Fermentation" = "Fermentation"
)

process_order <- c(
  "Calvin cycle",
  "Wood–Ljungdahl",
  "Methanogenesis",
  "Methane oxidation",
  "Carbon degradation",
  "Fermentation"
)

cor_process_gradient <- cor_process_gradient %>%
  mutate(
    Process_label = dplyr::recode(Process, !!!process_labels),
    Variable_label = "Gradient de déconnexion\nACP axe 1",
    Process_label = factor(Process_label, levels = rev(process_order)),
    Variable_label = factor(
      Variable_label,
      levels = "Gradient de déconnexion\nACP axe 1"
    )
  )

# ---------------------------------------------------------
# 7) Heatmap gradient × processus carbone
# ---------------------------------------------------------

p_C_gradient <- ggplot(
  cor_process_gradient,
  aes(
    x = Variable_label,
    y = Process_label,
    fill = Statistic_plot
  )
) +
  geom_tile(
    color = "white",
    linewidth = 0.35
  ) +
  geom_text(
    aes(label = label),
    size = 2.4,
    color = "black"
  ) +
  scale_fill_gradient2(
    low = "#5E4FA2",
    mid = "#F7F4EA",
    high = "#8C9A3E",
    midpoint = 0,
    limits = c(-0.8, 0.8),
    na.value = "white",
    name = expression(rho)
  ) +
  theme_classic(base_size = 8) +
  theme(
    axis.text.x = element_text(
      angle = 0,
      hjust = 0.5,
      size = 7.5,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 7.2,
      color = "black"
    ),
    axis.title = element_text(size = 8),
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 6.5),
    legend.key.height = unit(0.45, "cm"),
    legend.key.width = unit(0.25, "cm"),
    plot.title = element_text(size = 9.5, face = "bold"),
    plot.subtitle = element_text(size = 7.5),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  labs(
    title = "Relations gradient environnemental–processus carbone",
    subtitle = "2025 | Spearman, p ajusté < 0,05",
    x = NULL,
    y = NULL
  )

p_C_gradient

ggsave(
  file.path(outdir, "Figure_heatmap_processus_carbone_gradient_ACP1_2025_noPierreBenite.png"),
  p_C_gradient,
  width = 5,
  height = 2,
  dpi = 600
)



# =========================================================
# Figure dédiée : méthanogenèse ~ gradient de connectivité
# =========================================================

library(dplyr)
library(ggplot2)
library(ggrepel)

# ---------------------------------------------------------
# 1) Données réplicats
# ---------------------------------------------------------

methano_sample <- process_df_C_2 %>%
  filter(Process == "Methanogenesis") %>%
  filter(!is.na(Gradient_connectivite)) %>%
  mutate(
    Abundance = as.numeric(Abundance),
    Typologie = factor(
      Typologie,
      levels = c("Eupotamon", "Parapotamon", "Plesiopotamon")
    )
  )

# ---------------------------------------------------------
# 2) Données moyennées par site
# ---------------------------------------------------------

methano_site <- process_df_C_site %>%
  filter(Process == "Methanogenesis") %>%
  mutate(
    Typologie = factor(
      Typologie,
      levels = c("Eupotamon", "Parapotamon", "Plesiopotamon")
    )
  )

# ---------------------------------------------------------
# 3) Corrélation de Spearman (au niveau site)
# ---------------------------------------------------------

test_methano <- cor.test(
  methano_site$Abundance,
  methano_site$Gradient_connectivite,
  method = "spearman",
  exact = FALSE
)

rho_val <- unname(test_methano$estimate)
p_val   <- test_methano$p.value

label_stats <- paste0(
  "Spearman : ",
  "\u03C1 = ", round(rho_val, 2),
  "\n",
  "p = ", signif(p_val, 2)
)

# ---------------------------------------------------------
# 4) Couleurs
# ---------------------------------------------------------



# ---------------------------------------------------------
# 5) Figure
# ---------------------------------------------------------

p_methano_gradient <- ggplot() +
  
  # réplicats / échantillons
  geom_point(
    data = methano_sample,
    aes(
      x = Gradient_connectivite,
      y = Abundance + 1,
      color = Typologie
    ),
    alpha = 0.45,
    size = 2,
    position = position_jitter(width = 0.03, height = 0)
  ) +
  
  # moyenne par site
  geom_point(
    data = methano_site,
    aes(
      x = Gradient_connectivite,
      y = Abundance + 1,
      fill = Typologie
    ),
    shape = 21,
    color = "black",
    stroke = 0.5,
    size = 3.8
  ) +
  
  # tendance
  geom_smooth(
    data = methano_site,
    aes(
      x = Gradient_connectivite,
      y = Abundance + 1
    ),
    method = "lm",
    se = TRUE,
    linewidth = 0.8,
    color = "black"
  ) +
  
  annotate(
    "text",
    x = Inf, y = Inf,
    label = label_stats,
    hjust = 1.05,
    vjust = 1.3,
    size = 3.4
  ) +
  
  scale_color_viridis_d(
    option = "D",
    begin = 0.12,
    end = 0.88,
    name = "Typologie"
  ) +
  scale_fill_viridis_d(
    option = "D",
    begin = 0.12,
    end = 0.88,
    name = "Typologie"
  ) +

  theme_classic(base_size = 12) +
  theme(
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 10),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 10)
  ) +
  labs(
    title = "Relation entre le gradient de déconnexion et la méthanogenèse",
    subtitle = "Points colorés : réplicats | Gros points : moyennes par site",
    x = "Gradient de déconnexion (ACP axe 1)",
    y = "Abondance prédite des gènes de méthanogenèse (log10)"
  )

p_methano_gradient

ggsave(
  file.path(outdir, "Figure_methanogenesis_vs_gradient_connectivite.png"),
  p_methano_gradient,
  width = 6.5,
  height = 4.8,
  dpi = 600
)
