#!/usr/bin/env Rscript

#### CLEANING + DECONTAM + QC ####
# Date   : 18/02/2026
# Projet : RHONECO
#
# Objectif :
# 1) Charger un objet phyloseq
# 2) Identifier les contrôles (PCR/Extraction/Empty)
# 3) Faire des QC de base (profondeur, richesse, composition taxo)
# 4) Estimer un seuil de profondeur (intersection de densités contrôles vs vrais)
# 5) Retirer les réplicats trop peu séquencés
# 6) Retirer les Taxon K=NA ou K=Eukaryota
# 7) Décontaminer (méthode : ASV sur representé dans les controles”)
# 8) Détecter des outliers de réplicats A/B/C (Bray-Curtis) 
# 8.A) Méthode : Itération par distance (Densities_iterations)
# 8.B) Méthode : Seuil fixe
# 9) Pooler les réplicats A/B/C
# 10) Exporter un phyloseq final propre + fichiers QC
#
# Remarque :
# - Le script suppose que les réplicats sont suffixés par _A/_B/_C.
# - Les contrôles sont détectés avec : "-Ctl-", "-Ext-", "-Pcr-", "Empty".

suppressPackageStartupMessages({
  library(phyloseq)
  library(reconPlots)  # curve_intersect()
  library(vegan) # decostand(), vegdist(), metaMDS()
  library(readxl) # metadata excel
})

##### 0) PARAMETERS / CHEMINS ####
cat("=== 0) PARAMÈTRES ===\n")

path <- file.path("D:/RhonEco_MicroBiome")
workdir  <- file.path(path, "Results")
workflow <- "Dada2_Cluster97"

indir    <- file.path(workdir, "6_Formating")
outdir   <- file.path(workdir, "7_Cleanning", workflow)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

ps_file  <- file.path(indir, paste0("PS_", workflow, ".rds"))
metadata <- file.path(path, "Data/MetaData/METADATA_SEDLTS_RHONECO_vérifié.xlsx")
ps <- readRDS(ps_file)

###### Fonctions utilitaires ####


# Retourne une matrice "samples x taxa" (toujours)
get_reads <- function(psx) {
  mat <- as(otu_table(psx), "matrix")
  if (taxa_are_rows(psx)) mat <- t(mat)
  mat
}

# Détection des contrôles selon des patterns dans les noms d’échantillons
detect_controls <- function(sample_ids) {
  idx <- unique(c(
    grep("-Ctl-", sample_ids, ignore.case = TRUE),
    grep("-Ext-", sample_ids, ignore.case = TRUE),
    grep("-Pcr-", sample_ids, ignore.case = TRUE),
    grep("Empty", sample_ids, ignore.case = TRUE)
  ))
  list(
    idx  = idx,
    name = sample_ids[idx],
    idx_pcr = grep("-Pcr-", sample_ids, ignore.case = TRUE),
    idx_ext = grep("-Ext-", sample_ids, ignore.case = TRUE)
  )
}

##### 1) LECTURE DES DONNÉES + STATS DE BASE ####
cat("\n=== 1) CHARGEMENT & STATS ===\n")

reads_raw  <- get_reads(ps)
samp_ids   <- rownames(reads_raw)

cat("Samples :", nrow(reads_raw), "\n")
cat("Taxa    :", ncol(reads_raw), "\n")

##### 2) DÉTECTION DES CONTRÔLES ####
cat("\n=== 2) CONTRÔLES ===\n")

ctrl <- detect_controls(samp_ids)

ctrl_ids <- ctrl$name
pcr_ids  <- samp_ids[ctrl$idx_pcr]
ext_ids  <- samp_ids[ctrl$idx_ext]

cat("Contrôles détectés :", length(ctrl$idx), "\n")
cat(" - PCR             :", length(ctrl$idx_pcr), "\n")
cat(" - Extraction      :", length(ctrl$idx_ext), "\n")

# Couleurs pour QC (barplots, etc.)
col_samp <- rep("grey", length(samp_ids)); names(col_samp) <- samp_ids
col_samp[pcr_ids] <- "purple"
col_samp[ext_ids] <- "green"


##### 3) QC AVANT FILTRES (profondeur + richesse + scatter) ####

cat("\n=== 3) QC AVANT FILTRES ===\n")

depth_raw <- rowSums(reads_raw)
rich_raw  <- rowSums(reads_raw > 0)

pdf(file.path(outdir, "QC_ReadDepth_RAW.pdf"), width = 10, height = 5)
par(mfrow = c(1, 2))
barplot(depth_raw,
        las = 2, col = col_samp, border = col_samp,
        main = "Reads par sample (RAW)", ylab = "Reads")
hist(log10(depth_raw[depth_raw > 0]),
     breaks = 40, col = "lightgrey",
     main = "Distribution log10(reads) (RAW)",
     xlab = "log10(reads)")
dev.off()

pdf(file.path(outdir, "QC_Richness_RAW.pdf"), width = 10, height = 5)
par(mfrow = c(1, 2))
barplot(rich_raw,
        las = 2, col = col_samp, border = col_samp,
        main = "Richesse (#taxa>0) (RAW)", ylab = "Nb taxa")
hist(rich_raw,
     breaks = 40, col = "lightgrey",
     main = "Distribution richesse (RAW)",
     xlab = "Nb taxa > 0")
dev.off()

pdf(file.path(outdir, "QC_ReadDepth_vs_Richness_RAW.pdf"), width = 7, height = 6)
plot(log10(depth_raw + 1), rich_raw,
     pch = 16, cex = 0.9,
     xlab = "log10(reads+1)", ylab = "Richesse (#taxa>0)",
     main = "QC RAW : profondeur vs richesse")
points(log10(depth_raw[pcr_ids] + 1), rich_raw[pcr_ids], pch = 16, col = "purple")
points(log10(depth_raw[ext_ids] + 1), rich_raw[ext_ids], pch = 16, col = "green")
legend("topright",
       legend = c("Autres", "Contrôle PCR", "Contrôle Ext"),
       col = c("black", "purple", "green"), pch = 16, bty = "n")
dev.off()


##### 4) QC COMPOSITION (niveau Class) — si tax_table contient "Class" ####
cat("\n=== 4) QC COMPOSITION (Class) ===\n")

tt <- try(as.data.frame(tax_table(ps)), silent = TRUE)

if (!inherits(tt, "try-error") && "Class" %in% colnames(tt)) {
  
  class_vec <- as.character(tt$Class)
  class_vec[is.na(class_vec) | class_vec == ""] <- "Unclassified"
  names(class_vec) <- rownames(tt)
  
  otu_tax_samp <- as(otu_table(ps), "matrix")
  if (!taxa_are_rows(ps)) otu_tax_samp <- t(otu_tax_samp)  # -> taxa x samples
  
  class_mat <- rowsum(otu_tax_samp, group = class_vec)      # classes x samples
  class_rel <- sweep(class_mat, 2, colSums(class_mat), "/") # relatif
  class_rel[is.na(class_rel)] <- 0
  
  # Top N global + Other
  top_n_class <- 15
  class_sum <- rowSums(class_rel)
  top_class <- names(sort(class_sum, decreasing = TRUE))[seq_len(min(top_n_class, length(class_sum)))]
  
  class_top <- class_rel[top_class, , drop = FALSE]
  rest <- setdiff(rownames(class_rel), top_class)
  if (length(rest)) {
    class_top <- rbind(class_top, Other = colSums(class_rel[rest, , drop = FALSE]))
  }
  
  # Ordonner les samples (alpha)
  ord <- order(colnames(class_top))
  class_top <- class_top[, ord, drop = FALSE]
  samp_ord <- colnames(class_top)
  
  pal <- grDevices::hcl.colors(nrow(class_top), palette = "Spectral")
  
  pdf(file.path(outdir, "QC_Composition_Class_RAW_TopN.pdf"), width = 88, height = 9)
  par(mar = c(14, 4, 4, 2))
  bp <- barplot(class_top,
                col = pal, border = NA, las = 2,
                names.arg = rep("", ncol(class_top)),
                main = paste0("Composition RAW (Class) — Top ", top_n_class, " + Other"),
                ylab = "Abondance relative")
  
  # Labels custom colorés pour contrôles
  y_lab <- -0.03
  for (i in seq_along(bp)) {
    s <- samp_ord[i]
    lab_col <- "black"
    if (s %in% pcr_ids) lab_col <- "purple"
    if (s %in% ext_ids) lab_col <- "green"
    text(bp[i], y_lab, labels = s, srt = 90, adj = 1, xpd = TRUE, cex = 0.55, col = lab_col)
  }
  
  legend("topright", legend = rownames(class_top), fill = pal, cex = 0.7, bty = "n")
  legend("topleft", legend = c("PCR", "Extraction", "Autres"),
         text.col = c("purple", "green", "black"), bty = "n")
  
  dev.off()
  
  cat("QC écrit : QC_Composition_Class_RAW_TopN.pdf\n")
  
} else {
  cat("Tax_table absente ou colonne 'Class' non trouvée -> skip composition.\n")
}


##### 5) SEUIL DE PROFONDEUR (intersection densités contrôles vs vrais) ####
cat("\n=== 5) SEUIL DE PROFONDEUR ===\n")

if (!length(ctrl$idx)) stop("Aucun contrôle détecté : impossible d'estimer le seuil par intersection.")

log_depth_true <- log10(rowSums(reads_raw[-ctrl$idx, , drop = FALSE]))
log_depth_ctrl <- log10(rowSums(reads_raw[ ctrl$idx, , drop = FALSE]))

# Densités sur un support commun
d_true <- density(sort(log_depth_true), from = 1, to = max(log_depth_true))
d_ctrl <- density(sort(log_depth_ctrl), from = 1, to = max(log_depth_true))

df_true <- data.frame(x = d_true$x, y = d_true$y)
df_ctrl <- data.frame(x = d_ctrl$x, y = d_ctrl$y)

inter <- try(curve_intersect(df_ctrl, df_true), silent = TRUE)

thr_log <- NA_real_
if (!inherits(inter, "try-error")) {
  # curve_intersect peut renvoyer une liste (avec $x) ou un vecteur
  if (is.list(inter) && !is.null(inter$x)) thr_log <- suppressWarnings(as.numeric(inter$x[1]))
  if (!is.list(inter)) thr_log <- suppressWarnings(as.numeric(inter[1]))
}

# Si intersection échoue : fallback sur quantile 5% des vrais samples
if (!is.finite(thr_log)) {
  thr_log <- as.numeric(quantile(log_depth_true, 0.05, na.rm = TRUE))
  cat("⚠ Intersection non trouvée -> seuil = quantile 5% des vrais samples.\n")
} else {
  cat("Seuil via intersection densités (contrôles vs vrais).\n")
}

thr_reads <- round(10^thr_log)
cat("Seuil (log10) :", thr_log, "\n")
cat("Seuil (reads) :", thr_reads, "\n")

pdf(file.path(outdir, "QC_DepthThreshold.pdf"))
plot(d_true, main = "Densités profondeur (log10 reads)", xlab = "log10(reads)")
lines(d_ctrl, col = "red")
abline(v = thr_log, lwd = 2)
legend("topright", legend = c("Vrais samples", "Contrôles"),
       lty = 1, col = c("black", "red"), bty = "n")
dev.off()

# Listing des cas “bizarres”
log_depth_all <- log10(depth_raw)
true_ids <- samp_ids[-ctrl$idx]
bad_true <- true_ids[log_depth_all[true_ids] < thr_log]
bad_ctrl <- ctrl_ids[log_depth_all[ctrl_ids] >= thr_log]

writeLines(bad_true, file.path(outdir, "QC_TrueSamples_belowDepthThreshold.txt"))
writeLines(bad_ctrl, file.path(outdir, "QC_Controls_aboveDepthThreshold.txt"))

cat("Vrais samples sous seuil :", length(bad_true), "\n")
print(bad_true)
cat("Contrôles au-dessus seuil :", length(bad_ctrl), "\n")

low_ids <- samp_ids[log_depth_all < thr_log]
low_ids <- setdiff(low_ids, ctrl_ids)  # on garde les contrôles pour la suite (décontam)

cat("Samples non-contrôles retirés :", length(low_ids), "\n")
if (length(low_ids)) print(low_ids)

ps_depth <- prune_samples(!(sample_names(ps) %in% low_ids), ps)

# QC rapide de ce qui est bizarre 
pdf(file.path(outdir, "QC_ReadDepth_vs_Richness_depth.pdf"), width = 7, height = 6)
plot(log10(depth_raw + 1), rich_raw,
     pch = 16, cex = 0.9,
     xlab = "log10(reads+1)", ylab = "Richesse (#taxa>0)",
     main = "QC RAW : profondeur vs richesse")
points(log10(depth_raw[pcr_ids] + 1), rich_raw[pcr_ids], pch = 16, col = "purple")
points(log10(depth_raw[ext_ids] + 1), rich_raw[ext_ids], pch = 16, col = "green")
points(log10(depth_raw[bad_true] + 1), rich_raw[bad_true], pch = 16, col = "orange")
points(log10(depth_raw[bad_ctrl] + 1), rich_raw[bad_ctrl], pch = 16, col = "cyan")
abline(v = thr_log, lwd = 2)
legend("topleft",
       legend = c("Autres", "Contrôle PCR", "Contrôle Ext", "Sample Outlier", "Contrôle Outlier"),
       col = c("black", "purple", "green", "orange", "cyan"), pch = 16, bty = "n")
dev.off()

##### 6) Proportions Kingdom / Domain & (opt : Remove NA ou Eukaryota) ####
cat("\n=== QC TAXO : Proportions Kingdom ===\n")

reads_mat <- get_reads(ps)
tt <- as.data.frame(tax_table(ps))

# colonne Kingdom ou Domain
king_col <- NULL
if ("Kingdom" %in% colnames(tt)) king_col <- "Kingdom"
if (is.null(king_col) && "Domain" %in% colnames(tt)) king_col <- "Domain"
if (is.null(king_col)) stop("Pas de colonne Kingdom/Domain.")

king <- as.character(tt[[king_col]])
king[is.na(king)] <- "Unassigned"

king_trim <- trimws(king)
king_low  <- tolower(king_trim) #Bacteria -> bacteria

# catégories
is_bact <- king_low == "bacteria"
is_arch <- king_low == "archaea"
is_euk  <- grepl("^eukary", king_low)
is_rest <- !(is_bact | is_arch | is_euk)

# reads globaux
total_reads <- sum(reads_mat)

reads_bact <- sum(reads_mat[, is_bact, drop = FALSE])
reads_arch <- sum(reads_mat[, is_arch, drop = FALSE])
reads_euk  <- sum(reads_mat[, is_euk,  drop = FALSE])
reads_rest <- total_reads - (reads_bact + reads_arch + reads_euk)

prop_bact <- reads_bact / total_reads
prop_arch <- reads_arch / total_reads
prop_euk  <- reads_euk  / total_reads
prop_rest <- reads_rest / total_reads

cat("Reads totaux :", total_reads, "\n\n")

cat("Bacteria  :", round(100 * prop_bact, 3), "% | ASV :", sum(is_bact), "\n")
cat("Archaea   :", round(100 * prop_arch, 3), "% | ASV :", sum(is_arch), "\n")
cat("Eukaryota :", round(100 * prop_euk,  3), "% | ASV :", sum(is_euk),  "\n")
cat("Reste     :", round(100 * prop_rest, 3), "% | ASV :", sum(is_rest), "\n")

# sauvegarde propre
df_prop <- data.frame(
  Group = c("Bacteria", "Archaea", "Eukaryota", "Rest"),
  Reads = c(reads_bact, reads_arch, reads_euk, reads_rest),
  Proportion = c(prop_bact, prop_arch, prop_euk, prop_rest)
)

write.table(
  df_prop,
  file = file.path(outdir, "QC_Kingdom_ReadProportions.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Garder uniquement Bacteria + Archaea
keep_taxa <- taxa_names(ps)[is_bact | is_arch]

ps_king <- prune_taxa(keep_taxa, ps)

# optionnel : virer les taxa à 0 partout
ps_king <- prune_taxa(taxa_sums(ps_king) > 0, ps_king)

cat("ps_king (Bacteria+Archaea only):\n")
cat("  Samples:", nsamples(ps_king), "\n")
cat("  Taxa   :", ntaxa(ps_king), "\n")

saveRDS(ps_king, file.path(outdir, "PS_Bacteria_Archaea_only.rds"))


##### 7) DÉCONTAMINATION (taxa dominants des contrôles) ####
cat("\n=== 7) DÉCONTAMINATION ===\n")

# Filtre “faible abondance relative” (aide à la détection de contaminants)
min_rel_for_conta <- 1e-4

# --- matrice samples x taxa
Reads_new <- get_reads(ps)   # samples x taxa (ASV/OTU)

# optionnel : mettre à 0 les occurrences très faibles (par sample)
reads_rel <- vegan::decostand(Reads_new, method = "total", MARGIN = 1)
Reads_new[reads_rel < min_rel_for_conta] <- 0

# --- noms des contrôles (DOIVENT matcher les rownames de Reads_new)
CONTROL_name <- ctrl_ids   # ou ton vecteur de noms de contrôles

# =======================
# function ContaSlayer
# =======================
ContaSlayer <- function(x, y, clust = NULL){
  # x: matrice samples x taxa (reads)
  # y: vecteur de noms de samples contrôles (négatifs)
  if (!requireNamespace("vegan", quietly = TRUE)) stop("Package 'vegan' manquant.")
  if (is.null(rownames(x))) stop("x doit avoir des rownames = noms de samples.")
  if (is.null(colnames(x))) stop("x doit avoir des colnames = noms de taxa.")
  y <- intersect(y, rownames(x))  # sécurité si quelques contrôles n'existent pas
  
  x.fcol <- vegan::decostand(x, method = "total", MARGIN = 2)  # relatif par taxon
  x.max  <- rownames(x.fcol)[apply(x.fcol, 2, which.max)]      # sample max par taxon
  conta  <- colnames(x)[x.max %in% y]                          # taxa dont le max est un contrôle
  unique(conta)
}

# --- appel
conta_taxa <- ContaSlayer(x = Reads_new, y = CONTROL_name)

cat("Taxa contaminants candidats (ContaSlayer) :", length(conta_taxa), "\n")

# head(sumaclust_conta)
# Export taxonomie des contaminants
if (length(conta_taxa)) {
  tax_df <- try(as.data.frame(tax_table(ps_king)), silent = TRUE)
  if (!inherits(tax_df, "try-error")) {
    tax_conta <- tax_df[conta_taxa, , drop = FALSE]
    tax_conta[is.na(tax_conta)] <- "Unclassified"
    write.table(
      tax_conta,
      file = file.path(outdir, "QC_Contaminants_Taxonomy.tsv"),
      sep = "\t", quote = FALSE, col.names = NA
    )
    cat("Fichier écrit :", file.path(outdir, "QC_Contaminants_Taxonomy.tsv"), "\n")
  }
  writeLines(conta_taxa, file.path(outdir, "QC_Contaminants_ContaSlayer.txt"))
}

# reads du jeu complet (RAW) : samples x taxa
reads_full <- get_reads(ps)

conta_taxa2 <- intersect(conta_taxa, colnames(reads_full))
cat("Contaminants présents dans ps (jeu complet) :", length(conta_taxa2), "\n")
conta_taxa2
if (length(conta_taxa2)) {
  
  # --- 1) proportion globale ---
  total_reads_full <- sum(reads_full, na.rm = TRUE)
  conta_reads_full <- sum(reads_full[, conta_taxa2, drop = FALSE], na.rm = TRUE)
  
  prop_global <- conta_reads_full / total_reads_full
  cat("Reads totaux (full)         :", total_reads_full, "\n")
  cat("Reads contaminants (full)   :", conta_reads_full, "\n")
  cat("Proportion globale          :", round(100 * prop_global, 4), "%\n")
  
  write.table(
    data.frame(
      total_reads_full = total_reads_full,
      conta_reads_full = conta_reads_full,
      prop_global = prop_global
    ),
    file = file.path(outdir, "QC_Contaminants_ProportionGlobal.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  
  # --- 2) proportion par sample ---
  depth_full <- rowSums(reads_full, na.rm = TRUE)
  conta_by_sample <- rowSums(reads_full[, conta_taxa2, drop = FALSE], na.rm = TRUE)
  prop_by_sample <- ifelse(depth_full > 0, conta_by_sample / depth_full, NA_real_)
  
  df_sample_conta <- data.frame(
    Sample = rownames(reads_full),
    TotalReads = depth_full,
    ContaReads = conta_by_sample,
    ContaProp = prop_by_sample,
    IsControl = rownames(reads_full) %in% ctrl_ids
  )
  
  # tri: plus forte proportion d’abord
  df_sample_conta <- df_sample_conta[order(df_sample_conta$ContaProp, decreasing = TRUE, na.last = TRUE), ]
  
  write.table(
    df_sample_conta,
    file = file.path(outdir, "QC_Contaminants_ProportionBySample.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  
  # petit plot lisible: distribution des proportions
  pdf(file.path(outdir, "QC_Contaminants_ProportionBySample.pdf"), width = 8, height = 5)
  hist(100 * df_sample_conta$ContaProp[!is.na(df_sample_conta$ContaProp)],
       breaks = 50, col = "lightgrey",
       main = "Proportion de reads contaminants par sample (jeu complet)",
       xlab = "% reads contaminants")
  abline(v = 100 * median(df_sample_conta$ContaProp, na.rm = TRUE), lwd = 2, lty = 2)
  dev.off()
  
  # --- 3) top taxa contaminants (contribution globale) ---
  conta_by_tax <- colSums(reads_full[, conta_taxa2, drop = FALSE], na.rm = TRUE)
  conta_by_tax <- sort(conta_by_tax, decreasing = TRUE)
  
  # AFFICHAGE TAXO + READS (CONSOLE)
  topN <- 30  # change si tu veux
  top_taxa <- names(conta_by_tax)[1:min(topN, length(conta_by_tax))]
  
  tax_df_full <- as.data.frame(tax_table(ps))
  tax_top <- tax_df_full[top_taxa, , drop = FALSE]
  tax_top[is.na(tax_top)] <- "Unclassified"
  
  df_conta_print <- cbind(
    data.frame(
      Taxon = top_taxa,
      Reads = as.numeric(conta_by_tax[top_taxa]),
      PropOfAllReads = as.numeric(conta_by_tax[top_taxa]) / sum(reads_full, na.rm = TRUE),
      PropWithinContaminants = as.numeric(conta_by_tax[top_taxa]) / sum(conta_by_tax),
      stringsAsFactors = FALSE
    ),
    tax_top
  )
  
  cat("\n=== TOP contaminants (taxo + reads) ===\n")
  print(df_conta_print, row.names = FALSE)
  
  # (optionnel) si tu veux juste les lignées dominantes en 1 ligne par taxon:
  # df_conta_print[, c("Taxon","Reads","Phylum","Class","Order","Family","Genus","Species")]
  
  # barplot top 30 (si beaucoup)
  topK <- min(30, nrow(df_conta_print))
  pdf(file.path(outdir, "QC_Contaminants_TopTaxa_Barplot.pdf"), width = 10, height = 6)
  par(mar = c(10, 4, 3, 1))
  barplot(100 * df_conta_print$PropOfAllReads[1:topK],
          names.arg = df_conta_print$Taxon[1:topK],
          las = 2, cex.names = 0.6,
          main = paste0("Top ", topK, " taxa contaminants (part des reads totaux)"),
          ylab = "% des reads totaux")
  dev.off()
  
} else {
  cat("Aucun contaminant (conta_taxa) présent dans le jeu complet -> skip.\n")
}

# --- Suppression des taxa contaminants ---
ps_decont <- prune_taxa(!(taxa_names(ps) %in% conta_taxa), ps) #ps_king

# --- Suppression des samples contrôles ---
ps_decont <- prune_samples(!(sample_names(ps_decont) %in% ctrl_ids), ps_decont)

cat("\n=== DATASET FINAL ===\n")
cat("Samples:", nsamples(ps_decont), "\n")
cat("Taxa   :", ntaxa(ps_decont), "\n")


##### 8A) RÉPLICATS A/B/C + QC :  -- Version 1 ####
cat("\n=== 8) QC RÉPLICATS (A/B/C) — méthode Densities_iterations ===\n")

reads_decont <- get_reads(ps_decont)

# On ne garde que les samples qui sont des réplicats (_A/_B/_C)
is_rep <- grepl("_[ABC]$", rownames(reads_decont))
reads_rep <- reads_decont[is_rep, , drop = FALSE]

cat("Nb samples réplicats (_A/_B/_C) :", nrow(reads_rep), "\n")
if (nrow(reads_rep) < 3) stop("Pas assez de réplicats (_A/_B/_C) pour la QC réplicats.")

# --- groups = ID commun sans suffixe _A/_B/_C (REPLICATES_CLEAN)
groups_rep <- sub("_[ABC]$", "", rownames(reads_rep))
groups_rep <- as.factor(groups_rep)

# --- metabarlist 
metabarlist <- list(
  reads = reads_rep,
  pcrs  = data.frame(row.names = rownames(reads_rep))
)

# ----- fonctions
bray_function <- function(reads) {
  distance_matrix <- vegdist(decostand(reads, method = "total"), method = "bray")
  return(distance_matrix)
}

filter_replicat <- function(sub_matrix, threshold) {
  replicat_to_remove <- character(0)
  
  if (any(sub_matrix > threshold, na.rm = TRUE)) {
    if (nrow(sub_matrix) == 2) {
      replicat_to_remove <- c(replicat_to_remove, rownames(sub_matrix))
    } else {
      worst <- which.max(colSums(sub_matrix, na.rm = TRUE))
      replicat_to_remove <- c(
        replicat_to_remove,
        colnames(sub_matrix)[worst],
        filter_replicat(sub_matrix[-worst, -worst, drop = FALSE], threshold)
      )
    }
  }
  return(replicat_to_remove)
}

pcr_outlier <- function(metabarlist,
                        FUN = bray_function,
                        groups,
                        graphics = TRUE,
                        out_pdf = NULL) {
  
  if (length(groups) != nrow(metabarlist$pcrs)) {
    stop("provided groups should have the length of pcrs")
  }
  
  subset_data <- data.frame(
    groups = groups,
    replicating = TRUE,
    row.names = rownames(metabarlist$pcrs)
  )
  
  # Les samples à 0 reads ne "répliquent" pas
  subset_data[which(rowSums(metabarlist$reads) == 0), "replicating"] <- FALSE
  
  if (graphics && !is.null(out_pdf)) {
    pdf(out_pdf, width = 7, height = 6)
    on.exit(dev.off(), add = TRUE)
  }
  
  iteration <- 0
  repeat {
    iteration <- iteration + 1
    cat("Iteration", iteration, "\n")
    
    # garder seulement les samples encore "replicating"
    matrix_with_replicate <- metabarlist$reads[rownames(subset_data), , drop = FALSE][subset_data$replicating, , drop = FALSE]
    
    function_result <- FUN(matrix_with_replicate)
    if (class(function_result) != "dist") {
      stop("FUN must return object of class 'dist'")
    }
    
    distance_matrix <- as.matrix(function_result)
    
    replicates <- subset_data[rownames(distance_matrix), "groups"]
    within_replicates <- outer(replicates, replicates, FUN = "==") & upper.tri(distance_matrix)
    between_replicates <- outer(replicates, replicates, FUN = "!=") & upper.tri(distance_matrix)
    
    if (length(distance_matrix[within_replicates]) < 2) stop("Too many replicates have been removed (within < 2).")
    if (length(distance_matrix[between_replicates]) < 2) stop("Too many replicates have been removed (between < 2).")
    
    within_density <- density(distance_matrix[within_replicates], from = 0, to = max(distance_matrix), n = 1000)
    between_density <- density(distance_matrix[between_replicates], from = 0, to = max(distance_matrix), n = 1000)
    
    # évite artefacts près de 0
    within_density$x <- within_density$x[-c(1:100)]
    within_density$y <- within_density$y[-c(1:100)]
    between_density$x <- between_density$x[-c(1:100)]
    between_density$y <- between_density$y[-c(1:100)]
    
    # seuil = 1ère abscisse où densité within < densité between
    idx_thr <- min(which(within_density$y < between_density$y))
    threshold_distance <- between_density$x[idx_thr]
    
    if (graphics) {
      plot(within_density$x, within_density$y,
           type = "l", xlab = "Distances", ylab = "Density",
           main = paste("Distances densities iteration", iteration))
      lines(between_density$x, between_density$y, col = "blue")
      abline(v = threshold_distance, col = "red")
      mtext(paste("threshold =", round(threshold_distance, 4)), side = 3, line = 0.2, cex = 0.8)
    }
    
    # groupes à vérifier = ceux qui ont un within > seuil
    need_to_be_checked <- unique(subset_data[
      rownames(which((distance_matrix > threshold_distance) & within_replicates, arr.ind = TRUE)),
      "groups"
    ])
    
    if (length(need_to_be_checked) > 0) {
      for (group in need_to_be_checked) {
        idx <- subset_data[rownames(distance_matrix), "groups"] == group & subset_data[rownames(distance_matrix), "replicating"]
        sub_matrix <- distance_matrix[idx, idx, drop = FALSE]
        
        non_replicating <- filter_replicat(sub_matrix, threshold_distance)
        subset_data$replicating[rownames(subset_data) %in% non_replicating] <- FALSE
      }
    } else {
      break
    }
  }
  
  if (sum(subset_data$replicating == FALSE) / nrow(subset_data) > 0.2) {
    warning("More than 20% of replicates are removed !")
  }
  
  return(subset_data)
}

# ----- RUN méthode 1
OUTLIER_PCR <- pcr_outlier(
  metabarlist,
  FUN = bray_function,
  groups = groups_rep,
  graphics = TRUE,
  out_pdf = file.path(outdir, "QC_Replicate_Densities_iterations.pdf")
)

out_rep <- rownames(OUTLIER_PCR[OUTLIER_PCR$replicating == FALSE, , drop = FALSE])
cat("Outliers détectés (méthode Densities_iterations) :", length(out_rep), "\n")
if (length(out_rep)) print(out_rep)

writeLines(out_rep, file.path(outdir, "QC_ReplicateOutliers_Densities_iterations.txt"))

# NMDS visuel
rep_rel <- decostand(reads_rep, "total")
rep_rel <- rep_rel[, colSums(rep_rel) > 0, drop = FALSE]

nmds <- metaMDS(rep_rel, distance = "bray", trace = FALSE)
site <- scores(nmds, display = "sites")

rep_letter <- sub("^.*_([ABC])$", "\\1", rownames(reads_rep))
col_rep <- rep("black", length(rep_letter))
col_rep[rep_letter == "A"] <- "dodgerblue"
col_rep[rep_letter == "B"] <- "orange"
col_rep[rep_letter == "C"] <- "forestgreen"

pdf(file.path(outdir, "QC_NMDS_REPLICATES_Density_Iteration.pdf"), width = 7, height = 6)
plot(site[, 1], site[, 2],
     pch = 16, col = col_rep, cex = 1.2,
     xlab = "NMDS1", ylab = "NMDS2",
     main = paste0("NMDS réplicats (Bray) — Stress=", round(nmds$stress, 3)))

# relier A->B->C par groupe
grp <- sub("_[ABC]$", "", rownames(reads_rep))
for (g in unique(grp)) {
  idx <- which(grp == g)
  if (length(idx) > 1) {
    idx <- idx[order(rep_letter[idx])]
    lines(site[idx, 1], site[idx, 2], col = "grey40")
  }
}

# surligner outliers
if (length(out_rep)) {
  idxo <- match(out_rep, rownames(site))
  points(site[idxo, 1], site[idxo, 2], pch = 21, bg = "red", cex = 1.6)
}

legend("topright",
       legend = c("A", "B", "C", "Outlier"),
       col = c("dodgerblue", "orange", "forestgreen", "red"),
       pch = c(16, 16, 16, 21), pt.bg = c(NA, NA, NA, "red"), bty = "n")
dev.off()

bad_true_id <- intersect(bad_true, out_rep)

# QC rapide de ce qui est outlier 
pdf(file.path(outdir, "QC_ReadDepth_vs_Richness_depth_outlier.pdf"), width = 7, height = 6)
plot(log10(depth_raw + 1), rich_raw,
     pch = 16, cex = 0.9,
     xlab = "log10(reads+1)", ylab = "Richesse (taxa)",
     main = "QC RAW : profondeur vs richesse")
points(log10(depth_raw[pcr_ids] + 1), rich_raw[pcr_ids], pch = 16, col = "purple")
points(log10(depth_raw[ext_ids] + 1), rich_raw[ext_ids], pch = 16, col = "green")
points(log10(depth_raw[bad_true] + 1), rich_raw[bad_true], pch = 16, col = "orange")
points(log10(depth_raw[bad_ctrl] + 1), rich_raw[bad_ctrl], pch = 16, col = "cyan")
points(log10(depth_raw[out_rep] + 1), rich_raw[out_rep], pch = 16, col = "red")
points(log10(depth_raw[bad_true_id] + 1), rich_raw[bad_true_id], pch = 16, col = "blue")

abline(v = thr_log, lwd = 2)
legend("topleft",
       legend = c("Autres", "Contrôle PCR", "Contrôle Ext", "Sample Outlier", "Contrôle Outlier", "Replicat Outlier", "Replicat Outlier ok"),
       col = c("black", "purple", "green", "orange", "cyan", "red", "blue"), pch = 16, bty = "n")
dev.off()

# QC phyloseq : retirer contrôles + "bad" et NMDS en surlignant out_rep

cat("\n=== QC: build ps_QC (remove PCR/EXT/BAD_TRUE/BAD_CTRL) ===\n")

# ---- 1) Construire ps_QC
# (ici tu pars de ps_deconta, i.e. déjà sans taxa contaminants)
remove_ids <- unique(c(pcr_ids, ext_ids, bad_true_id, bad_ctrl))

remove_present <- intersect(remove_ids, sample_names(ps_decont))
cat("Samples à retirer (demandés) :", length(remove_ids), "\n")
cat("Samples à retirer (présents) :", length(remove_present), "\n")

ps_QC <- prune_samples(!(sample_names(ps_decont) %in% remove_present), ps_decont)

# optionnel mais conseillé : virer taxa à 0 après suppression de samples
ps_QC <- prune_taxa(taxa_sums(ps_QC) > 0, ps_QC)

cat("ps_QC:\n")
cat("  Samples:", nsamples(ps_QC), "\n")
cat("  Taxa   :", ntaxa(ps_QC), "\n")

# ---- 2) out_rep restant dans ps_QC
out_rep_keep <- intersect(out_rep, sample_names(ps_QC))
cat("Outliers (out_rep) restants dans ps_QC :", length(out_rep_keep), "\n")

# ---- 3) NMDS Bray-Curtis sur ps_QC
cat("\n=== NMDS (Bray) sur ps_QC ===\n")

reads_qc <- get_reads(ps_QC)  # samples x taxa
# relative abundance par sample
qc_rel <- decostand(reads_qc, method = "total", MARGIN = 1)

# enlever taxa vides (sécurité)
qc_rel <- qc_rel[, colSums(qc_rel) > 0, drop = FALSE]

# NMDS
nmds <- metaMDS(qc_rel, distance = "bray", trace = TRUE)
site <- scores(nmds, display = "sites")

# ---- 4) Couleurs réplicats A/B/C si suffixe _A/_B/_C
rep_letter <- sub("^.*_([ABC])$", "\\1", rownames(site))
is_rep_abc <- grepl("_[ABC]$", rownames(site))

col_rep <- rep("black", nrow(site))
col_rep[is_rep_abc & rep_letter == "A"] <- "dodgerblue"
col_rep[is_rep_abc & rep_letter == "B"] <- "orange"
col_rep[is_rep_abc & rep_letter == "C"] <- "forestgreen"

# ---- 5) Plot + liens + surlignage outliers
pdf(file.path(outdir, "QC_NMDS_QC_Outlier.pdf"), width = 7, height = 6)
plot(site[, 1], site[, 2],
     pch = 16, col = col_rep, cex = 1.2,
     xlab = "NMDS1", ylab = "NMDS2",
     main = paste0("NMDS (Bray) — ps_QC — Stress=", round(nmds$stress, 3)))

# relier A->B->C par groupe (si format *_A *_B *_C)
if (any(is_rep_abc)) {
  grp <- sub("_[ABC]$", "", rownames(site))
  for (g in unique(grp[is_rep_abc])) {
    idx <- which(grp == g & is_rep_abc)
    if (length(idx) > 1) {
      idx <- idx[order(rep_letter[idx])]
      lines(site[idx, 1], site[idx, 2], col = "grey40")
    }
  }
}

# surligner out_rep restant
if (length(out_rep_keep)) {
  idxo <- match(out_rep_keep, rownames(site))
  points(site[idxo, 1], site[idxo, 2], pch = 21, bg = "red", cex = 1.7)
  #text(site[idxo, 1], site[idxo, 2], labels = out_rep_keep, pos = 3, cex = 0.6)
}

legend("topleft",
       legend = c("A", "B", "C", "Outlier"),
       col = c("dodgerblue", "orange", "forestgreen", "red"),
       pch = c(16, 16, 16, 16, 21),
       pt.bg = c(NA, NA, NA, NA, "red"),
       bty = "n")
dev.off()

# QC composition
tt <- try(as.data.frame(tax_table(ps)), silent = TRUE)

if (!inherits(tt, "try-error") && "Class" %in% colnames(tt)) {
  
  class_vec <- as.character(tt$Class)
  class_vec[is.na(class_vec) | class_vec == ""] <- "Unclassified"
  names(class_vec) <- rownames(tt)
  
  otu_tax_samp <- as(otu_table(ps), "matrix")
  if (!taxa_are_rows(ps)) otu_tax_samp <- t(otu_tax_samp)  # -> taxa x samples
  
  class_mat <- rowsum(otu_tax_samp, group = class_vec)      # classes x samples
  class_rel <- sweep(class_mat, 2, colSums(class_mat), "/") # relatif
  class_rel[is.na(class_rel)] <- 0
  
  # Top N global + Other
  top_n_class <- 15
  class_sum <- rowSums(class_rel)
  top_class <- names(sort(class_sum, decreasing = TRUE))[seq_len(min(top_n_class, length(class_sum)))]
  
  class_top <- class_rel[top_class, , drop = FALSE]
  rest <- setdiff(rownames(class_rel), top_class)
  if (length(rest)) {
    class_top <- rbind(class_top, Other = colSums(class_rel[rest, , drop = FALSE]))
  }
  
  # Ordonner les samples (alpha)
  ord <- order(colnames(class_top))
  class_top <- class_top[, ord, drop = FALSE]
  samp_ord <- colnames(class_top)
  
  pal <- grDevices::hcl.colors(nrow(class_top), palette = "Spectral")
  
  pdf(file.path(outdir, "QC_Composition_Class_QC_TopN.pdf"), width = 88, height = 9)
  par(mar = c(14, 4, 4, 2))
  bp <- barplot(class_top,
                col = pal, border = NA, las = 2,
                names.arg = rep("", ncol(class_top)),
                main = paste0("Composition RAW (Class) — Top ", top_n_class, " + Other"),
                ylab = "Abondance relative")
  
  # Labels custom QC
  y_lab <- -0.03
  
  for (i in seq_along(bp)) {
    s <- samp_ord[i]
    lab_col <- "black"   # défaut = normal
    if (s %in% pcr_ids) lab_col <- "purple"
    if (s %in% ext_ids) lab_col <- "green"
    if (s %in% out_rep)  lab_col <- "red"
    if (s %in% bad_true) lab_col <- "blue"
    text(bp[i], y_lab,
         labels = s,
         srt = 90, adj = 1, xpd = TRUE,
         cex = 0.55, col = lab_col)
  }
  
  legend("topright", legend = rownames(class_top), fill = pal, cex = 0.7, bty = "n")
  legend("topleft", legend = c("PCR", "Extraction", "Outlier", "Vrai Outlier", "Autres"),
         text.col = c("purple", "green", "red", "blue", "black"), bty = "n")
  
  dev.off()
  
  cat("QC écrit : QC_Composition_Class_QC_TopN.pdf\n")
  
} else {
  cat("Tax_table absente ou colonne 'Class' non trouvée -> skip composition.\n")
}

# suprression des samples outlier vrai
cat("Samples après retrait outliers vrai :", nsamples(ps_QC), "\n")

# suprression des samples outlier detecté avec la méthode 1
ps_rep <- prune_samples(!(sample_names(ps_decont) %in% out_rep), ps_decont)
cat("Samples après retrait outliers identifié :", nsamples(ps_rep), "\n")



##### 8B) RÉPLICATS A/B/C + QC :  -- Version 2 ####

cat("\n=== 9) QC RÉPLICATS (A/B/C) ===\n")

reads_decont <- get_reads(ps_decont)

# On retire les contrôles pour calculer les distances de réplicats
reads_noctrl <- reads_decont[!(rownames(reads_decont) %in% ctrl_ids), , drop = FALSE]

is_rep <- grepl("_[ABC]$", rownames(reads_noctrl))
reads_rep <- reads_noctrl[is_rep, , drop = FALSE]

cat("Nb samples réplicats (_A/_B/_C) :", nrow(reads_rep), "\n")
if (nrow(reads_rep) < 3) stop("Pas assez de réplicats (_A/_B/_C) pour la QC réplicats.")

# Groupe = même sample sans suffixe _A/_B/_C
grp <- sub("_[ABC]$", "", rownames(reads_rep))
if (all(table(grp) < 2)) stop("Aucun groupe de réplicats avec >= 2 samples.")

# Distances Bray sur abondances relatives
rep_rel <- decostand(reads_rep, "total")
rep_rel <- rep_rel[, colSums(rep_rel) > 0, drop = FALSE]  # safe : retire taxa vides

dist_bray <- as.matrix(vegdist(rep_rel, method = "bray"))

mask_within  <- outer(grp, grp, "==") & upper.tri(dist_bray)
mask_between <- outer(grp, grp, "!=") & upper.tri(dist_bray)

d_within  <- dist_bray[mask_within]
d_between <- dist_bray[mask_between]
if (!length(d_within)) stop("Aucune paire within : vérifier le format des noms (_A/_B/_C).")

# Outliers de réplicats : seuil = quantile 95% des distances within (mêmes groupes de réplicats)
q_within <- 0.99

thr_rep <- as.numeric(quantile(d_within, q_within, na.rm = TRUE))
cat("Seuil outlier réplicat : Q", q_within*100, "% within =", thr_rep, "\n", sep = "")

# Score par sample = distance moyenne aux “mates” (même groupe)
rep_score <- rep(NA_real_, nrow(dist_bray))
names(rep_score) <- rownames(dist_bray)

for (i in seq_len(nrow(dist_bray))) {
  mates <- which(grp == grp[i] & seq_len(nrow(dist_bray)) != i)
  if (length(mates)) rep_score[i] <- mean(dist_bray[i, mates], na.rm = TRUE)
}

out_rep <- names(rep_score)[which(rep_score > thr_rep)]
out_rep <- out_rep[!is.na(out_rep)]
cat("Outliers détectés :", length(out_rep), "\n")
if (length(out_rep)) print(out_rep)

# Histogramme distances within/between
pdf(file.path(outdir, "QC_ReplicateDistances.pdf"), width = 8, height = 6)
hist(d_between, breaks = 60, col = "grey",
     main = "Distances Bray-Curtis : between vs within",
     xlab = "distance")
hist(d_within, breaks = 60, col = "red", add = TRUE)
abline(v = thr_rep, lwd = 2)
legend("topright",
       legend = c("Between", "Within", "Seuil"),
       fill   = c("grey", "red", NA),
       border = NA, bty = "n")
dev.off()

# NMDS réplicats (visual QC)
nmds <- metaMDS(rep_rel, distance = "bray", trace = FALSE)
site <- scores(nmds, display = "sites")

rep_letter <- sub("^.*_([ABC])$", "\\1", rownames(reads_rep))
col_rep <- rep("black", length(rep_letter))
col_rep[rep_letter == "A"] <- "dodgerblue"
col_rep[rep_letter == "B"] <- "orange"
col_rep[rep_letter == "C"] <- "forestgreen"

pdf(file.path(outdir, "QC_NMDS_REPLICATES.pdf"), width = 7, height = 6)
plot(site[, 1], site[, 2],
     pch = 16, col = col_rep, cex = 1.2,
     xlab = "NMDS1", ylab = "NMDS2",
     main = paste0("NMDS réplicats (Bray) — Stress=", round(nmds$stress, 3)))

# Relier les réplicats d’un même groupe
for (g in unique(grp)) {
  idx <- which(grp == g)
  if (length(idx) > 1) {
    idx <- idx[order(rep_letter[idx])]  # A -> B -> C
    lines(site[idx, 1], site[idx, 2], col = "grey40")
  }
}

legend("topright",
       legend = c("A", "B", "C"),
       col = c("dodgerblue", "orange", "forestgreen"),
       pch = 16, bty = "n")
dev.off()


##### 9) RETRAIT DES OUTLIERS + QC PROFONDEUR (highlight) ####

cat("\n=== 9) RETRAIT OUTLIERS + QC HIGHLIGHT ===\n")

ps_rep <- prune_samples(!(sample_names(ps_decont) %in% out_rep), ps_decont)
cat("Samples après retrait outliers :", nsamples(ps_rep), "\n")

# QC profondeur avec surlignage contrôles + outliers
depth_all <- depth_raw
names(depth_all) <- samp_ids

col_depth <- rep("grey", length(samp_ids)); names(col_depth) <- samp_ids
col_depth[ext_ids] <- "green"
col_depth[pcr_ids] <- "purple"
col_depth[out_rep] <- "red"

ord <- order(depth_all, decreasing = FALSE, na.last = TRUE)

pdf(file.path(outdir, "QC_ReadDepth_AllSamples_Highlight.pdf"), width = 11, height = 6)
par(mfrow = c(1, 2), mar = c(5, 4, 3, 1))

barplot(depth_all[ord],
        col = col_depth[ord], border = col_depth[ord],
        las = 2, cex.names = 0.3,
        main = "Reads par sample (tous) — highlight",
        ylab = "Reads")
legend("topleft",
       legend = c("Autres", "Contrôle Ext", "Contrôle PCR", "Outlier réplicat"),
       fill = c("grey", "green", "purple", "red"),
       border = NA, bty = "n")

hist(log10(depth_all + 1), breaks = 50,
     col = "lightgrey",
     main = "Distribution log10(reads+1) (tous)",
     xlab = "log10(reads+1)")
dev.off()



##### 10) POOL DES RÉPLICATS (_A/_B/_C) #####
cat("\n=== 10) POOL RÉPLICATS ===\n")

reads_keep <- get_reads(ps_rep) #ps_rep

if (any(grepl("_[ABC]$", rownames(reads_keep)))) {
  pool_id <- sub("_[ABC]$", "", rownames(reads_keep))
  reads_pool <- rowsum(reads_keep, group = pool_id)
} else {
  reads_pool <- reads_keep
}

cat("Samples après pooling :", nrow(reads_pool), "\n")

ps_pool <- phyloseq(
  otu_table(reads_pool, taxa_are_rows = FALSE),
  tax_table(ps_rep) #ps_rep
)

ps_pool
##### 11) RECONSTRUCTION PHYLOSEQ FINAL + SAVE ####
cat("\n=== 12) PHYLOSEQ FINAL + SAVE ===\n")

ps_pool
ps

# Conserver les séquences si présentes dans l’objet initial ##ps_rep
if (!is.null(refseq(ps_QC, errorIfNULL = FALSE))) {
  ps_pool <- merge_phyloseq(ps_pool, refseq(ps_QC))
}

cat("Objet final :\n")
cat(" - Samples :", nsamples(ps_pool), "\n")
cat(" - Taxa    :", ntaxa(ps_pool), "\n")

meta <- read_excel(metadata, sheet = 6)
meta <- as.data.frame(meta)
meta_clean <- meta[, c(
  "Sample_ID",
  "Annee",
  "Secteur",
  "Lone",
  "Site",
  "Replicat",
  "Typologie",
  "Date",
  "Latitude",
  "Longitude",
  "PH_eau",
  "PH_sediment",
  "Temperature",
  "Cond",
  "O2_conc",
  "O2%",
  "Prof",
  "Taux_MO",
  "Teneur_globale",
  "Argile",
  "Limon",
  "Sable",
  "Texture",
  "Periode"
)]

meta <- meta_clean[!is.na(meta_clean$Sample_ID), ]
rownames(meta) <- meta$Sample_ID

ps_ids <- sample_names(ps_pool)
ps_ids_clean <- ps_ids |>
  sub("_S[0-9]+_L001$", "", x = _) |>
  gsub("-", "_", x = _)
sample_names(ps_pool) <- ps_ids_clean
sample_names(ps_pool)

# RENAME :
# ---------------------------------------------------------
# Remplacement manuel avec table de correspondance
# ---------------------------------------------------------
# Crée un tableau ancien_nom -> nouveau_nom
rename_table <- data.frame(
  old = c(
    #"RH24_SEDLTS_REPU_AM_CE",
    "RH24_SEDLTS_REPU_AV_CEbis",
    "RH24_SEDLTS_REPU_AV_RD",
    "RH24_SEDLTS_REPU_AM_RG"
  ),
  new = c(
    #"RH24_SEDLTS_REPU_AM_CEbis",
    "RH24_SEDLTS_REPU_AV_RD",
    "RH24_SEDLTS_REPU_AM_RG",
    "RH24_SEDLTS_REPU_AM_CE"
  ),
  stringsAsFactors = FALSE
)

# Vérifications
missing_old <- setdiff(rename_table$old, sample_names(ps_pool))
if (length(missing_old) > 0) {
  stop("Ces anciens noms sont absents de ps_pool : ", paste(missing_old, collapse = ", "))
}

if (anyDuplicated(rename_table$new)) {
  stop("Des doublons existent dans les nouveaux noms.")
}

# Étape 1 : renommer vers des noms temporaires
tmp_names <- paste0(rename_table$old, "__TMP_RENAME__")

new_names <- sample_names(ps_pool)

for (i in seq_len(nrow(rename_table))) {
  new_names[new_names == rename_table$old[i]] <- tmp_names[i]
}

# Étape 2 : remplacer les temporaires par les noms finaux
for (i in seq_len(nrow(rename_table))) {
  new_names[new_names == tmp_names[i]] <- rename_table$new[i]
}

# Vérification finale : pas de doublons
if (anyDuplicated(new_names)) {
  stop("Le renommage final crée des doublons dans sample_names(ps_pool).")
}

sample_names(ps_pool) <- new_names

# Contrôle
sample_names(ps_pool)[grep("REPU", sample_names(ps_pool))]

###

sample_data(ps_pool) <- sample_data(meta)
head(sample_data(ps_pool))

setdiff(rownames(meta), sample_names(ps_pool))
setdiff(sample_names(ps_pool), rownames(meta))


###### TEST : Filtrage des ASV rares / bruit



# ---------------------------------------------------------
# Filtre ASV rares : max abondance relative >= 0.01%
# ---------------------------------------------------------

threshold <- 0.0001  # 0.01%

otu <- as(otu_table(ps_pool), "matrix")

# ASV en lignes, samples en colonnes
if (!taxa_are_rows(ps_pool)) {
  otu <- t(otu)
}

# abondances relatives par échantillon
otu_rel <- sweep(otu, 2, colSums(otu), FUN = "/")

# maximum d’abondance relative atteint par chaque ASV
max_rel_abund <- apply(otu_rel, 1, max, na.rm = TRUE)

# retirer les ASV dont le maximum est < 0.01%
keep_taxa <- max_rel_abund >= threshold

ps_filt_prop <- prune_taxa(keep_taxa, ps_pool)

cat("Taxa avant filtre :", ntaxa(ps_pool), "\n")
cat("Reads avant :", sum(otu_table(ps_pool)), "\n")

cat("Taxa après filtre max rel. abundance >= 0.01% :", ntaxa(ps_filt_prop), "\n")
cat("Reads après :", sum(otu_table(ps_filt_prop)), "\n")
cat("Taxa retirés :", ntaxa(ps_pool) - ntaxa(ps_filt_prop), "\n")

ps_filt_prop


# 
# 
# 
# 
# 
# 
# 
# 
# # Filtre 0.01% par échantillon
# 
# threshold <- 0.0001  # 0.01%
# 
# otu <- as(otu_table(ps_pool), "matrix")
# 
# # gérer orientation
# if (!taxa_are_rows(ps_pool)) {
#   otu <- t(otu)
# }
# 
# # calcul des proportions par échantillon
# otu_rel <- sweep(otu, 2, colSums(otu), FUN = "/")
# 
# # garder ASV si >= 0.01% dans au moins 1 sample
# keep_taxa <- apply(otu_rel, 1, function(x) any(x >= threshold))
# 
# ps_filt_prop <- prune_taxa(keep_taxa, ps_pool)
# 
# cat("Taxa avant filtre :", ntaxa(ps_pool), "\n")
# reads_before <- sum(otu_table(ps_pool))
# cat("Reads avant :", reads_before, "\n")
# 
# cat("Taxa après filtre 0.01% :", ntaxa(ps_filt_prop), "\n")
# reads_after <- sum(otu_table(ps_filt_prop))
# cat("Reads après :", reads_after, "\n")
# 
# # ---------------------------------------------------------
# # Filtre prévalence : garder les ASV présents dans >= 2 samples
# # ---------------------------------------------------------
# 
# min_prevalence <- 2
# 
# otu <- as(otu_table(ps_filt_prop), "matrix")
# 
# # mettre les ASV en lignes si nécessaire
# if (!taxa_are_rows(ps_filt_prop)) {
#   otu <- t(otu)
# }
# 
# prev_asv <- rowSums(otu > 0)
# 
# # sécurité
# stopifnot(length(prev_asv) == ntaxa(ps_filt_prop))
# stopifnot(all(names(prev_asv) == taxa_names(ps_filt_prop)))
# 
# ps_filt <- prune_taxa(prev_asv >= min_prevalence, ps_filt_prop)
# 
# cat("Taxa après filtre prévalence >=", min_prevalence, "samples :", ntaxa(ps_filt), "\n")
# reads_after <- sum(otu_table(ps_filt))
# cat("Reads après :", reads_after, "\n")
# 
# # ---------------------------------------------------------
# # Fonction comptage taxonomique
# # ---------------------------------------------------------
# 
# count_taxa <- function(ps, rank) {
#   tax <- as.data.frame(tax_table(ps))
#   length(unique(na.omit(tax[[rank]])))
# }
# 
# ranks <- c("Phylum", "Class", "Order", "Family", "Genus")
# 
# # ---------------------------------------------------------
# # Comptage
# # ---------------------------------------------------------
# 
# before <- sapply(ranks, function(r) count_taxa(ps_pool, r))
# after_prop <- sapply(ranks, function(r) count_taxa(ps_filt_prop, r))
# after_prev <- sapply(ranks, function(r) count_taxa(ps_filt, r))
# 
# # ---------------------------------------------------------
# # Tableau comparatif
# # ---------------------------------------------------------
# 
# tax_compare <- data.frame(
#   Rank = ranks,
#   Before = before,
#   After_0.01 = after_prop,
#   After_0.01_prev2 = after_prev
# )
# 
# # pertes
# tax_compare$Loss_0.01 <- tax_compare$Before - tax_compare$After_0.01
# tax_compare$Loss_0.01_perc <- round(tax_compare$Loss_0.01 / tax_compare$Before * 100, 2)
# 
# tax_compare$Loss_prev2 <- tax_compare$Before - tax_compare$After_0.01_prev2
# tax_compare$Loss_prev2_perc <- round(tax_compare$Loss_prev2 / tax_compare$Before * 100, 2)
# 
# tax_compare

### Ici, on choisi donc de faire juste un filtre de 0.01% par échantillon

# ---------------------------------------------------------
# Ajout metadata
# ---------------------------------------------------------

sample_data(ps_filt_prop) <- sample_data(meta)

head(sample_data(ps_filt_prop))

setdiff(rownames(meta), sample_names(ps_filt_prop))
setdiff(sample_names(ps_filt_prop), rownames(meta))

# transformer les noms de réplicats outliers en Sample_ID agrégés
out_samples <- out_rep |>
  sub("_S[0-9]+_L001_[A-Z]$", "", x = _) |>
  gsub("-", "_", x = _)

out_samples <- unique(out_samples)

# échantillons de meta absents du phyloseq
missing_meta <- setdiff(rownames(meta), sample_names(ps_filt_prop))

# vérifier si les absents correspondent aux outliers
missing_meta
setdiff(missing_meta, out_samples)
intersect(missing_meta, out_samples)

meta_filt <- meta[sample_names(ps_filt_prop), , drop = FALSE]

stopifnot(identical(rownames(meta_filt), sample_names(ps_filt_prop)))

sample_data(ps_filt_prop) <- sample_data(meta_filt)

# ---------------------------------------------------------
# Objet final
# ---------------------------------------------------------

ps_final <- ps_filt_prop
ps_final

saveRDS(ps_final, file.path(outdir, paste0("PS_", workflow, "_final.rds")))
cat("\nDONE : PS_FINAL.rds\n")

# ########################################################### #
# ########################################################### #

save.image(file = file.path("D:/RhonEco_MicroBiome/Scripts/Traitement/7_Cleanning/Cleanning.RData"))
load(file = file.path("D:/RhonEco_MicroBiome/Scripts/Traitement/7_Cleanning/Cleanning.RData"))

# ########################################################### #
# ########################################################### #

# FIN du SCRIPT #

# ########################################################### #
# ########################################################### #
# ########################################################### #
# ########################################################### #
# ########################################################### #
# ########################################################### #
# ########################################################### #
# ########################################################### #
# ########################################################### #
# ########################################################### #
# ########################################################### #


##### PCoA ####

library(phyloseq)
library(vegan)
library(ggplot2)

# 0) Extraire OTU (samples x taxa) + metadata
otu <- as(otu_table(ps_final), "matrix")
if (taxa_are_rows(ps_final)) otu <- t(otu)

meta <- data.frame(sample_data(ps_final), stringsAsFactors = FALSE)
stopifnot(all(c("Secteur", "Lone", "Typologie") %in% colnames(meta)))

# Sécurité: samples communs
common <- intersect(rownames(otu), rownames(meta))
otu  <- otu[common, , drop = FALSE]
meta <- meta[common, , drop = FALSE]

# Retire samples sans reads
keep <- rowSums(otu) > 0
otu  <- otu[keep, , drop = FALSE]
meta <- meta[keep, , drop = FALSE]

# Optionnel (recommandé): virer taxa ultra rares pour stabiliser Bray
# ex: garder taxa présentes dans >= 3 échantillons
prev <- colSums(otu > 0)
otu  <- otu[, prev >= 1, drop = FALSE]

library(phyloseq)
library(vegan)
library(ggplot2)

# 1) OTU table -> bray -> PCoA (communautés)
ps0 <- prune_samples(sample_sums(ps_final) > 0, ps_final)

otu <- as(otu_table(ps0), "matrix")
if (taxa_are_rows(ps0)) otu <- t(otu)                 # samples x taxa
otu_rel <- decostand(otu, method = "total")           # relatif par sample (recommandé)

bray <- vegdist(otu_rel, method = "bray")
pcoa <- cmdscale(bray, k = 2, eig = TRUE)

scores <- as.data.frame(pcoa$points)
colnames(scores) <- c("Axis.1", "Axis.2")
scores$SampleID <- rownames(scores)

# 2) Variables physico-chimiques (extraites du sample_data de ps_final)
meta <- as.data.frame(sample_data(ps0))
meta$SampleID <- rownames(meta)

env_vars <- c("PH_eau","PH_sediment","Temperature","Cond","O2_conc","O2.","Prof",
              "Taux_MO","Teneur_globale","Argile","Limon","Sable")

env <- meta[, env_vars, drop = FALSE]
env <- as.data.frame(lapply(env, as.numeric))

# scores = points PCoA (tous les samples)
# envfit sur subset complet
scores_all <- scores
env_ok <- complete.cases(env)

fit <- envfit(cbind(scores_all[env_ok,"Axis.1"], scores_all[env_ok,"Axis.2"]) ~ .,
              data = env[env_ok, ], permutations = 999)

ar <- as.data.frame(scores(fit, display="vectors"))
ar$var <- rownames(ar)
ar$p <- fit$vectors$pvals
ar <- ar[ar$p < 0.05, , drop = FALSE]
colnames(ar)[1:2] <- c("v1","v2")

mult <- 0.5

ggplot(scores_all, aes(Axis.1, Axis.2)) +
  geom_point(aes(color = meta$Secteur, shape = meta$Typologie), size = 2.3, alpha = 0.85) +
  stat_ellipse(aes(group = meta$Lone), level = 0.68, linewidth = 0.6, show.legend = FALSE) +
  geom_segment(data = ar, aes(x=0,y=0,xend=v1*mult,yend=v2*mult),
               inherit.aes = FALSE, arrow = arrow(length = unit(0.2,"cm")),
               linewidth = 0.7) +
  geom_text(data = ar, aes(x=v1*mult,y=v2*mult,label=var),
            inherit.aes = FALSE, fontface="bold", size=3, vjust=-0.6) +
  theme_bw()

ggplot(scores_all, aes(Axis.1, Axis.2)) +
  stat_ellipse(aes(group = meta$Secteur), level = 0.68,
               linewidth = 0.6, show.legend = FALSE) +
  geom_point(aes(color = meta$Lone, shape = meta$Typologie), size = 2.3, alpha = 0.85) +
  theme_bw() +
  labs(title = "PCoA Bray — couleur = Lone, shape = Typologie, ellipses = Secteur")

ggplot(scores_all, aes(Axis.1, Axis.2)) +
  stat_ellipse(aes(group = meta$Secteur), level = 0.68, linewidth = 0.6) +
  geom_point(aes(color = meta$Lone, shape = meta$Typologie), size = 2.0, alpha = 0.8, show.legend = TRUE) +
  theme_bw() +
  facet_wrap(~ meta$Secteur) +
  labs(title = "PCoA Bray — Lone (couleur), ellipses Secteur (facetté)")

library(ggplot2)

# ----------------------------
# 1) Dataframe unique (scores + meta alignés)
# ----------------------------
dfp <- data.frame(
  Axis.1    = scores_all$Axis.1,
  Axis.2    = scores_all$Axis.2,
  Secteur   = meta[rownames(scores_all), "Secteur"],
  Lone      = meta[rownames(scores_all), "Lone"],
  Typologie = meta[rownames(scores_all), "Typologie"],
  row.names = rownames(scores_all),
  check.names = FALSE
)

dfp <- dfp[!is.na(dfp$Secteur) & !is.na(dfp$Lone), , drop = FALSE]

# ----------------------------
# 2) Palette maison hiérarchique Secteur -> Lone
# ----------------------------

# Fonction pour éclaircir/assombrir une couleur (k>0 = plus clair, k<0 = plus foncé)
shade <- function(col, k){
  rgb <- grDevices::col2rgb(col) / 255
  if (k >= 0) out <- rgb + (1 - rgb) * k else out <- rgb * (1 + k)
  out[out < 0] <- 0; out[out > 1] <- 1
  grDevices::rgb(out[1], out[2], out[3])
}

# Bases fixes (tu peux changer)
base_palette <- c(
  "#1f77b4", # bleu
  "#d62728", # rouge
  "#2ca02c", # vert
  "#ff7f0e", # orange
  "#9467bd", # violet
  "#8c564b", # brun
  "#17becf", # cyan
  "#e377c2"  # rose
)

secteurs <- sort(unique(dfp$Secteur))
base_cols <- setNames(rep(base_palette, length.out = length(secteurs)), secteurs)

# construire les couleurs des lones, avec nuances au sein de chaque secteur
lone_cols <- c()

for (sec in secteurs) {
  lones_sec <- sort(unique(dfp$Lone[dfp$Secteur == sec]))
  n <- length(lones_sec)
  
  # coefficients de nuance (foncé -> clair), centrés
  if (n == 1) ks <- 0
  else ks <- seq(-0.35, 0.45, length.out = n)
  
  cols_sec <- vapply(ks, function(k) shade(base_cols[sec], k), character(1))
  names(cols_sec) <- lones_sec
  lone_cols <- c(lone_cols, cols_sec)
}

# Sécurité
if (length(lone_cols) < length(unique(dfp$Lone))) {
  stop("Palette incomplète: vérifie NA ou alignement meta/scores.")
}

# ----------------------------
# 3) Plot (couleur Lone, ellipses Secteur)
# ----------------------------
ggplot(dfp, aes(Axis.1, Axis.2)) +
  stat_ellipse(aes(group = Secteur), level = 0.68,
               linewidth = 0.6, show.legend = FALSE) +
  geom_point(aes(color = Lone, shape = Typologie), size = 2.3, alpha = 0.85) +
  scale_color_manual(values = lone_cols) +
  theme_bw() +
  labs(title = "PCoA Bray — couleurs hiérarchiques Secteur → Lone", color = "Lone")



# 1) Fonction PCoA Bray par secteur

plot_pcoa_bray_one_sector <- function(sector_name, otu_mat, meta_df, outdir = NULL) {
  idx <- which(meta_df$Secteur == sector_name)
  if (length(idx) < 3) {
    message("⛔ ", sector_name, " : pas assez d'échantillons (", length(idx), ").")
    return(NULL)
  }
  X <- otu_mat[idx, , drop = FALSE]
  m <- meta_df[idx, , drop = FALSE]
  
  # retire taxa constantes dans ce secteur (sinon dist ok, mais ça allège)
  keep_taxa <- colSums(X) > 0
  X <- X[, keep_taxa, drop = FALSE]
  if (ncol(X) < 2) {
    message("⛔ ", sector_name, " : pas assez de taxa présentes pour Bray.")
    return(NULL)
  }
  
  # Bray-Curtis sur counts (OK : vegan fait la normalisation relative implicitement via la formule)
  bray <- vegdist(X, method = "bray")
  
  # PCoA = cmdscale (classical multidimensional scaling)
  ord <- cmdscale(bray, k = 2, eig = TRUE)
  scores <- as.data.frame(ord$points)
  colnames(scores) <- c("Axis1", "Axis2")
  scores$Lone <- m$Lone
  scores$Typologie <- m$Typologie
  
  # % variance expliquée (approx via valeurs propres positives)
  eig <- ord$eig
  eig_pos <- eig[eig > 0]
  p1 <- if (length(eig_pos) >= 1) round(100 * eig_pos[1] / sum(eig_pos), 1) else NA
  p2 <- if (length(eig_pos) >= 2) round(100 * eig_pos[2] / sum(eig_pos), 1) else NA
  g <- ggplot(scores, aes(Axis1, Axis2, color = Lone, shape = Typologie)) +
    geom_point(size = 3, alpha = 0.9) +
    labs(
      title = paste0("PCoA (Bray–Curtis) — Secteur: ", sector_name),
      x = if (!is.na(p1)) paste0("Axis1 (", p1, "%)") else "Axis1",
      y = if (!is.na(p2)) paste0("Axis2 (", p2, "%)") else "Axis2"
    ) +
    theme_bw()
  if (!is.null(outdir)) {
    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
    f <- file.path(outdir, paste0("PCoA_Bray_Secteur_", gsub("[^A-Za-z0-9]+", "_", sector_name), ".png"))
    ggsave(f, g, width = 8, height = 6, dpi = 300)
    message("✅ Sauvé: ", f)
  }
  list(plot = g, ord = ord, bray = bray, scores = scores)
}

# 2) Lancer les 4 PCoA

sectors <- sort(unique(as.character(meta$Secteur)))
print(sectors)

res_list <- lapply(sectors, plot_pcoa_bray_one_sector, otu_mat = otu, meta_df = meta, outdir = outdir)
names(res_list) <- sectors

# Affichage
for (s in sectors) if (!is.null(res_list[[s]])) print(res_list[[s]]$plot)

# 0) Extraction OTU + metadata
otu <- as(otu_table(ps_final), "matrix")
if (taxa_are_rows(ps_final)) otu <- t(otu)
meta <- data.frame(sample_data(ps_final), stringsAsFactors = FALSE)

# variables environnementales
env_vars <- c(
  "PH_eau","PH_sediment","Temperature","Cond",
  "O2_conc","O2%","Prof","Taux_MO",
  "Argile","Limon","Sable")
env_vars <- intersect(env_vars, colnames(meta))

# Sécurité
common <- intersect(rownames(otu), rownames(meta))
otu  <- otu[common, , drop = FALSE]
meta <- meta[common, , drop = FALSE]

keep <- rowSums(otu) > 0
otu  <- otu[keep, , drop = FALSE]
meta <- meta[keep, , drop = FALSE]

# Optionnel (stabilise Bray)
prev <- colSums(otu > 0)
otu  <- otu[, prev >= 3, drop = FALSE]

# 1) Bray–Curtis
bray <- vegdist(otu, method = "bray")

# 2) PCoA
ord <- cmdscale(bray, k = 2, eig = TRUE)
scores <- as.data.frame(ord$points)
colnames(scores) <- c("Axis1", "Axis2")

scores$Lone <- meta$Lone
scores$Typologie <- meta$Typologie

# 3) Préparer variables env

env_data <- meta[, env_vars, drop = FALSE]

# conversion numeric propre
env_data <- data.frame(lapply(env_data, function(x)
  suppressWarnings(as.numeric(gsub(",", ".", as.character(x))))
))

# retirer NA
keep_env <- complete.cases(env_data)
scores_env <- scores[keep_env, ]
env_data   <- env_data[keep_env, ]

# 4) envfit

fit <- envfit(scores_env[, c("Axis1","Axis2")],
              env_data,
              permutations = 999)
fit

# 5) Extraire vecteurs significatifs

vec <- as.data.frame(scores(fit, "vectors"))
vec$var <- rownames(vec)
vec$pval <- fit$vectors$pvals
vec_sig <- vec[vec$pval <= 0.05, ]


# 6) Plot

g <- ggplot(scores_env, aes(Axis1, Axis2, color = Lone, shape = Typologie)) +
  geom_point(size = 3, alpha = 0.9) +
  geom_segment(data = vec_sig,
               aes(x = 0, y = 0, xend = Axis1, yend = Axis2),
               arrow = arrow(length = unit(0.25, "cm")),
               inherit.aes = FALSE) +
  geom_text(data = vec_sig,
            aes(x = Axis1, y = Axis2, label = var),
            inherit.aes = FALSE,
            vjust = -0.5) +
  labs(title = "PCoA (Bray–Curtis) + envfit") +
  theme_bw()

print(g)

library(phyloseq)
library(vegan)
library(ggplot2)
library(grid)

# 0) Extraction OTU + metadata

otu <- as(otu_table(ps_final), "matrix")
if (taxa_are_rows(ps_final)) otu <- t(otu)

meta <- data.frame(sample_data(ps_final), stringsAsFactors = FALSE)

stopifnot(all(c("Secteur","Lone","Typologie") %in% colnames(meta)))

# Variables environnementales
env_vars <- c(
  "PH_eau","PH_sediment","Temperature","Cond",
  "O2_conc","O2%","Prof","Taux_MO",
  "Argile","Limon","Sable"
)

env_vars <- intersect(env_vars, colnames(meta))

# Sécurité samples communs
common <- intersect(rownames(otu), rownames(meta))
otu  <- otu[common, , drop = FALSE]
meta <- meta[common, , drop = FALSE]

# retirer samples vides
keep <- rowSums(otu) > 0
otu  <- otu[keep, , drop = FALSE]
meta <- meta[keep, , drop = FALSE]

# Optionnel : taxa ultra rares
prev <- colSums(otu > 0)
otu  <- otu[, prev >= 3, drop = FALSE]

# 1) Fonction par secteur

plot_sector_envfit <- function(sector_name, otu_mat, meta_df, env_vars, outdir=NULL) {
  
  cat("\n====================\n")
  cat("Secteur :", sector_name, "\n")
  
  idx <- which(meta_df$Secteur == sector_name)
  
  if (length(idx) < 3) {
    cat("⛔ Pas assez d'échantillons\n")
    return(NULL)
  }
  
  X <- otu_mat[idx, , drop = FALSE]
  m <- meta_df[idx, , drop = FALSE]
  
  # retirer taxa absentes
  keep_taxa <- colSums(X) > 0
  X <- X[, keep_taxa, drop = FALSE]
  
  if (ncol(X) < 2) {
    cat("⛔ Pas assez de taxa\n")
    return(NULL)
  }

  # Bray
  bray <- vegdist(X, method="bray")

  # PCoA
  ord <- cmdscale(bray, k=2, eig=TRUE)
  scores <- as.data.frame(ord$points)
  colnames(scores) <- c("Axis1","Axis2")
  scores$Lone <- m$Lone
  scores$Typologie <- m$Typologie
  

  # Env data
  env_data <- m[, env_vars, drop = FALSE]
  env_data <- data.frame(lapply(env_data, function(x)
    suppressWarnings(as.numeric(gsub(",", ".", as.character(x))))
  ))
  keep_env <- complete.cases(env_data)
  env_data <- env_data[keep_env, , drop = FALSE]
  scores   <- scores[keep_env, , drop = FALSE]
  
  if (nrow(env_data) < 3) {
    cat("⛔ Trop de NA environnementaux\n")
    return(NULL)
  }
  # envfit
  fit <- envfit(scores[,c("Axis1","Axis2")],
                env_data,
                permutations=999)
  print(fit)
  # vecteurs significatifs
  vec <- as.data.frame(scores(fit, "vectors"))
  vec$var <- rownames(vec)
  vec$pval <- fit$vectors$pvals
  vec_sig <- vec[vec$pval <= 0.05, ]
  # Plot
  g <- ggplot(scores, aes(Axis1, Axis2, color=Lone, shape=Typologie)) +
    geom_point(size=3, alpha=0.9) +
    geom_segment(data=vec_sig,
                 aes(x=0, y=0, xend=Axis1, yend=Axis2),
                 arrow=arrow(length=unit(0.25,"cm")),
                 inherit.aes = FALSE) +
    geom_text(data=vec_sig,
              aes(x=Axis1, y=Axis2, label=var),
              inherit.aes = FALSE,
              vjust=-0.5) +
    labs(title=paste("PCoA Bray + envfit —", sector_name)) +
    theme_bw()
  
  if (!is.null(outdir)) {
    dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
    f <- file.path(outdir,
                   paste0("PCoA_envfit_",
                          gsub("[^A-Za-z0-9]+","_", sector_name),
                          ".png"))
    ggsave(f, g, width=8, height=6, dpi=300)
    cat("✅ Sauvé :", f, "\n")
  }
  list(plot=g, fit=fit)
}

# 2) Boucle sur les secteurs

sectors <- sort(unique(as.character(meta$Secteur)))
print(sectors)

res_list <- lapply(sectors,
                   plot_sector_envfit,
                   otu_mat=otu,
                   meta_df=meta,
                   env_vars=env_vars,
                   outdir=outdir)

names(res_list) <- sectors


# 3) Affichage interactif

for (s in sectors) {
  if (!is.null(res_list[[s]]))
    print(res_list[[s]]$plot)
}

# ########################################################### #
##### NMDS ####
# ########################################################### #

library(phyloseq)
library(vegan)
library(ggplot2)


# 0) Extraction OTU + metadata

otu <- as(otu_table(ps_final), "matrix")
if (taxa_are_rows(ps_final)) otu <- t(otu)

meta <- data.frame(sample_data(ps_final), stringsAsFactors = FALSE)

# variables environnementales
env_vars <- c(
  "PH_eau","PH_sediment","Temperature","Cond",
  "O2_conc","O2%","Prof","Taux_MO",
  "Argile","Limon","Sable"
)

env_vars <- intersect(env_vars, colnames(meta))

# Sécurité
common <- intersect(rownames(otu), rownames(meta))
otu  <- otu[common, , drop = FALSE]
meta <- meta[common, , drop = FALSE]

keep <- rowSums(otu) > 0
otu  <- otu[keep, , drop = FALSE]
meta <- meta[keep, , drop = FALSE]

# Optionnel (stabilise Bray)
prev <- colSums(otu > 0)
otu  <- otu[, prev >= 3, drop = FALSE]


# 1) NMDS (Bray–Curtis)

set.seed(1)
ord <- metaMDS(
  otu,
  distance = "bray",
  k = 2,
  trymax = 200,
  autotransform = FALSE,
  trace = 0
)

scores <- as.data.frame(scores(ord, display = "sites"))
colnames(scores) <- c("Axis1", "Axis2")

scores$Lone <- meta$Lone
scores$Typologie <- meta$Typologie


# 3) Préparer variables env

env_data <- meta[, env_vars, drop = FALSE]

# conversion numeric propre
env_data <- data.frame(lapply(env_data, function(x)
  suppressWarnings(as.numeric(gsub(",", ".", as.character(x))))
))

# retirer NA
keep_env <- complete.cases(env_data)
scores_env <- scores[keep_env, ]
env_data   <- env_data[keep_env, ]


# 4) envfit

fit <- envfit(scores_env[, c("Axis1","Axis2")],
              env_data,
              permutations = 999)

fit


# 5) Extraire vecteurs significatifs

vec <- as.data.frame(scores(fit, "vectors"))
vec$var <- rownames(vec)
vec$pval <- fit$vectors$pvals

vec_sig <- vec[vec$pval <= 0.05, , drop = FALSE]

if (nrow(vec_sig) > 0) {
  mul <- vegan::ordiArrowMul(
    vec_sig[, c("Axis1","Axis2"), drop = FALSE],
    display = "sites"
  )
  vec_sig[, c("Axis1","Axis2")] <- vec_sig[, c("Axis1","Axis2")] * mul
}


# 6) Plot

g <- ggplot(scores_env, aes(Axis1, Axis2, color = Lone, shape = Typologie)) +
  geom_point(size = 3, alpha = 0.9) +
  
  geom_segment(data = vec_sig,
               aes(x = 0, y = 0, xend = Axis1, yend = Axis2),
               arrow = arrow(length = unit(0.25, "cm")),
               inherit.aes = FALSE) +
  
  geom_text(data = vec_sig,
            aes(x = Axis1, y = Axis2, label = var),
            inherit.aes = FALSE,
            vjust = -0.5) +
  
  labs(
    title = "NMDS (Bray–Curtis) + envfit",
    subtitle = paste0("Stress = ", round(ord$stress, 3))
  ) +
  theme_bw()

print(g)





library(phyloseq)
library(vegan)
library(ggplot2)
library(grid)


# 0) Extraction OTU + metadata

otu <- as(otu_table(ps_final), "matrix")
if (taxa_are_rows(ps_final)) otu <- t(otu)

meta <- data.frame(sample_data(ps_final), stringsAsFactors = FALSE)

stopifnot(all(c("Secteur","Lone","Typologie") %in% colnames(meta)))

# Variables environnementales
env_vars <- c(
  "PH_eau","PH_sediment","Temperature","Cond",
  "O2_conc","O2%","Prof","Taux_MO",
  "Argile","Limon","Sable"
)

env_vars <- intersect(env_vars, colnames(meta))

# Sécurité samples communs
common <- intersect(rownames(otu), rownames(meta))
otu  <- otu[common, , drop = FALSE]
meta <- meta[common, , drop = FALSE]

# retirer samples vides
keep <- rowSums(otu) > 0
otu  <- otu[keep, , drop = FALSE]
meta <- meta[keep, , drop = FALSE]

# Optionnel : taxa ultra rares
prev <- colSums(otu > 0)
otu  <- otu[, prev >= 3, drop = FALSE]


# 1) Fonction par secteur (NMDS + envfit)

plot_sector_envfit <- function(sector_name, otu_mat, meta_df, env_vars, outdir=NULL) {
  
  cat("\n====================\n")
  cat("Secteur :", sector_name, "\n")
  
  idx <- which(meta_df$Secteur == sector_name)
  
  if (length(idx) < 3) {
    cat("⛔ Pas assez d'échantillons\n")
    return(NULL)
  }
  
  X <- otu_mat[idx, , drop = FALSE]
  m <- meta_df[idx, , drop = FALSE]
  
  # retirer taxa absentes
  keep_taxa <- colSums(X) > 0
  X <- X[, keep_taxa, drop = FALSE]
  
  if (ncol(X) < 2) {
    cat("⛔ Pas assez de taxa\n")
    return(NULL)
  }
  

  # NMDS (Bray–Curtis)

  set.seed(1)
  ord <- metaMDS(
    X,
    distance = "bray",
    k = 2,
    trymax = 200,
    autotransform = FALSE,
    trace = 0
  )
  
  cat("Stress NMDS:", ord$stress, "\n")
  
  scores <- as.data.frame(scores(ord, display = "sites"))
  colnames(scores) <- c("Axis1","Axis2")
  
  scores$Lone <- m$Lone
  scores$Typologie <- m$Typologie
  

  # Env data

  env_data <- m[, env_vars, drop = FALSE]
  
  env_data <- data.frame(lapply(env_data, function(x)
    suppressWarnings(as.numeric(gsub(",", ".", as.character(x))))
  ))
  
  keep_env <- complete.cases(env_data)
  env_data <- env_data[keep_env, , drop = FALSE]
  scores   <- scores[keep_env, , drop = FALSE]
  
  if (nrow(env_data) < 3) {
    cat("⛔ Trop de NA environnementaux\n")
    return(NULL)
  }
  

  # envfit

  fit <- envfit(scores[,c("Axis1","Axis2")],
                env_data,
                permutations=999)
  
  print(fit)
  

  # vecteurs significatifs

  vec <- as.data.frame(scores(fit, "vectors"))
  vec$var <- rownames(vec)
  vec$pval <- fit$vectors$pvals
  
  vec_sig <- vec[vec$pval <= 0.05, , drop = FALSE]
  
  if (nrow(vec_sig) > 0) {
    mul <- vegan::ordiArrowMul(
      vec_sig[, c("Axis1","Axis2"), drop = FALSE],
      display = "sites"
    )
    vec_sig[, c("Axis1","Axis2")] <- vec_sig[, c("Axis1","Axis2")] * mul
  }
  

  # Plot

  g <- ggplot(scores, aes(Axis1, Axis2, color=Lone, shape=Typologie)) +
    geom_point(size=3, alpha=0.9) +
    
    geom_segment(data=vec_sig,
                 aes(x=0, y=0, xend=Axis1, yend=Axis2),
                 arrow=arrow(length=unit(0.25,"cm")),
                 inherit.aes = FALSE) +
    
    geom_text(data=vec_sig,
              aes(x=Axis1, y=Axis2, label=var),
              inherit.aes = FALSE,
              vjust=-0.5) +
    
    labs(
      title=paste("NMDS Bray + envfit —", sector_name),
      subtitle=paste0("Stress = ", round(ord$stress, 3))
    ) +
    theme_bw()
  
  if (!is.null(outdir)) {
    dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
    
    f <- file.path(outdir,
                   paste0("NMDS_envfit_",
                          gsub("[^A-Za-z0-9]+","_", sector_name),
                          ".png"))
    
    ggsave(f, g, width=8, height=6, dpi=300)
    cat("✅ Sauvé :", f, "\n")
  }
  
  list(plot=g, fit=fit, ord=ord)
}


# 2) Boucle sur les secteurs

sectors <- sort(unique(as.character(meta$Secteur)))
print(sectors)

res_list <- lapply(sectors,
                   plot_sector_envfit,
                   otu_mat=otu,
                   meta_df=meta,
                   env_vars=env_vars,
                   outdir=outdir)

names(res_list) <- sectors


# 3) Affichage interactif

for (s in sectors) {
  if (!is.null(res_list[[s]]))
    print(res_list[[s]]$plot)
}





























ps_file  <- file.path(indir, paste0("PS_", workflow, ".rds"))
metadata <- "C:/Users/arthu/OneDrive/Bureau/Master_BEE_GE/Stage_LEHNA/METADONNEE/METADATA_SEDLTS_RHONECO.xlsx"

# ============================================================
# 1) Helpers
# ============================================================
clean_id <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub("-", "_", x)
  x
}

get_reads <- function(psx) {
  mat <- as(otu_table(psx), "matrix")
  if (taxa_are_rows(psx)) mat <- t(mat)
  mat
}

detect_controls <- function(sample_ids) {
  grepl("-Ctl-", sample_ids, ignore.case = TRUE) |
    grepl("-Ext-", sample_ids, ignore.case = TRUE) |
    grepl("-Pcr-", sample_ids, ignore.case = TRUE) |
    grepl("Empty", sample_ids, ignore.case = TRUE)
}

mix_with_white <- function(col, amount = 0.5) {
  # amount = 0 -> col ; amount = 1 -> blanc
  rgb1 <- grDevices::col2rgb(col) / 255
  rgbw <- c(1, 1, 1)
  rgbm <- rgb1 * (1 - amount) + rgbw * amount
  grDevices::rgb(rgbm[1], rgbm[2], rgbm[3])
}

make_gradient <- function(base_col, n) {
  if (n <= 1) return(base_col)
  light <- mix_with_white(base_col, amount = 0.70)
  dark  <- mix_with_white(base_col, amount = 0.10)
  grDevices::colorRampPalette(c(light, base_col, dark))(n)
}

# ============================================================
# 2) Load phyloseq + clean sample names
# ============================================================
ps <- readRDS(ps_file)

# garder les noms complets, juste nettoyer séparateurs
ps_ids <- clean_id(sample_names(ps))
sample_names(ps) <- ps_ids

# construire ID base = enlever _A/_B/_C puis enlever _S###_L001
ps_base <- sub("_[ABC]$", "", ps_ids)
ps_base <- sub("_S[0-9]+_L001$", "", ps_base)

# ============================================================
# 3) Load metadata + select columns
# ============================================================
meta <- read_excel(metadata, sheet = 6)
meta <- as.data.frame(meta)

meta_clean <- meta[, c(
  "Sample_ID","Annee","Secteur","Lone","Site","Replicat","Typologie","Date",
  "Latitude","Longitude","PH_eau","PH_sediment","Temperature","Cond","O2_conc","O2%",
  "Prof","Taux_MO","Teneur_globale","Argile","Limon","Sable","Texture"
)]

meta_clean <- meta_clean[!is.na(meta_clean$Sample_ID), ]
meta_clean$Sample_ID <- clean_id(meta_clean$Sample_ID)
rownames(meta_clean) <- meta_clean$Sample_ID

# matcher meta sur ps_base (sans pooling)
meta_match <- meta_clean[match(ps_base, rownames(meta_clean)), , drop = FALSE]

cat("Match meta sur ps_base:", sum(!is.na(meta_match$Sample_ID)), "/", length(ps_base), "\n")
if (any(is.na(meta_match$Sample_ID))) {
  cat("Exemples ps_base sans match:\n")
  print(head(unique(ps_base[is.na(meta_match$Sample_ID)]), 50))
  stop("Il reste des samples ps sans metadata. Corrige Sample_ID ou la règle de nettoyage.")
}

rownames(meta_match) <- sample_names(ps)
sample_data(ps) <- sample_data(meta_match)

# ============================================================
# 4) Retirer contrôles + garder réplicats A/B/C (sans pooling)
# ============================================================
sid <- sample_names(ps)

is_ctrl <- detect_controls(sid)
ps_nctrl <- prune_samples(!is_ctrl, ps)

# garder uniquement _A/_B/_C
sid2 <- sample_names(ps_nctrl)
is_rep <- grepl("_[ABC]$", sid2)
ps_rep <- prune_samples(is_rep, ps_nctrl)

cat("Samples total:", nsamples(ps), "\n")
cat("Sans contrôles:", nsamples(ps_nctrl), "\n")
cat("Rép. A/B/C:", nsamples(ps_rep), "\n")
if (nsamples(ps_rep) < 3) stop("Pas assez de samples réplicats pour NMDS.")

# ============================================================
# 5) NMDS Bray–Curtis
# ============================================================
otu <- get_reads(ps_rep)

# retirer samples vides
otu <- otu[rowSums(otu) > 0, , drop = FALSE]
ps_rep <- prune_samples(rownames(otu), ps_rep)

# virer taxa ultra rares (optionnel)
prev <- colSums(otu > 0)
otu <- otu[, prev >= 3, drop = FALSE]

# abondances relatives par sample
otu_rel <- decostand(otu, method = "total", MARGIN = 1)

# --- SAFETY 1 : retirer taxa vides
otu_rel <- otu_rel[, colSums(otu_rel, na.rm = TRUE) > 0, drop = FALSE]

# --- SAFETY 2 : retirer samples vides (après decostand)
otu_rel <- otu_rel[rowSums(otu_rel, na.rm = TRUE) > 0, , drop = FALSE]

# --- SAFETY 3 : retirer samples avec NA (au cas où)
otu_rel <- otu_rel[complete.cases(otu_rel), , drop = FALSE]

cat("NMDS input: samples =", nrow(otu_rel), " taxa =", ncol(otu_rel), "\n")
if (nrow(otu_rel) < 3) stop("Pas assez d'échantillons non vides pour NMDS.")
if (ncol(otu_rel) < 2) stop("Pas assez de taxa non vides pour NMDS.")

set.seed(1)
nmds <- metaMDS(
  otu_rel,
  distance = "bray",
  k = 2,
  trymax = 200,
  autotransform = FALSE,
  trace = 0
)
site <- as.data.frame(scores(nmds, display = "sites"))
colnames(site) <- c("NMDS1", "NMDS2")
site$Sample_ID <- rownames(site)

sd <- data.frame(sample_data(ps_rep), stringsAsFactors = FALSE)
sd$Sample_ID <- rownames(sd)

df <- merge(site, sd, by = "Sample_ID", all.x = TRUE)

# infos réplicats & base
df$Rep <- sub("^.*_([ABC])$", "\\1", df$Sample_ID)
df$BaseSample <- sub("_[ABC]$", "", df$Sample_ID)
df$BaseSample <- sub("_S[0-9]+_L001$", "", df$BaseSample)

# ============================================================
# 6) Gradient intra-Lone : Site (Amont/Centre/Aval) sinon Date sinon alphabétique
# ============================================================
df$ord_intra <- NA_real_

if ("Site" %in% names(df)) {
  site_levels <- c("Amont", "Centre", "Aval")
  s <- as.character(df$Site)
  if (any(s %in% site_levels)) {
    df$ord_intra <- as.numeric(factor(s, levels = site_levels))
  }
}

# fallback Date si pas d'ordre Site
if (all(is.na(df$ord_intra)) && "Date" %in% names(df)) {
  d <- suppressWarnings(as.Date(df$Date))
  if (sum(!is.na(d)) >= 3) df$ord_intra <- as.numeric(d)
}

# fallback alphabétique
if (all(is.na(df$ord_intra))) {
  df$ord_intra <- as.numeric(factor(df$Sample_ID))
}

# ============================================================
# 7) Couleurs : secteur -> famille; lône -> gradient dans la famille; intra-lône -> gradient
# ============================================================
df$Secteur <- as.character(df$Secteur)
df$Lone <- as.character(df$Lone)

sectors <- sort(unique(df$Secteur))
sector_base <- setNames(grDevices::hcl.colors(length(sectors), palette = "Dark 3"), sectors)

df$col <- NA_character_

for (sec in sectors) {
  idx_sec <- which(df$Secteur == sec)
  lones <- sort(unique(df$Lone[idx_sec]))
  
  # gradient ENTRE lônes du secteur
  lone_base_cols <- make_gradient(sector_base[[sec]], length(lones))
  names(lone_base_cols) <- lones
  
  for (lo in lones) {
    idx_lo <- idx_sec[df$Lone[idx_sec] == lo]
    
    # ordonner pour gradient intra-lône
    o <- order(df$ord_intra[idx_lo], df$Sample_ID[idx_lo], na.last = TRUE)
    idx_lo_ord <- idx_lo[o]
    
    # gradient INTRA-lône (clarté)
    grad <- make_gradient(lone_base_cols[[lo]], length(idx_lo_ord))
    df$col[idx_lo_ord] <- grad
  }
}

# ============================================================
# 8) Plot NMDS : liens réplicats + points (forme typologie)
# ============================================================
# --- diagnostiquer lignes non plotables
bad <- which(!is.finite(df$NMDS1) | !is.finite(df$NMDS2) | is.na(df$col) | is.na(df$Typologie))

cat("Lignes retirées au plot:", length(bad), "\n")

if (length(bad)) {
  cat("\nExemples (problèmes de metadata/couleur/typologie):\n")
  print(head(df[bad, c("Sample_ID","Secteur","Lone","Typologie","NMDS1","NMDS2","col")], 35))
  
  write.table(df[bad, ],
              file = file.path(outdir, paste0("NMDS_points_removed_", workflow, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  cat("✅ Liste sauvegardée:", file.path(outdir, paste0("NMDS_points_removed_", workflow, ".tsv")), "\n")
}

# --- garder uniquement les points OK pour le plot
df_plot <- df[setdiff(seq_len(nrow(df)), bad), , drop = FALSE]
df_plot <- df[!(df$Sample_ID %in% bad_true_present), ]
df_line <- df_plot[order(df_plot$BaseSample, df_plot$Rep), ]
df_line$Rep <- factor(df_line$Rep, levels = c("A","B","C"))
# lignes A->B->C par BaseSample

p <- ggplot(df_plot, aes(x = NMDS1, y = NMDS2)) +
  geom_path(
    data = df_line,
    aes(x = NMDS1, y = NMDS2, group = BaseSample),
    color = "grey70",
    linewidth = 0.4,
    inherit.aes = FALSE
  ) +
  geom_point(aes(color = col, shape = Typologie), size = 3, alpha = 0.95) +
  scale_color_identity() +
  labs(
    title = "NMDS (Bray–Curtis) — brut sans contrôles (réplicats A/B/C)",
    subtitle = paste0("Stress = ", round(nmds$stress, 3)),
    shape = "Typologie"
  ) +
  theme_bw()

print(p)

# ============================================================
# 9) Export
# ============================================================
pdf(file.path(outdir, paste0("NMDS_RAW_NoControls_Replicates_", workflow, ".pdf")), width = 9, height = 6.5)
print(p)
dev.off()

ggsave(file.path(outdir, paste0("NMDS_RAW_NoControls_Replicates_", workflow, ".png")),
       p, width = 9, height = 6.5, dpi = 300)

saveRDS(nmds, file.path(outdir, paste0("NMDS_object_", workflow, ".rds")))
write.table(df, file.path(outdir, paste0("NMDS_scores_metadata_", workflow, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("DONE\n- Plot:", file.path(outdir, paste0("NMDS_RAW_NoControls_Replicates_", workflow, ".pdf")), "\n",
    "- PNG :", file.path(outdir, paste0("NMDS_RAW_NoControls_Replicates_", workflow, ".png")), "\n",
    "- NMDS:", file.path(outdir, paste0("NMDS_object_", workflow, ".rds")), "\n",
    "- TSV :", file.path(outdir, paste0("NMDS_scores_metadata_", workflow, ".tsv")), "\n")





library(phyloseq)
library(vegan)
library(ggplot2)

ps0 <- prune_samples(sample_sums(ps_final) > 0, ps_final)

otu <- as(otu_table(ps0), "matrix")
if (taxa_are_rows(ps0)) otu <- t(otu)

otu_rel <- decostand(otu, method = "total")

meta <- as.data.frame(sample_data(ps0))
meta <- data.frame(sample_data(ps0), check.names = FALSE)
set.seed(1)
nmds <- metaMDS(otu_rel, distance = "bray", k = 2,
                trymax = 200, autotransform = FALSE, trace = 0)

# scores NMDS
scr <- as.data.frame(scores(nmds, display = "sites"))

# ajoute Sable proprement (vecteur NUMERIQUE)
scr$Sable <- as.numeric(meta[rownames(scr), "Sable"])

# drop NA
scr <- scr[!is.na(scr$Sable), , drop = FALSE]

ggplot(scr, aes(x = NMDS1, y = NMDS2, color = Sable)) +
  geom_point(size = 2.6, alpha = 0.9) +
  scale_color_viridis_c(option = "C", name = "% Sable") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank()) +
  labs(title = "NMDS Bray-Curtis — Gradient granulométrique (% Sable)")

library(ggplot2)

library(ggplot2)

# df NMDS + meta (comme avant)
meta <- data.frame(sample_data(ps0), check.names = FALSE)

scr <- as.data.frame(scores(nmds, display = "sites"))
scr$Secteur <- trimws(as.character(meta[rownames(scr), "Secteur"]))
scr$Lone    <- trimws(as.character(meta[rownames(scr), "Lone"]))

scr <- scr[!is.na(scr$Secteur) & !is.na(scr$Lone), , drop = FALSE]

# ---- fonction nuance
shade <- function(col, k){
  rgb <- grDevices::col2rgb(col) / 255
  if (k >= 0) out <- rgb + (1 - rgb) * k else out <- rgb * (1 + k)
  out[out < 0] <- 0; out[out > 1] <- 1
  grDevices::rgb(out[1], out[2], out[3])
}

# ---- 4 couleurs mères (une par secteur, assignées aux secteurs présents)
secteurs_present <- sort(unique(scr$Secteur))
stopifnot(length(secteurs_present) == 4)

base_palette <- c("#1f77b4", "#d62728", "#2ca02c", "#9467bd")  # 4 secteurs
base_cols <- setNames(base_palette, secteurs_present)

# ---- mapping Secteur+Lone -> couleur (nuances)
lone_map <- do.call(rbind, lapply(secteurs_present, function(sec){
  lones_sec <- sort(unique(scr$Lone[scr$Secteur == sec]))
  n <- length(lones_sec)
  ks <- if (n == 1) 0 else seq(-0.35, 0.45, length.out = n)
  cols <- vapply(ks, function(k) shade(base_cols[sec], k), character(1))
  data.frame(Secteur = sec, Lone = lones_sec, col = cols, stringsAsFactors = FALSE)
}))

# check : doit couvrir toutes les lones
cat("Nb lones:", length(unique(scr$Lone)), "\n")
cat("Nb couleurs:", nrow(lone_map), "\n")
stopifnot(nrow(lone_map) == length(unique(scr$Lone)))

# associer la couleur à chaque point via Secteur+Lone (robuste à d'éventuels noms répétés)
scr <- merge(scr, lone_map, by = c("Secteur","Lone"), all.x = TRUE)

# ---- plot
ggplot(scr, aes(x = NMDS1, y = NMDS2)) +
  geom_point(aes(color = col), size = 2.6, alpha = 0.9) +
  scale_color_identity() +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank()) +
  labs(title = "NMDS Bray-Curtis — couleurs hiérarchiques Secteur → Lone")





library(phyloseq)
library(vegan)
library(ggplot2)

ps0 <- prune_samples(sample_sums(ps_final) > 0, ps_final)

otu <- as(otu_table(ps0), "matrix")
if (taxa_are_rows(ps0)) otu <- t(otu)

otu_rel <- decostand(otu, method = "total")

set.seed(1)
nmds <- metaMDS(otu_rel, distance = "bray", k = 2,
                trymax = 200, autotransform = FALSE, trace = 0)

scr <- as.data.frame(scores(nmds, display = "sites"))

meta <- data.frame(sample_data(ps0), check.names = FALSE)

scr <- cbind(scr, meta[rownames(scr), ])




scr$Sable <- as.numeric(scr$Sable)

ggplot(scr, aes(NMDS1, NMDS2, color = Sable)) +
  geom_point(size = 2.6, alpha = 0.9) +
  scale_color_viridis_c(name = "% Sable") +
  theme_bw() +
  labs(title = "NMDS Bray-Curtis — Gradient granulométrique (% Sable)")


scr$Annee <- as.factor(scr$Annee)

ggplot(scr, aes(NMDS1, NMDS2)) +
  stat_ellipse(aes(group = Secteur), linewidth = 0.7, show.legend = FALSE) +
  geom_point(aes(color = Lone, shape = Annee),
             size = 2.6, alpha = 0.9) +
  theme_bw() +
  labs(title = "NMDS Bray-Curtis — Secteurs / Lones / Années")



scr$Date <- as.Date(scr$Date)

scr$Saison <- factor(
  ifelse(format(scr$Date, "%m") %in% c("12","01","02"), "Hiver",
         ifelse(format(scr$Date, "%m") %in% c("03","04","05"), "Printemps",
                ifelse(format(scr$Date, "%m") %in% c("06","07","08"), "Été", "Automne"))),
  levels = c("Printemps","Été","Automne","Hiver")
)

ggplot(scr, aes(NMDS1, NMDS2, color = Saison)) +
  geom_point(size = 2.6, alpha = 0.9) +
  theme_bw() +
  labs(title = "NMDS Bray-Curtis — Effet saisonnier")

library(dplyr)
library(ggplot2)

# scr = dataframe NMDS déjà construit
# contient : NMDS1 NMDS2 Secteur Typologie Annee

hulls <- scr %>%
  group_by(Secteur) %>%
  slice(chull(NMDS1, NMDS2))

ggplot(scr, aes(NMDS1, NMDS2)) +
  
  # enveloppes Secteur
  geom_polygon(data = hulls,
               aes(fill = Secteur, group = Secteur),
               alpha = 0.15, color = "black", linewidth = 0.6,
               show.legend = FALSE) +
  
  # points communautés
  geom_point(aes(color = Typologie, shape = Annee),
             size = 2.6, alpha = 0.9) +
  
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank()) +
  
  labs(
    title = "NMDS Bray-Curtis — Structuration spatiale & connectivité",
    color = "Typologie",
    shape = "Année"
  )
