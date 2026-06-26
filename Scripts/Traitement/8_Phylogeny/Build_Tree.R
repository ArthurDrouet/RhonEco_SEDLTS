###################################
# ETAPE 1 : Extraire les fichiers #
###################################

library(phyloseq)
library(Biostrings)

# ---------------------------------------------------------
# Load DATA
# ---------------------------------------------------------
path <- file.path("D:/RhonEco_MicroBiome")
workdir  <- file.path(path, "Results")
workflow <- "Dada2_Cluster97"

indir    <- file.path(workdir, "10_Normalisation", workflow)
outdir   <- file.path(workdir, "8_Phylogeny", workflow)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

ps_file  <- file.path(indir, paste0("PS_", "RawFilt", ".rds"))


# ---------------------------------------------------------
# Chemins
# ---------------------------------------------------------
fasta_out <- file.path(outdir, "rep-seqs.fasta")

# ---------------------------------------------------------
# Lecture phyloseq
# ---------------------------------------------------------
ps <- readRDS(ps_file)

cat("Objet phyloseq chargé.\n")
cat("Nombre de taxons :", ntaxa(ps), "\n")
cat("Nombre d'échantillons :", nsamples(ps), "\n")

# ---------------------------------------------------------
# Extraction des séquences
# ---------------------------------------------------------
seqs <- refseq(ps)

if (is.null(seqs)) {
  stop("refseq(ps) est NULL : impossible d'exporter les séquences.")
}

# sécurité : on remet les noms = taxa_names(ps)
names(seqs) <- taxa_names(ps)

# sécurité : même ordre que dans le phyloseq
seqs <- seqs[taxa_names(ps)]

# ---------------------------------------------------------
# Écriture FASTA
# ---------------------------------------------------------
writeXStringSet(seqs, filepath = fasta_out, format = "fasta")

cat("FASTA exporté ici :\n", fasta_out, "\n")
cat("Nombre de séquences exportées :", length(seqs), "\n")

###################################
# ETAPE 2 : Construire l'Arbre (bash - QUIME2) #
###################################

docker run --rm -v /mnt/d:/data \
quay.io/qiime2/amplicon:2024.10 \
qiime phylogeny align-to-tree-mafft-fasttree \
--i-sequences /data/RhonEco_MicroBiome/Results/9_Phylogeny/Dada2_Cluster97/rep-seqs.qza \
--p-n-threads auto \
--o-alignment /data/RhonEco_MicroBiome/Results/9_Phylogeny/Dada2_Cluster97/aligned-rep-seqs.qza \
--o-masked-alignment /data/RhonEco_MicroBiome/Results/9_Phylogeny/Dada2_Cluster97/masked-aligned-rep-seqs.qza \
--o-tree /data/RhonEco_MicroBiome/Results/9_Phylogeny/Dada2_Cluster97/unrooted-tree.qza \
--o-rooted-tree /data/RhonEco_MicroBiome/Results/9_Phylogeny/Dada2_Cluster97/rooted-tree.qza

docker run --rm -v /mnt/d:/data \
quay.io/qiime2/amplicon:2024.10 \
qiime tools export \
--input-path /data/RhonEco_MicroBiome/Results/9_Phylogeny/Dada2_Cluster97/rooted-tree.qza \
--output-path /data/RhonEco_MicroBiome/Results/9_Phylogeny/Dada2_Cluster97/tree_export

###################################
# ETAPE 3 : Reformaté au format phyloseq #
###################################

library(phyloseq)
library(ape)

tree <- read.tree(file.path(outdir, "tree_export", "tree.nwk"))

phy_tree(ps) <- tree

saveRDS(ps, file.path(outdir, "PS_Tree"))


print(tree)
summary(tree)
plot(tree, cex = 0.1, no.margin = TRUE)
plot(tree, type = "fan", cex = 0.1)
library(ggtree)

###################################
# ETAPE 4 : Visualisation 
###################################
# =========================================================
# Arbre phylogénétique + taxonomie (cohérence visuelle)
# =========================================================

library(phyloseq)
library(ape)
library(ggplot2)
library(ggtree)
library(dplyr)
library(tidyr)
library(stringr)
library(RColorBrewer)
#install.packages("ggnewscale")
library(ggnewscale)
# ---------------------------------------------------------
# 1) Chemins
# ---------------------------------------------------------
ps_path  <- "D:/RhonEco_MicroBiome/Results/8_Phylogeny/Dada2_Cluster97/PS_DADA2_Tree.rds"
outdir   <- "D:/RhonEco_MicroBiome/Results/8_Phylogeny/Dada2_Cluster97/Figures_Tree"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------
# 2) Lecture
# ---------------------------------------------------------
ps <- readRDS(ps_path)

if (is.null(phy_tree(ps, errorIfNULL = FALSE))) {
  stop("Aucun arbre dans l'objet phyloseq.")
}

tree <- phy_tree(ps)
tt   <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)

# garder seulement les taxons présents dans l'arbre
common_taxa <- intersect(tree$tip.label, rownames(tt))
tree <- keep.tip(tree, common_taxa)
tt   <- tt[common_taxa, , drop = FALSE]

cat("Nombre de tips dans l'arbre :", length(tree$tip.label), "\n")
cat("Nombre de taxons dans tax_table :", nrow(tt), "\n")

# ---------------------------------------------------------
# 3) Détection colonne domaine
# ---------------------------------------------------------
dom_col <- NULL
if ("Kingdom" %in% colnames(tt)) dom_col <- "Kingdom"
if (is.null(dom_col) && "Domain" %in% colnames(tt)) dom_col <- "Domain"
if (is.null(dom_col)) stop("Aucune colonne Kingdom/Domain dans tax_table(ps).")

# ---------------------------------------------------------
# 4) Nettoyage taxonomie
# ---------------------------------------------------------
clean_tax <- function(x, default = "Unclassified") {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA", "NaN", "nan", "N/A", "unclassified", "Unassigned", "unknown", "Unknown")] <- NA
  x[is.na(x)] <- default
  x
}

ranks_wanted <- c(dom_col, "Phylum", "Class", "Order", "Family", "Genus")
ranks_wanted <- ranks_wanted[ranks_wanted %in% colnames(tt)]

tax_df <- tt[, ranks_wanted, drop = FALSE]
for (cc in colnames(tax_df)) {
  tax_df[[cc]] <- clean_tax(tax_df[[cc]])
}

tax_df$ASV <- rownames(tax_df)

# harmoniser noms
if (dom_col != "Domain") {
  colnames(tax_df)[colnames(tax_df) == dom_col] <- "Domain"
}

# remettre dans l'ordre de l'arbre
tax_df <- tax_df[match(tree$tip.label, tax_df$ASV), , drop = FALSE]

# ---------------------------------------------------------
# 5) Palette cohérente avec ton script
#    - Bacteria : Spectral
#    - Archaea  : Dark 3
# ---------------------------------------------------------
dom_vec <- tolower(trimws(tax_df$Domain))
phy_vec <- tax_df$Phylum

is_bact <- dom_vec == "bacteria"
is_arch <- dom_vec == "archaea"

phy_bact <- sort(unique(phy_vec[is_bact]))
phy_arch <- sort(unique(phy_vec[is_arch]))
phy_other <- sort(unique(phy_vec[!is_bact & !is_arch]))

phy_bact <- setdiff(phy_bact, "Unclassified")
phy_arch <- setdiff(phy_arch, "Unclassified")
phy_other <- setdiff(phy_other, "Unclassified")

pal_bact <- if (length(phy_bact) > 0) {
  setNames(grDevices::hcl.colors(length(phy_bact), palette = "Spectral"), phy_bact)
} else {
  c()
}

pal_arch <- if (length(phy_arch) > 0) {
  setNames(grDevices::hcl.colors(length(phy_arch), palette = "Dark 3"), phy_arch)
} else {
  c()
}

pal_other <- if (length(phy_other) > 0) {
  setNames(rep("grey70", length(phy_other)), phy_other)
} else {
  c()
}

pal_phy <- c(
  pal_bact,
  pal_arch,
  pal_other,
  "Unclassified" = "grey85"
)

# couleur domaine
pal_dom <- c(
  "Bacteria" = "#1b9e77",
  "Archaea"  = "#d95f02",
  "Unclassified" = "grey80"
)

# harmonisation Domain pour affichage
tax_df$Domain <- case_when(
  tolower(tax_df$Domain) == "bacteria" ~ "Bacteria",
  tolower(tax_df$Domain) == "archaea"  ~ "Archaea",
  TRUE ~ "Unclassified"
)

# ---------------------------------------------------------
# 6) Data.frame pour ggtree
# ---------------------------------------------------------
tree_data <- data.frame(
  label = tree$tip.label,
  ASV   = tree$tip.label,
  stringsAsFactors = FALSE
) %>%
  left_join(tax_df, by = "ASV")

# ---------------------------------------------------------
# 7) Plot complet : arbre circulaire + tips colorés + anneaux taxo
# ---------------------------------------------------------
# NOTE :
# Avec 17k ASV, on n'affiche PAS les labels des tips sur le plot complet,
# sinon c'est illisible et très lourd.

p_tree <- ggtree(tree, layout = "circular", size = 0.08)

p_full <- p_tree %<+% tree_data +
  geom_tippoint(aes(color = Phylum), size = 0.35, alpha = 0.9) +
  scale_color_manual(
    values = pal_phy,
    na.value = "grey85",
    breaks = names(pal_phy)
  ) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 14),
    plot.margin = margin(10, 10, 10, 10)
  ) +
  ggtitle("Arbre phylogénétique circulaire des ASV\nTips colorés par Phylum")

# Sauvegarde plot complet
ggsave(
  filename = file.path(outdir, "Tree_circular_Phylum_only.pdf"),
  plot = p_full,
  width = 16, height = 16, units = "in", limitsize = FALSE
)

ggsave(
  filename = file.path(outdir, "Tree_circular_Phylum_only.png"),
  plot = p_full,
  width = 16, height = 16, units = "in", dpi = 300, limitsize = FALSE
)

# ---------------------------------------------------------
# 8) Plot complet avec anneaux taxonomiques (Domain + Phylum + Class)
# ---------------------------------------------------------

#BiocManager::install("ggtreeExtra")

library(phyloseq)
library(ape)
library(ggplot2)
library(ggtree)
library(ggtreeExtra)
library(ggnewscale)
library(dplyr)

# ---------------------------------------------------------
# 1) Lecture
# ---------------------------------------------------------
ps <- readRDS("D:/RhonEco_MicroBiome/Results/9_Phylogeny/Dada2_Cluster97/PS_DADA2_Tree.rds")
tree <- phy_tree(ps)
tt   <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)

# tax_table dans l'ordre des tips
tt <- tt[tree$tip.label, , drop = FALSE]

# ---------------------------------------------------------
# 2) Détection colonne domaine
# ---------------------------------------------------------
dom_col <- NULL
if ("Kingdom" %in% colnames(tt)) dom_col <- "Kingdom"
if (is.null(dom_col) && "Domain" %in% colnames(tt)) dom_col <- "Domain"
if (is.null(dom_col)) stop("Aucune colonne Kingdom/Domain trouvée.")

# ---------------------------------------------------------
# 3) Nettoyage taxonomie
# ---------------------------------------------------------
clean_tax <- function(x, default = "Unclassified") {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA", "NaN", "nan", "N/A", "unclassified",
             "Unassigned", "unknown", "Unknown")] <- NA
  x[is.na(x)] <- default
  x
}

ann_df <- data.frame(
  ID     = tree$tip.label,
  Domain = clean_tax(tt[[dom_col]]),
  Phylum = clean_tax(tt$Phylum),
  Class  = if ("Class" %in% colnames(tt)) clean_tax(tt$Class) else "Unclassified",
  stringsAsFactors = FALSE
)

ann_df$Domain <- ifelse(tolower(ann_df$Domain) == "bacteria", "Bacteria",
                        ifelse(tolower(ann_df$Domain) == "archaea", "Archaea", "Unclassified"))

# ---------------------------------------------------------
# 4) Palettes cohérentes avec ton script
# ---------------------------------------------------------
phy_vec <- ann_df$Phylum
dom_vec <- tolower(ann_df$Domain)

phy_bact  <- sort(unique(phy_vec[dom_vec == "bacteria"]))
phy_arch  <- sort(unique(phy_vec[dom_vec == "archaea"]))
phy_other <- sort(unique(phy_vec[!dom_vec %in% c("bacteria", "archaea")]))

phy_bact  <- setdiff(phy_bact, "Unclassified")
phy_arch  <- setdiff(phy_arch, "Unclassified")
phy_other <- setdiff(phy_other, "Unclassified")

pal_bact <- if (length(phy_bact) > 0) {
  setNames(grDevices::hcl.colors(length(phy_bact), palette = "Spectral"), phy_bact)
} else c()

pal_arch <- if (length(phy_arch) > 0) {
  setNames(grDevices::hcl.colors(length(phy_arch), palette = "Dark 3"), phy_arch)
} else c()

pal_other <- if (length(phy_other) > 0) {
  setNames(rep("grey70", length(phy_other)), phy_other)
} else c()

pal_phy <- c(
  pal_bact,
  pal_arch,
  pal_other,
  "Unclassified" = "grey85"
)

pal_dom <- c(
  "Bacteria"     = "#1b9e77",
  "Archaea"      = "#d95f02",
  "Unclassified" = "grey80"
)

# ---------------------------------------------------------
# 5) Un x constant pour faire un anneau de tuiles
# ---------------------------------------------------------
ann_dom <- ann_df %>% mutate(x = 1)
ann_phy <- ann_df %>% mutate(x = 1)

# ---------------------------------------------------------
# 6) Arbre circulaire + anneaux avec geom_fruit
# ---------------------------------------------------------
p <- ggtree(tree, layout = "circular", size = 0.08, color = "grey55")

# Anneau Domain
p <- p +
  geom_fruit(
    data = ann_dom,
    geom = geom_tile,
    mapping = aes(y = ID, x = x, fill = Domain),
    offset = 0.02,
    pwidth = 0.03
  ) +
  scale_fill_manual(
    name = "Domain",
    values = pal_dom,
    na.value = "grey85"
  )

# Anneau Phylum
p <- p +
  ggnewscale::new_scale_fill() +
  geom_fruit(
    data = ann_phy,
    geom = geom_tile,
    mapping = aes(y = ID, x = x, fill = Phylum),
    offset = 0.06,
    pwidth = 0.07
  ) +
  scale_fill_manual(
    name = "Phylum",
    values = pal_phy,
    na.value = "grey85"
  ) +
  ggtitle("Arbre phylogénétique circulaire des ASV\nAnneaux Domain + Phylum") +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
    legend.position = "right"
  )

p

# ---------------------------------------------------------
# 9) Sous-arbre zoomé avec labels
# ---------------------------------------------------------
# ---------------------------------------------------------
# 9) Sous-arbre zoomé avec labels
# ---------------------------------------------------------
set.seed(42)

n_zoom <- 250
tips_zoom <- sample(tree$tip.label, min(n_zoom, length(tree$tip.label)))

subtree <- ape::keep.tip(tree, tips_zoom)

sub_df <- tree_data %>%
  dplyr::filter(label %in% tips_zoom) %>%
  dplyr::slice(match(subtree$tip.label, label))

p_zoom <- ggtree::ggtree(subtree, layout = "rectangular") %<+% sub_df +
  ggtree::geom_tree(linewidth = 0.25, color = "grey50") +
  ggtree::geom_tippoint(aes(color = Phylum), size = 1.2) +
  ggtree::geom_tiplab(
    aes(label = paste0(label, " | ", Phylum)),
    size = 2,
    align = TRUE,
    linetype = "dotted",
    linesize = 0.2
  ) +
  ggplot2::scale_color_manual(values = pal_phy, na.value = "grey85") +
  ggtree::theme_tree2() +
  ggplot2::ggtitle("Sous-arbre zoomé (250 ASV) avec labels et Phylum")

print(p_zoom)

  filename = file.path(outdir, "Tree_zoom_250_ASV_labeled.pdf"),
  plot = p_zoom,
  width = 16, height = 18, units = "in", limitsize = FALSE
)

ggplot2::ggsave(
  filename = file.path(outdir, "Tree_zoom_250_ASV_labeled.png"),
  plot = p_zoom,
  width = 16, height = 18, units = "in", dpi = 300, limitsize = FALSE
)

# ---------------------------------------------------------
# 10) Tableau de diagnostic simple
# ---------------------------------------------------------
diag_tab <- tree_data %>%
  dplyr::count(Domain, Phylum, sort = TRUE)

write.csv(
  diag_tab,
  file.path(outdir, "Tree_taxonomy_counts.csv"),
  row.names = FALSE
)

cat("\nFichiers générés dans :\n", outdir, "\n")
cat("- Tree_zoom_250_ASV_labeled.pdf/png\n")
cat("- Tree_taxonomy_counts.csv\n")
# ---------------------------------------------------------
# 10) Tableau de diagnostic simple
# ---------------------------------------------------------
diag_tab <- tree_data %>%
  count(Domain, Phylum, sort = TRUE)

write.csv(
  diag_tab,
  file.path(outdir, "Tree_taxonomy_counts.csv"),
  row.names = FALSE
)

cat("\nFichiers générés dans :\n", outdir, "\n")
cat("- Tree_circular_Phylum_only.pdf/png\n")
cat("- Tree_circular_taxonomy_rings.pdf/png\n")
cat("- Tree_zoom_250_ASV_labeled.pdf/png\n")
cat("- Tree_taxonomy_counts.csv\n")


# Après filtration : 
library(phyloseq)

filter_by_relative_abundance <- function(ps, threshold = 0.001) {
  # threshold = proportion minimale dans un échantillon
  # ex: 0.001 = 0.1%, 0.005 = 0.5%, 0.01 = 1%
  
  otu <- as(otu_table(ps), "matrix")
  
  if (taxa_are_rows(ps)) {
    otu <- t(otu)  # samples en lignes, taxa en colonnes
  }
  
  # abondances relatives par échantillon
  otu_rel <- sweep(otu, 1, rowSums(otu), "/")
  otu_rel[is.na(otu_rel)] <- 0
  
  # on garde uniquement les ASV >= threshold dans chaque échantillon
  otu_filt <- otu
  otu_filt[otu_rel < threshold] <- 0
  
  # supprimer les ASV absents partout après filtrage
  keep_taxa <- colSums(otu_filt) > 0
  otu_filt <- otu_filt[, keep_taxa, drop = FALSE]
  
  # reconstruire phyloseq
  if (taxa_are_rows(ps)) {
    otu_filt <- t(otu_filt)
  }
  
  otu_table(ps) <- otu_table(otu_filt, taxa_are_rows = taxa_are_rows(ps))
  ps <- prune_taxa(taxa_sums(ps) > 0, ps)
  
  return(ps)
}

ps_filt  <- filter_by_relative_abundance(ps, threshold)  # 0.1%


if (is.null(phy_tree(ps, errorIfNULL = FALSE))) {
  stop("Aucun arbre dans l'objet phyloseq.")
}

tree <- phy_tree(ps_filt)
tt   <- as.data.frame(tax_table(ps_filt), stringsAsFactors = FALSE)

# garder seulement les taxons présents dans l'arbre
common_taxa <- intersect(tree$tip.label, rownames(tt))
tree <- keep.tip(tree, common_taxa)
tt   <- tt[common_taxa, , drop = FALSE]

cat("Nombre de tips dans l'arbre :", length(tree$tip.label), "\n")
cat("Nombre de taxons dans tax_table :", nrow(tt), "\n")

# ---------------------------------------------------------
# 3) Détection colonne domaine
# ---------------------------------------------------------
dom_col <- NULL
if ("Kingdom" %in% colnames(tt)) dom_col <- "Kingdom"
if (is.null(dom_col) && "Domain" %in% colnames(tt)) dom_col <- "Domain"
if (is.null(dom_col)) stop("Aucune colonne Kingdom/Domain dans tax_table(ps).")

# ---------------------------------------------------------
# 4) Nettoyage taxonomie
# ---------------------------------------------------------
clean_tax <- function(x, default = "Unclassified") {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA", "NaN", "nan", "N/A", "unclassified", "Unassigned", "unknown", "Unknown")] <- NA
  x[is.na(x)] <- default
  x
}

ranks_wanted <- c(dom_col, "Phylum", "Class", "Order", "Family", "Genus")
ranks_wanted <- ranks_wanted[ranks_wanted %in% colnames(tt)]

tax_df <- tt[, ranks_wanted, drop = FALSE]
for (cc in colnames(tax_df)) {
  tax_df[[cc]] <- clean_tax(tax_df[[cc]])
}

tax_df$ASV <- rownames(tax_df)

# harmoniser noms
if (dom_col != "Domain") {
  colnames(tax_df)[colnames(tax_df) == dom_col] <- "Domain"
}

# remettre dans l'ordre de l'arbre
tax_df <- tax_df[match(tree$tip.label, tax_df$ASV), , drop = FALSE]

# ---------------------------------------------------------
# 5) Palette cohérente avec ton script
#    - Bacteria : Spectral
#    - Archaea  : Dark 3
# ---------------------------------------------------------
dom_vec <- tolower(trimws(tax_df$Domain))
phy_vec <- tax_df$Phylum

is_bact <- dom_vec == "bacteria"
is_arch <- dom_vec == "archaea"

phy_bact <- sort(unique(phy_vec[is_bact]))
phy_arch <- sort(unique(phy_vec[is_arch]))
phy_other <- sort(unique(phy_vec[!is_bact & !is_arch]))

phy_bact <- setdiff(phy_bact, "Unclassified")
phy_arch <- setdiff(phy_arch, "Unclassified")
phy_other <- setdiff(phy_other, "Unclassified")

pal_bact <- if (length(phy_bact) > 0) {
  setNames(grDevices::hcl.colors(length(phy_bact), palette = "Spectral"), phy_bact)
} else {
  c()
}

pal_arch <- if (length(phy_arch) > 0) {
  setNames(grDevices::hcl.colors(length(phy_arch), palette = "Dark 3"), phy_arch)
} else {
  c()
}

pal_other <- if (length(phy_other) > 0) {
  setNames(rep("grey70", length(phy_other)), phy_other)
} else {
  c()
}

pal_phy <- c(
  pal_bact,
  pal_arch,
  pal_other,
  "Unclassified" = "grey85"
)

# couleur domaine
pal_dom <- c(
  "Bacteria" = "#1b9e77",
  "Archaea"  = "#d95f02",
  "Unclassified" = "grey80"
)

# harmonisation Domain pour affichage
tax_df$Domain <- case_when(
  tolower(tax_df$Domain) == "bacteria" ~ "Bacteria",
  tolower(tax_df$Domain) == "archaea"  ~ "Archaea",
  TRUE ~ "Unclassified"
)

# ---------------------------------------------------------
# 6) Data.frame pour ggtree
# ---------------------------------------------------------
tree_data <- data.frame(
  label = tree$tip.label,
  ASV   = tree$tip.label,
  stringsAsFactors = FALSE
) %>%
  left_join(tax_df, by = "ASV")

# ---------------------------------------------------------
# 7) Plot complet : arbre circulaire + tips colorés + anneaux taxo
# ---------------------------------------------------------
# NOTE :
# Avec 17k ASV, on n'affiche PAS les labels des tips sur le plot complet,
# sinon c'est illisible et très lourd.

p_tree <- ggtree(tree, layout = "circular", size = 0.08)

p_full <- p_tree %<+% tree_data +
  geom_tippoint(aes(color = Phylum), size = 0.35, alpha = 0.9) +
  scale_color_manual(
    values = pal_phy,
    na.value = "grey85",
    breaks = names(pal_phy)
  ) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 14),
    plot.margin = margin(10, 10, 10, 10)
  ) +
  ggtitle("Arbre phylogénétique circulaire des ASV\nTips colorés par Phylum")

# Sauvegarde plot complet
ggsave(
  filename = file.path(outdir, "Tree_circular_Phylum_only_filt.pdf"),
  plot = p_full,
  width = 16, height = 16, units = "in", limitsize = FALSE
)

ggsave(
  filename = file.path(outdir, "Tree_circular_Phylum_only_filt.png"),
  plot = p_full,
  width = 16, height = 16, units = "in", dpi = 300, limitsize = FALSE
)
