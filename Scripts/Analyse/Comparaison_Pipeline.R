library(tidyverse)
library(vegan)

asv <- read.table("C:/Users/arthu/Downloads/SeqTable_NoChim_ASVID.tsv",
                  header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)

otu <- read.table("C:/Users/arthu/Downloads/OTU_table.tsv",
                  header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)

lulu <- read.table("C:/Users/arthu/Downloads/LULU_abundance_nochim.tsv",
                   header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)

dim(asv)
dim(otu)
dim(lulu)
lulu <- t(lulu)

head(rownames(asv))
head(rownames(otu))
head(rownames(lulu))

# Identifier les contrôles
ctl_samples <- grep("-Ctl-", rownames(asv), value = TRUE)

length(ctl_samples)
head(ctl_samples)

asv  <- asv[!rownames(asv) %in% ctl_samples, ]
otu  <- otu[!rownames(otu) %in% ctl_samples, ]
lulu <- lulu[!rownames(lulu) %in% ctl_samples, ]

dim(asv)
dim(otu)
dim(lulu)

asv_rel  <- decostand(asv, method = "total")
otu_rel  <- decostand(otu, method = "total")
lulu_rel <- decostand(lulu, method = "total")

dist_asv  <- vegdist(asv_rel, method = "bray")
dist_otu  <- vegdist(otu_rel, method = "bray")
dist_lulu <- vegdist(lulu_rel, method = "bray")


pcoa_asv  <- cmdscale(dist_asv, k = 5, eig = TRUE)
pcoa_otu  <- cmdscale(dist_otu, k = 5, eig = TRUE)
pcoa_lulu <- cmdscale(dist_lulu, k = 5, eig = TRUE)

proc_asv_otu  <- protest(pcoa_asv$points, pcoa_otu$points, permutations = 999)
proc_asv_lulu <- protest(pcoa_asv$points, pcoa_lulu$points, permutations = 999)
proc_otu_lulu <- protest(pcoa_otu$points, pcoa_lulu$points, permutations = 999)

proc_asv_otu
proc_asv_lulu
proc_otu_lulu

mantel(dist_asv, dist_otu, permutations = 999)
mantel(dist_asv, dist_lulu, permutations = 999)
mantel(dist_otu, dist_lulu, permutations = 999)

df_asv <- as.data.frame(pcoa_asv$points) %>%
  mutate(pipeline = "ASV", Sample_ID = rownames(.))

df_otu <- as.data.frame(pcoa_otu$points) %>%
  mutate(pipeline = "OTU", Sample_ID = rownames(.))

df_lulu <- as.data.frame(pcoa_lulu$points) %>%
  mutate(pipeline = "LULU", Sample_ID = rownames(.))

df_all <- bind_rows(df_asv, df_otu, df_lulu)

ggplot(df_all, aes(V1, V2)) +
  geom_point(alpha = 0.6) +
  facet_wrap(~pipeline) +
  theme_minimal()

library(dplyr)
library(tidyr)
library(ggplot2)
library(vegan)

# Matrices : lignes = échantillons, colonnes = ASV/OTU
# asv, otu, lulu

# ---------------------------------------------------------
# 1) Richesse observée par échantillon
# ---------------------------------------------------------

rich_asv <- specnumber(asv)
rich_otu <- specnumber(otu)
rich_lulu <- specnumber(lulu)

rich_pipeline <- data.frame(
  Sample_ID = names(rich_asv),
  ASV  = rich_asv,
  OTU  = rich_otu[names(rich_asv)],
  LULU = rich_lulu[names(rich_asv)]
)

head(rich_pipeline)

rich_long <- rich_pipeline %>%
  pivot_longer(
    cols = c(ASV, OTU, LULU),
    names_to = "Pipeline",
    values_to = "Observed_richness"
  )

ggplot(rich_long, aes(x = Pipeline, y = Observed_richness, fill = Pipeline)) +
  geom_violin(alpha = 0.5, trim = FALSE) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.12, alpha = 0.25, size = 1) +
  theme_classic() +
  labs(
    x = NULL,
    y = "Richesse observée par échantillon",
    title = "Comparaison de la richesse observée entre pipelines"
  )

summary(rich_pipeline)

cor(rich_pipeline[, c("ASV", "OTU", "LULU")],
    method = "spearman",
    use = "complete.obs")

library(ggplot2)

ggplot(rich_pipeline, aes(x = ASV, y = OTU)) +
  geom_point(alpha = 0.6) +
  
  # ligne 1:1
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") +
  
  theme_classic() +
  labs(
    x = "Richesse ASV",
    y = "Richesse OTU",
    title = "Comparaison richesse ASV vs OTU"
  )

ggplot(rich_pipeline, aes(x = ASV, y = LULU)) +
  geom_point(alpha = 0.6) +
  
  # ligne 1:1
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") +
  
  theme_classic() +
  labs(
    x = "Richesse ASV",
    y = "Richesse LULU",
    title = "Comparaison richesse ASV vs LULU")


library(dplyr)
library(tidyr)
library(ggplot2)

rich_long2 <- rich_pipeline %>%
  pivot_longer(
    cols = c(OTU, LULU),
    names_to = "Pipeline",
    values_to = "Richness"
  )

ggplot(rich_long2, aes(x = ASV, y = Richness, color = Pipeline)) +
  geom_point(alpha = 0.7, size = 2) +
  
  # ligne 1:1
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  
  theme_classic() +
  labs(
    x = "Richesse ASV",
    y = "Richesse (OTU / LULU)",
    title = "Comparaison OTU et LULU par rapport à ASV"
  )

ggplot(rich_long2, aes(x = ASV, y = Richness, color = Pipeline)) +
  geom_point(alpha = 0.6, size = 2) +
  # régression sans intercept
  geom_smooth(method = "lm", formula = y ~ x - 1, se = FALSE, linewidth = 1) +
  # ligne 1:1
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  theme_classic()

# =========================================================
# Panel comparatif ASV / OTU / LULU
# =========================================================

library(tidyverse)
library(vegan)
library(patchwork)

# ---------------------------------------------------------
# 1) Préparation des abondances relatives et distances
# ---------------------------------------------------------

asv_rel  <- decostand(asv, method = "total")
otu_rel  <- decostand(otu, method = "total")
lulu_rel <- decostand(lulu, method = "total")

dist_asv  <- vegdist(asv_rel, method = "bray")
dist_otu  <- vegdist(otu_rel, method = "bray")
dist_lulu <- vegdist(lulu_rel, method = "bray")

# ---------------------------------------------------------
# 2) PCoA
# ---------------------------------------------------------

pcoa_asv  <- cmdscale(dist_asv,  k = 5, eig = TRUE)
pcoa_otu  <- cmdscale(dist_otu,  k = 5, eig = TRUE)
pcoa_lulu <- cmdscale(dist_lulu, k = 5, eig = TRUE)

get_var_exp <- function(pcoa) {
  eig_pos <- pcoa$eig[pcoa$eig > 0]
  round(100 * eig_pos / sum(eig_pos), 1)
}

var_asv  <- get_var_exp(pcoa_asv)
var_otu  <- get_var_exp(pcoa_otu)
var_lulu <- get_var_exp(pcoa_lulu)

df_asv <- as.data.frame(pcoa_asv$points[, 1:2]) %>%
  rename(Axis1 = V1, Axis2 = V2) %>%
  mutate(Pipeline = "ASV", Sample_ID = rownames(.))

df_otu <- as.data.frame(pcoa_otu$points[, 1:2]) %>%
  rename(Axis1 = V1, Axis2 = V2) %>%
  mutate(Pipeline = "OTU 97%", Sample_ID = rownames(.))

df_lulu <- as.data.frame(pcoa_lulu$points[, 1:2]) %>%
  rename(Axis1 = V1, Axis2 = V2) %>%
  mutate(Pipeline = "LULU", Sample_ID = rownames(.))

df_pcoa <- bind_rows(df_asv, df_otu, df_lulu)

p_A <- ggplot(df_pcoa, aes(Axis1, Axis2)) +
  geom_point(alpha = 0.55, size = 1.4) +
  facet_wrap(~ Pipeline, scales = "free") +
  theme_classic(base_size = 9) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold", size = 10)
  ) +
  labs(
    title = "A. Structure des communautés selon les pipelines",
    x = "PCoA1",
    y = "PCoA2"
  )

# ---------------------------------------------------------
# 3) Richesse observée
# ---------------------------------------------------------

rich_asv  <- specnumber(asv)
rich_otu  <- specnumber(otu)
rich_lulu <- specnumber(lulu)

rich_pipeline <- data.frame(
  Sample_ID = names(rich_asv),
  ASV  = rich_asv,
  OTU  = rich_otu[names(rich_asv)],
  LULU = rich_lulu[names(rich_asv)]
)

rich_long <- rich_pipeline %>%
  pivot_longer(
    cols = c(ASV, OTU, LULU),
    names_to = "Pipeline",
    values_to = "Observed_richness"
  ) %>%
  mutate(
    Pipeline = recode(
      Pipeline,
      "ASV" = "ASV",
      "OTU" = "OTU 97%",
      "LULU" = "LULU"
    )
  )

p_B <- ggplot(rich_long, aes(x = Pipeline, y = Observed_richness, fill = Pipeline)) +
  geom_violin(alpha = 0.45, trim = FALSE, linewidth = 0.3) +
  geom_boxplot(width = 0.16, outlier.shape = NA, alpha = 0.8, linewidth = 0.3) +
  geom_jitter(width = 0.10, alpha = 0.25, size = 0.7) +
  theme_classic(base_size = 9) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 10)
  ) +
  labs(
    title = "B. Richesse observée par échantillon",
    x = NULL,
    y = "Richesse observée"
  )

# ---------------------------------------------------------
# 4) Relation richesse ASV vs OTU / LULU
# ---------------------------------------------------------

rich_long2 <- rich_pipeline %>%
  pivot_longer(
    cols = c(OTU, LULU),
    names_to = "Pipeline",
    values_to = "Richness"
  ) %>%
  mutate(
    Pipeline = recode(
      Pipeline,
      "OTU" = "OTU 97%",
      "LULU" = "LULU"
    )
  )

p_C <- ggplot(rich_long2, aes(x = ASV, y = Richness, color = Pipeline)) +
  geom_point(alpha = 0.55, size = 1.4) +
  geom_smooth(
    method = "lm",
    formula = y ~ x - 1,
    se = FALSE,
    linewidth = 0.8
  ) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.4) +
  theme_classic(base_size = 9) +
  theme(
    legend.position = "bottom",
    legend.title = element_blank(),
    plot.title = element_text(face = "bold", size = 10)
  ) +
  labs(
    title = "C. Richesse OTU/LULU par rapport aux ASV",
    x = "Richesse ASV",
    y = "Richesse OTU / LULU"
  )

# ---------------------------------------------------------
# 5) Synthèse Mantel + Procrustes
# ---------------------------------------------------------

mantel_asv_otu  <- mantel(dist_asv, dist_otu, permutations = 999)
mantel_asv_lulu <- mantel(dist_asv, dist_lulu, permutations = 999)
mantel_otu_lulu <- mantel(dist_otu, dist_lulu, permutations = 999)

proc_asv_otu  <- protest(pcoa_asv$points[, 1:5], pcoa_otu$points[, 1:5], permutations = 999)
proc_asv_lulu <- protest(pcoa_asv$points[, 1:5], pcoa_lulu$points[, 1:5], permutations = 999)
proc_otu_lulu <- protest(pcoa_otu$points[, 1:5], pcoa_lulu$points[, 1:5], permutations = 999)

stats_df <- tibble(
  Comparaison = c("ASV vs OTU", "ASV vs LULU", "OTU vs LULU"),
  Mantel_r = c(
    mantel_asv_otu$statistic,
    mantel_asv_lulu$statistic,
    mantel_otu_lulu$statistic
  ),
  Mantel_p = c(
    mantel_asv_otu$signif,
    mantel_asv_lulu$signif,
    mantel_otu_lulu$signif
  ),
  Procrustes_r = c(
    proc_asv_otu$t0,
    proc_asv_lulu$t0,
    proc_otu_lulu$t0
  ),
  Procrustes_p = c(
    proc_asv_otu$signif,
    proc_asv_lulu$signif,
    proc_otu_lulu$signif
  )
) %>%
  pivot_longer(
    cols = c(Mantel_r, Procrustes_r),
    names_to = "Test",
    values_to = "Correlation"
  ) %>%
  mutate(
    Test = recode(
      Test,
      "Mantel_r" = "Mantel",
      "Procrustes_r" = "Procrustes"
    ),
    p_value = case_when(
      Test == "Mantel" ~ Mantel_p,
      Test == "Procrustes" ~ Procrustes_p
    ),
    label = paste0("r = ", round(Correlation, 2), "\np = ", signif(p_value, 2))
  )

p_D <- ggplot(stats_df, aes(x = Comparaison, y = Test, fill = Correlation)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = label), size = 2.7) +
  scale_fill_viridis_c(
    option = "D",
    limits = c(0, 1),
    name = "Corrélation"
  ) +
  theme_classic(base_size = 9) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    axis.title = element_blank(),
    plot.title = element_text(face = "bold", size = 10),
    legend.position = "right"
  ) +
  labs(
    title = "D. Concordance entre pipelines"
  )

# ---------------------------------------------------------
# 6) Assemblage du panel
# ---------------------------------------------------------

panel_pipeline <- (p_A / (p_B | p_C) / p_D) +
  plot_layout(heights = c(1.15, 1, 0.8)) +
  plot_annotation(
    title = "Effet des stratégies de traitement bioinformatique sur la structure et la richesse des communautés",
    theme = theme(
      plot.title = element_text(face = "bold", size = 12, hjust = 0.5)
    )
  )

panel_pipeline

# ---------------------------------------------------------
# 7) Export
# ---------------------------------------------------------

ggsave(
  filename = "panel_comparaison_ASV_OTU_LULU.png",
  plot = panel_pipeline,
  width = 190,
  height = 220,
  units = "mm",
  dpi = 600
)

ggsave(
  filename = "panel_comparaison_ASV_OTU_LULU.pdf",
  plot = panel_pipeline,
  width = 190,
  height = 220,
  units = "mm"
)