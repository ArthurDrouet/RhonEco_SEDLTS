# ============================================================
# Assign USDA soil texture class to each sample (from soil_data)
# and add it as a new column: soil_data$Texture_USDA
# Works with French decimals (comma) + empty cells.
# ============================================================

library(dplyr)
library(soiltexture)

# ---------- 0) Read data ----------
soil_data <- read.table(
  "C:/Users/arthu/Downloads/Classeur1.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)

# ---------- 1) Helper: robust FR -> numeric ----------
to_num_fr <- function(x){
  x <- trimws(as.character(x))
  x[x == ""] <- NA
  x[grepl("^na$", x, ignore.case = TRUE)] <- NA
  x <- gsub(",", ".", x)
  suppressWarnings(as.numeric(x))
}

# ---------- 2) Build clean clay/silt/sand (numeric) ----------
tmp <- soil_data %>%
  mutate(
    clay = to_num_fr(X.Argile),
    silt = to_num_fr(X.Limon),
    sand = to_num_fr(X.Sable)
  )

# rows where we can classify (no missing texture values)
idx_ok <- which(!is.na(tmp$clay) & !is.na(tmp$silt) & !is.na(tmp$sand))

# extract only the texture columns for valid rows
tri_ok <- tmp[idx_ok, c("clay", "silt", "sand")]

# remove weird rows where sum is 0 (safety)
sum_css <- rowSums(tri_ok)
keep <- which(!is.na(sum_css) & sum_css > 0)
tri_ok  <- tri_ok[keep, , drop = FALSE]
idx_ok  <- idx_ok[keep]

# ---------- 3) Normalize to 100% (recommended) ----------
tri_ok <- tri_ok %>%
  mutate(
    clay = 100 * clay / rowSums(across(c(clay, silt, sand))),
    silt = 100 * silt / rowSums(across(c(clay, silt, sand))),
    sand = 100 * sand / rowSums(across(c(clay, silt, sand)))
  )

# ---------- 4) Classify points into USDA texture classes ----------
# In your case, TT.points.in.classes() returns a 0/1 matrix:
# rows = samples, cols = class abbreviations (Cl, SiCl, SaLo, Lo, etc.)
classes_mat <- TT.points.in.classes(
  tri.data  = tri_ok,
  class.sys = "USDA.TT",
  css.names = c("clay", "silt", "sand")
)

# Convert 0/1 matrix -> class label (column name where value is 1)
Texture_USDA_ok <- colnames(classes_mat)[max.col(classes_mat, ties.method = "first")]

# ---------- 5) Inject back into full table ----------
soil_data$Texture_USDA <- NA
soil_data$Texture_USDA[idx_ok] <- Texture_USDA_ok

# ---------- 6) Quick checks ----------
cat("Total rows:", nrow(soil_data), "\n")
cat("Rows classified:", sum(!is.na(soil_data$Texture_USDA)), "\n")
cat("Rows missing texture data:", sum(is.na(soil_data$Texture_USDA)), "\n\n")

print(table(soil_data$Texture_USDA, useNA = "ifany"))

# Optional: preview
print(head(soil_data[, c("New_sample_name", "X.Argile", "X.Limon", "X.Sable", "Texture_USDA")], 10))

# ---------- 7) Save result (optional) ----------
 write.table(soil_data,
             file = "C:/Users/arthu/Downloads/Classeur1_with_USDAclass.tsv",
             sep = "\t", row.names = FALSE, quote = FALSE)

# =========================
# LIBRARIES
# =========================

library(ggtern)
library(ggplot2)
library(dplyr)
library(viridis)
library(readxl)

# =========================
# 1) IMPORT DONNÉES
# =========================

soil_data <- read_excel(
  "D:/RhonEco_MicroBiome/Data/MetaData/METADATA_SEDLTS_RHONECO_vérifié.xlsx",
  sheet = 6
)

# =========================
# 2) USDA (fond du diagramme)
# =========================

data(USDA)

USDA_text <- USDA %>%
  group_by(Label) %>%
  summarise(
    Sand = mean(Sand, na.rm = TRUE),
    Clay = mean(Clay, na.rm = TRUE),
    Silt = mean(Silt, na.rm = TRUE),
    .groups = "drop"
  )

# =========================
# 3) NETTOYAGE DONNÉES
# =========================

soil_plot <- soil_data %>%
  mutate(
    clay = as.numeric(gsub(",", ".", trimws(Argile))),
    silt = as.numeric(gsub(",", ".", trimws(Limon))),
    sand = as.numeric(gsub(",", ".", trimws(Sable)))
  ) %>%
  filter(!is.na(clay), !is.na(silt), !is.na(sand)) %>%
  mutate(sum_css = clay + silt + sand) %>%
  filter(sum_css > 0) %>%
  mutate(
    clay = 100 * clay / sum_css,
    silt = 100 * silt / sum_css,
    sand = 100 * sand / sum_css
  )

# =========================
# 4) DIAGNOSTIC (optionnel)
# =========================

summary(soil_plot)
range(soil_plot$clay + soil_plot$silt + soil_plot$sand)

# =========================
# 5) PLOT FINAL (PROPRE)
# =========================

p_ternary <- ggtern(data = soil_plot, aes(x = sand, y = clay, z = silt)) +
  
  # USDA fond
  geom_polygon(
    data = USDA,
    aes(x = Sand, y = Clay, z = Silt, group = Label),
    fill = NA,
    color = "grey40",
    linewidth = 0.3,
    inherit.aes = FALSE
  ) +
  
  geom_text(
    data = USDA_text,
    aes(x = Sand, y = Clay, z = Silt, label = Label),
    size = 2.2,
    color = "grey30",
    inherit.aes = FALSE
  ) +
  
  # points
  geom_point(
    aes(color = Typologie, shape = Secteur),
    size = 3,
    alpha = 0.9
  ) +
  
  # couleurs
  scale_color_viridis_d(
    name = "Texture sédimentaire",
    option = "plasma"
  ) +
  
  scale_shape_discrete(
    name = "Typologie hydrologique"
  ) +
  
  # AXES (CORRECT ggtern)
  labs(
    title = "Composition granulométrique des sédiments du Rhône",
    subtitle = "Triangle textural USDA",
    x = "Sable (%)",
    y = "Argile (%)",
    z = "Limon (%)"
  ) +
  
  theme_bw() +
  theme_showarrows() +
  theme_clockwise()

print(p_ternary)

