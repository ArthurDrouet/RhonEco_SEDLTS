
### Project           : BactoTraits, a trait database for exploring functional diversity of bacterial communities
### Author(s)         : Vincent Laderriere, Philippe Usseglio-Polatera, Florence Maunoury-Danger, Aurélie Cébron
### Date              : 01/2026
### Article DOI       : https://doi.org/10.1038/s41597-026-06652-2
### Requirements      : R version 4.5.2
### Step              : #6, calcul of the weighted mean trait profiles of the bacterial 
###                   community per samples using csv user input, "abundance_user_data.csv"
### Related inputs    : DATA_TRAITS_PER_OTU.csv; abundance_user_data.csv (user file)
### Related outputs   : DATA_TRAITS_PER_SAMPLE.csv

#################################
library(dplyr)

# -----------------------------
# 1) Charger la table de traits complète
# -----------------------------
data_traits_otu_full <- read.csv2(
  "OUTPUTS/PS_Filt/DATA_TRAITS_PER_OTU_TRUE.csv",
  check.names = FALSE,
  na = c("NaN", "NA", "", " ")
)
abundance_table <-  read.csv2("INPUTS/PS_Filt/abund_table_BactoTraits_format.csv", check.names=F) %>% 
  mutate_if(is.integer, as.numeric) %>% 
  replace(is.na(.), 0)

# Vérif noms de colonnes
colnames(data_traits_otu_full)[1:5]
colnames(abundance_table)[1:5]

# -----------------------------
# 2) Garder seulement les ASV communs
# -----------------------------
asv_traits <- as.character(data_traits_otu_full$OTU_name)
asv_abund  <- as.character(abundance_table$ASV_name)

common_asv <- intersect(asv_traits, asv_abund)

cat("ASV dans traits    :", length(asv_traits), "\n")
cat("ASV dans abundance :", length(asv_abund), "\n")
cat("ASV communs        :", length(common_asv), "\n")

# Filtrer les deux tables
data_traits_otu_full <- data_traits_otu_full %>%
  filter(OTU_name %in% common_asv)

abundance_table_matched <- abundance_table %>%
  filter(ASV_name %in% common_asv)

# -----------------------------
# 3) Réordonner la table d'abondance
#    pour matcher exactement la table de traits
# -----------------------------
abundance_table_matched <- abundance_table_matched[
  match(data_traits_otu_full$OTU_name, abundance_table_matched$ASV_name),
]

# -----------------------------
# 4) Vérifications
# -----------------------------
cat("nrow traits filtrée    :", nrow(data_traits_otu_full), "\n")
cat("nrow abundance filtrée :", nrow(abundance_table_matched), "\n")

# même nombre de lignes
stopifnot(nrow(data_traits_otu_full) == nrow(abundance_table_matched))

# même ordre exact
stopifnot(all(as.character(data_traits_otu_full$OTU_name) == as.character(abundance_table_matched$ASV_name)))

cat("Matching parfait entre traits et abundance ✅\n")

abundance_table <- abundance_table_matched
#########################

### Setup
message("Script #6: Setup")
rm(list=ls()[ls() %not_in% c("start_time","%not_in%","lib.localisation")])
library(tidyverse)
library(purrr)
library(readr)
library(conflicted)
library(progress)
conflict_prefer_all(winner = "dplyr")


### Generic functions
`%not_in%` <- Negate(`%in%`)


####
#### 1/1 # TAXONOMIC INFERENCE OF BACTOTRAITS USING USER'S OTU TABLE -----------
####


# Calcul of the relative proportion of each modality of each trait, and for each sample, 
# from the relative abundance of each OTU within the community.


### Import of the OTU table by sample and removing the OTU column
# abundance_table <-  read.csv2("INPUTS/PS_Filt/abund_table_BactoTraits_format.csv", check.names=F) %>% 
#   mutate_if(is.integer, as.numeric) %>% 
#   replace(is.na(.), 0)
n_samples <- ncol(abundance_table) - 1
n_sequences <- unique(apply(abundance_table[,-c(1)], MARGIN=2, FUN=sum))

### If a supplementary rarefaction is needed ?
# Calculation of the number of sequences performed per sample, equivalent to sampling effort 
# (a single value is expected). "abundance_table" has to be changed for "abundance_table_rarefied"
# if you want to only keep the 0.1% most abundant OTU/ASVs. OTU_table is filtered using this value 
# in order to remove sequences with too few reads (1/1000 of the number of reads).
# See L53-54 of the code if you want to run this supplementary filter. Not the case in this configuration.
abundance_table_rarefied <- abundance_table %>%
  mutate_if(is.integer, as.numeric) %>%
  pivot_longer(-ASV_name, names_to= "Sample", values_to="Reads") %>%
  group_by(ASV_name) %>%
  summarize(Abundance = sum(Reads)) %>%
  mutate(Percentage = Abundance/sum(Abundance)*100) %>%
  ungroup() %>%
  filter(Percentage > 0.1)


### Import of data_traits_otu.csv from script #5 and filter traits without OTU or taxonomic affiliation
data_traits_otu <- read.csv2("OUTPUTS/PS_Filt/DATA_TRAITS_PER_OTU_TRUE.csv", check.names=F, na=c("NaN","NA",""," ")) %>% 
  mutate_if(is.integer, as.numeric) %>% 
  filter(OTU_name %in% abundance_table$ASV_name) %>% 
  #filter(OTU_name %in% abundance_table_rarefied$OTU_name) %>% # If rarefaction is required
  select(-c("Taxonomic_affiliation","OTU_name"))


### Collecting data in a list for each individual trait 
### List of traits
# if(!exists("list_traits")) { 
#   list_traits <- list(
#     ### BacDive
#     "gram_stain", 
#     "cell_length", 
#     "cell_width", 
#     "cell_shape", 
#     "motility", 
#     "flagellum_arrangement",
#     "pigmentation_production", 
#     #"colony_size", 
#     "colony_color", 
#     "forms_multicellular_complex", 
#     "temperature_opt", 
#     "temperature_preference", 
#     "temperature_range", 
#     "temperature_delta", 
#     "pH_opt", 
#     "pH_preference", 
#     "pH_range", 
#     "pH_delta", 
#     "spore_formation",
#     "halophily_opt", 
#     "halophily_preference", 
#     "halophily_range",
#     "halophily_delta", 
#     "oxygen_tolerance", 
#     #"metabolite_utilization_kind", 
#     "antibiotic_resistance_frequency",
#     "energy_source",
#     "electron_donnor",
#     "carbon_source", 
#     #"isolation_source_tag_1", 
#     #"sample_type", 
#     #"pathogenicity", 
#     "biosafety_level", 
#     "gc_content",
#     ### rrnDB
#     "rRNA16S_gene_copies",
#     ### genomesizeR
#     "estimated_genome_size") }
if(!exists("list_traits")) { 
  list_traits <- list(
    "Gram_positive",
    "Cell_length",
    "Cell_width",
    "Cell_shape_rod",
    "Motility",
    "Pigment",
    "Temperature_pref",
    "PH_pref",
    "Spore",
    "Halophily",
    "Oxygen",
    "Energy_source",
    "Electron_donor",
    "Carbon_source",
    "Biosafety",
    "GC",
    "Copy16S",
    "Genome_size") }
    
# LOOP
my_traits <- list()
for(ft in list_traits) { 
  df <- data_traits_otu[grep(paste0(ft), colnames(data_traits_otu))]
  my_traits[[ft]] <- df }


### Relative proportion of modalities of each trait from the relative abundance of each OTU and 
# compilation of all samples in one dataframe.
query <- NULL
progressionBar <- progress_bar$new(format = "(:spin) [:bar] :percent [Elapsed time: :elapsedfull || Estimated time remaining: :eta]",
                                   total = length(my_traits),
                                   complete = "=",   # Completion bar character
                                   incomplete = "-", # Incomplete bar character
                                   current = ">",    # Current bar character
                                   clear = T,    # If TRUE, clears the bar when finish
                                   width = 120)      # Width of the progress bar

library(dplyr)

# -----------------------------
# 1) Charger la table de traits complète
# -----------------------------
data_traits_otu_full <- read.csv2(
  "OUTPUTS/PS_Filt/DATA_TRAITS_PER_OTU_TRUE.csv",
  check.names = FALSE,
  na = c("NaN", "NA", "", " ")
)

# Vérif noms de colonnes
colnames(data_traits_otu_full)[1:5]
colnames(abundance_table)[1:5]

# -----------------------------
# 2) Garder seulement les ASV communs
# -----------------------------
asv_traits <- as.character(data_traits_otu_full$OTU_name)
asv_abund  <- as.character(abundance_table$ASV_name)

common_asv <- intersect(asv_traits, asv_abund)

cat("ASV dans traits    :", length(asv_traits), "\n")
cat("ASV dans abundance :", length(asv_abund), "\n")
cat("ASV communs        :", length(common_asv), "\n")

# Filtrer les deux tables
data_traits_otu_full <- data_traits_otu_full %>%
  filter(OTU_name %in% common_asv)

abundance_table_matched <- abundance_table %>%
  filter(ASV_name %in% common_asv)

# -----------------------------
# 3) Réordonner la table d'abondance
#    pour matcher exactement la table de traits
# -----------------------------
abundance_table_matched <- abundance_table_matched[
  match(data_traits_otu_full$OTU_name, abundance_table_matched$ASV_name),
]

# -----------------------------
# 4) Vérifications
# -----------------------------
cat("nrow traits filtrée    :", nrow(data_traits_otu_full), "\n")
cat("nrow abundance filtrée :", nrow(abundance_table_matched), "\n")

# même nombre de lignes
stopifnot(nrow(data_traits_otu_full) == nrow(abundance_table_matched))

# même ordre exact
stopifnot(all(as.character(data_traits_otu_full$OTU_name) == as.character(abundance_table_matched$ASV_name)))

cat("Matching parfait entre traits et abundance ✅\n")

message("Script #6: Calcul of the relative proportion of use of each modality, for each trait, for each sample, at the community level")
for(ft in 1:length(my_traits)) {
  progressionBar$tick()
  
  tab_to_fill <- as.data.frame(matrix(NA, nrow=n_samples, ncol=ncol(my_traits[[ft]]))) %>% 
    set_names(names(my_traits[[ft]])) %>% 
    mutate_all(as.numeric)
  
  for(j in 2:ncol(abundance_table)) {
    trait_n <- na.omit(bind_cols(as.data.frame(my_traits[[ft]]), as.data.frame((abundance_table[,j]))))
    n_seq <- c(trait_n[,ncol(trait_n)])
    otu <- as.data.frame(trait_n[,(1:ncol(trait_n)-1)])
    
    for(k in 1:nrow(otu)) {
      for(l in 1:ncol(otu)) {
        otu[k,l] <- (otu[k,l]*n_seq[k]) / sum(n_seq) } }
    
    tab_to_fill[(j-1),] <- otu %>% summarise_all(sum, na.rm=T) }
  
  query[[ft]] <- tab_to_fill }


### Final formatting step : joining all tables in order to have all samples together
data_traits_per_sample <- as.data.frame(do.call("cbind", query)) %>% 
  mutate(samples=names(abundance_table[2:ncol(abundance_table)]), .before=names(query)[1]) 


### Save
write.csv2(data_traits_per_sample, "OUTPUTS/PS_Filt/DATA_TRAITS_PER_SAMPLE_TRUE.csv", row.names=F)


### THE END.
message("###### THE END. ######
Your results are ready!")

