
### Project           : BactoTraits, a trait database for exploring functional diversity of bacterial communities
### Author(s)         : Vincent Laderriere, Philippe Usseglio-Polatera, Florence Maunoury-Danger, Aurélie Cébron
### Date              : 01/2026
### Article DOI       : https://doi.org/10.1038/s41597-026-06652-2
### Requirements      : R version 4.5.2 and following packages present in "LIBRARY" folder
### Commentary        : In order to use BacDive API, a user account and therefore credentials are required. 
###                   See https://api.bacdive.dsmz.de/. You need to enter your credentials L129 and 130 of the present script.
###                   We've provided all the outputs from our last run (December 2025). Thus, the user doesn't necessarily 
###                   need to update BacDive (scripts #1 to #4) and can go straight to analyzing their own data via scripts #5 and #6. 
###                   In that case, the user can skip the source() command lines for scripts #1 to #4.
###                   However, if an update of BacDive is required, the user must run scripts #1 to #6 depending 
###                   on the stages to complete. 


####
#### 1/3 # SETUP ---------------------------------------------------------------
####


### Requirements
rm(list=ls())
set.seed(seed = 123)
options(scipen = 99)
lib.localisation <- "LIBRARY/"


### Packages 
#install.packages(pkgs = "BacDive", repos = "http://R-Forge.R-project.org", lib=lib.localisation)
#install.packages("remotes", lib=lib.localisation)
#remotes::install_github("https://github.com/ScionResearch/genomesizeR", lib=lib.localisation, force=T) ### Git is a prerequisite to use genomesizeR

# Define vector of packages to load
.libPaths(c( .libPaths(), lib.localisation))
needed_packages <- c("rrapply", 
                     "stringr", 
                     "purrr", 
                     "conflicted", 
                     "progress", 
                     "seqinr", 
                     "R.utils",
                     "readr",
                     "BacDive",
                     "genomesizeR",
                     "tidyverse")

# Load all packages at once
invisible(
  suppressMessages(
  lapply(needed_packages, 
         library, 
         lib.loc=lib.localisation, 
         character.only=T,
         quietly=T)))


### Configuration
conflict_prefer_all(winner = "dplyr", quiet=T)


### Generic functions
`%not_in%` <- Negate(`%in%`)


####
#### 2/3 # BacDive CREDENTIALS AND LIST OF DESIRED TRAITS ----------------------
####


### You need a BacDive account to use the API, see https://api.bacdive.dsmz.de/ to create
# your credentials and complete the following two vectors: 
my_bacdive_username <- ""
my_bacdive_password <- ""


### List of traits
# Do you want all the coded traits in your final dataset ? 
# !!!WARNING: The list of traits is contained in the ‘list_traits’ object. 
# If you modify the list in this MAIN script, the script suite will automatically 
# take this list into account, but the reverse is not true. If the user choose to 
# run these scripts independently without using the MAIN script, the list_traits 
# object has to be modify in the scripts #3 to #6!!!
# Here, we choose to withdraw the five following potential traits because they 
# were coded either despite a lack of data, or for lack of clear meaning, or because 
# if we are not sure we did code them concisely and correctly :
# "colony_size", "metabolite_utilization_kind", "isolation_source_tag_1", "sample_type" and "pathogenicity".
list_traits <- list(
  ### BacDive
  "gram_stain", 
  "cell_length", 
  "cell_width", 
  "cell_shape", 
  "motility", 
  "flagellum_arrangement",
  "pigmentation_production", 
  #"colony_size", 
  "colony_color", 
  "forms_multicellular_complex", 
  "temperature_opt", 
  "temperature_preference", 
  "temperature_range", 
  "temperature_delta", 
  "pH_opt", 
  "pH_preference", 
  "pH_range", 
  "pH_delta", 
  "spore_formation",
  "halophily_opt", 
  "halophily_preference", 
  "halophily_range",
  "halophily_delta", 
  "oxygen_tolerance", 
  #"metabolite_utilization_kind", 
  "antibiotic_resistance_frequency",
  "energy_source",
  "electron_donnor",
  "carbon_source", 
  #"isolation_source_tag_1", 
  #"sample_type", 
  #"pathogenicity", 
  "biosafety_level", 
  "gc_content",
  ### rrnDB
  "rRNA16S_gene_copies",
  ### genomesizeR
  "estimated_genome_size")


####
#### 3/3 # RUN OF THE SCRIPTS SUCCESSIVELY -------------------------------------
####


### Timer to measure the time required for the user to complete the desired step(s) if needed
start_time <- Sys.time()


### 1: Download and formatting BacDive data
source(file="SCRIPTS/1__bacdive_fetch().R", encoding="UTF-8")
# Related inputs    : none
# Related outputs   : BACDIVE_DATA_UNFORMATTED.csv; BACDIVE_DATA_FORMATTED.csv


### 2: Download of the last updated taxonomy using SILVA and 
source(file="SCRIPTS/2__silva_rrndb_genomesizeR.R", encoding="UTF-8")
# Related inputs    : SILVA_138.2_SSURef_tax_silva.fasta; rrnDB-5.10.tsv; 
#                   genomesizeRdata_v1.0.3.tar; BACDIVE_DATA_FORMATTED.csv
# Related outputs   : BACDIVE_SILVA_UPDATED.csv


### 3: Class and Fuzzy coding
source(file="SCRIPTS/3__fuzzy_coding.R", encoding="UTF-8")
# Related inputs    : BACDIVE_DATA_FORMATTED.csv; genomesize_R_dataset; rrnDB_dataset
# Related outputs   : one "_fuzzy.csv" file per trait


### 4: Frequency coding and compilation of BactoTraits dataset
source(file="SCRIPTS/4__frequency_coding.R", encoding="UTF-8")
# Related inputs    : BACDIVE_SILVA_UPDATED.csv; one _fuzzy.csv file per trait
# Related outputs   : BACTOTRAITS_DATASET.csv; BACTOTRAITS_DATASET_FOCUSLVL.csv; one "_frequency.csv" file per trait


### Final "BACTOTRAITS_DATABSET.csv" ready to be used in the "OUTPUTS" folder


### 5: Taxonomical inference using csv user input, "user_taxonomy_table.csv"
source(file="SCRIPTS/5__link_traits_otu.R", encoding="UTF-8")
# Related inputs    : BACTOTRAITS_DATASET.csv; taxonomy_table.csv (user file; missing values must be "NA")
# Related outputs   : DATA_TRAITS_PER_OTU.csv; USER_AFFILIATION_SUMMARY.csv; USER_AFFILIATION_SUMMARY_PLOT.tiff


### 6: Calcul of the weighted mean trait profiles of the bacterial community per samples using csv user input, "user_abundance_table.csv"
source(file="SCRIPTS/6__link_traits_sample.R", encoding="UTF-8")
# Related inputs    : DATA_TRAITS_PER_OTU.csv; abundance_table.csv (user file; missing values must be "NA")
# Related outputs   : DATA_TRAITS_PER_SAMPLE.csv


### Final user results ready-to-analyse saved as "DATA_TRAITS_PER_OTU.csv" and "DATA_TRAITS_PER_SAMPLE.csv" 
# in the "OUTPUTS" folder


### Timer
end_time <- Sys.time()
timer <- end_time - start_time
message(timer)


