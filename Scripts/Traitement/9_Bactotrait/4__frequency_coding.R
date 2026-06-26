
### Project           : BactoTraits, a trait database for exploring functional diversity of bacterial communities
### Author(s)         : Vincent Laderriere, Philippe Usseglio-Polatera, Florence Maunoury-Danger, Aurélie Cébron
### Date              : 01/2026
### Article DOI       : https://doi.org/10.1038/s41597-026-06652-2
### Requirements      : R version 4.5.2
### Step              : #4, frequency coding and compilation of bactotraits database
### Related inputs    : BACDIVE_DATA_FORMATTED.csv and one _fuzzy.csv file per trait
### Related outputs   : BACTOTRAITS_DATASET.csv; BACTOTRAITS_DATASET_FOCUSLVL.csv; one "_frequency.csv" file per trait and one _frequency.csv file per trait


### Setup
message("Script #4: Setup")
rm(list=ls()[ls() %not_in% c("start_time","%not_in%","lib.localisation")])
#library(tidyverse)
#library(conflicted)
#library(progress)
#conflict_prefer_all(winner = "dplyr")


### Generic functions
`%not_in%` <- Negate(`%in%`)


####
#### 1/3 # FUNCTION OF FREQUENCY CODING ----------------------------------------
####


### Frequency coding using the "_fuzzy.csv" file per trait produced in script #3. For each row, 
# find the "1" cells in "df" and divide by the sum of the modalities. The results are stored in a new dataframe: 
# "frequency_df".
frequency_coding <- function(df, frequency_df) { 
  
  progressionBar <- progress_bar$new(format = "(:spin) [:bar] :percent [Elapsed time: :elapsedfull || Estimated time remaining: :eta]",
                                     total = nrow(df),
                                     complete = "=",   # Completion bar character
                                     incomplete = "-", # Incomplete bar character
                                     current = ">",    # Current bar character
                                     clear = T,    # If TRUE, clears the bar when finish
                                     width = 100)      # Width of the progress bar
  
  df <- df %>% column_to_rownames("BacDive_id")
  frequency_df <- df
  df <- add_column(df, sum_class = rowSums(df))
  
  for (i in 1:nrow(frequency_df)) {
    progressionBar$tick()
    
    for (j in 1:ncol(frequency_df)) {
      if (!is.na(frequency_df[i,j])) {
        frequency_df[i,j] <- frequency_df[i,j]/df[i,"sum_class"]
        
      }
    }
  }
  
  return(frequency_df)
}


####
#### 2/3 # FREQUENCY CODING OF OUR TRAITS --------------------------------------
####


### List of traits
# Do you want all the coded traits in your final database ? 
# Here, we choose to withdraw the five following potential traits because they were coded despite 
# a lack of data or because if we are not sure we did code them concisely and correctly :
# "colony_size", "metabolite_utilization_kind", "isolation_source_tag_1", "sample_type" and "pathogenicity".
### List of traits
if(!exists("list_traits")) { 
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
    "estimated_genome_size") }


### FREQUENCY CODING LOOP
n_iter = 0
for(ft in list_traits) { 
  n_iter = n_iter + 1
  message(paste("Script #4: Frequency coding of ", ft, " (", n_iter, "/", length(list_traits), ")", sep = ""))
  
  trait_n <- read.csv2(paste0("OUTPUTS/PER_TRAIT/",ft,"_fuzzy.csv"), 
                       check.names=F)
  
  trait_n_frequency <- frequency_coding(trait_n, noquote(paste0(ft,"_frequency"))) %>% 
    rownames_to_column("BacDive_id") %>% 
    mutate(BacDive_id=as.character(BacDive_id))
  
  write.csv2(trait_n_frequency, paste0("OUTPUTS/PER_TRAIT/", ft,"_frequency.csv"), row.names=F) 
  rm(list=c("trait_n","trait_n_frequency"))
}


####
#### 3/3 # COMPILATION OF ALL FREQUENCY DATAFRAMES : BactoTraits DATABASE ------
####


# From this step on, taxonomic information is given with column names having the first 
# letter in uppercase in order to facilitate correspondence between column names and cell values. 
# This include the following columns :
# ID, Phylum, Class, Order, Family, Species
# The columns related to traits and modalities remain all in lowercase.

message("Script #4: Compilation of all frequency coded datraframes and update of taxonomy using SILVA")
### Import of the list of IDs
list_bacdive_id <- read.csv2("INPUTS/BACDIVE_DATA_FORMATTED.csv", 
                             na=c("na","NA",""," "), 
                             stringsAsFactors=F, 
                             check.names=F,
                             colClasses=c(BacDive_id="character")) %>% 
  select(BacDive_id)


### Import of all new frequency dataframes using the pattern "_frequency.csv" and reorder it 
# to fit the order in list_traits. 
filenames <- list.files(path="OUTPUTS/PER_TRAIT", pattern="_frequency.csv")
filenames <- paste(unlist(list_traits), "_frequency.csv", sep="")[order(filenames)]
filenames <- filenames[filenames %in% c(paste0(list_traits, "_frequency.csv"))]
names <- substr(x=filenames, start=1, stop=nchar(filenames)-4)

# Loop to create a frequency dataframe for each trait
for (k in 1:length(filenames)) {
  assign(names[[k]] , read.csv2(paste0("OUTPUTS/PER_TRAIT/", filenames[k]), check.names=F) %>% 
           mutate(BacDive_id=as.character(BacDive_id))) 
}


### Compilation of frequency dataframes into a single dataframe
df_list <- append(list(list_bacdive_id), mget(names), after = 1)


### Binding and suppression of the columns containing the sum of classes
bactotraits_dataset <- df_list %>% reduce(full_join, by='BacDive_id')


### Import of the updated taxonomy and suppression of rows containing only NAs in traits columns
bacdive_silva_updated <- read.csv2("INPUTS/BACDIVE_SILVA_UPDATED.csv", 
                                   check.names=F,
                                   colClasses=c(BacDive_id="character"))

bactotraits_dataset <- full_join(x=bacdive_silva_updated, 
                                 y=bactotraits_dataset, 
                                 by="BacDive_id", 
                                 relationship="many-to-many") %>% 
  relocate(BacDive_id, 
           NCBI_tax_id, 
           NCBI_associated_level, 
           rRDNA16S_accession, 
           Taxonomy_upd_method,
           Phylum,
           Class,
           Order,
           Family,
           Genus, 
           Species) %>% 
  mutate(across(BacDive_id:Species, ~as.character(.))) %>% 
  filter(!if_all(c("Phylum":"Species"), is.na)) %>% 
  filter(rowSums(across(where(is.numeric)), na.rm=T) > 0)


### Save
write.csv2(bactotraits_dataset, "OUTPUTS/BACTOTRAITS_DATASET.csv", row.names=F)


### In the case of a compilation of BactoTraits for a given taxonomic level: here 
# the genus level. If another taxonomic level is desired, simply modify the 
# intended_taxonomic_level vector.
intended_taxonomic_level <- c("Phylum", "Class", "Order", "Family", "Genus")

bactotraits_dataset_focuslvl <- read.csv2("OUTPUTS/BACTOTRAITS_DATASET.csv",
                                          na=c("na","NA",""," "),
                                          stringsAsFactors=F,
                                          check.names=F) %>%
  pivot_longer(cols=-c(BacDive_id:Species),
               names_to="Trait_modality",
               values_to="Value") %>%
  mutate(Trait=Trait_modality) %>%
  separate(Trait, c("Trait", "Modality"),
           sep=paste0(list_traits, collapse = "|"), extra="merge", fill="right") %>%
  mutate(Trait=Trait_modality,
         Trait=str_replace(string=Trait, pattern=paste(Modality), replacement=""),
         Modality=str_replace(string=Modality, pattern="^_", replacement="")) %>%
  group_by(across(all_of(intended_taxonomic_level))) %>%
  mutate(Total_BacDive_ids=n_distinct(BacDive_id)) %>% 
  ungroup() %>% 
  select(c(Total_BacDive_ids, all_of(intended_taxonomic_level), Trait, Modality, Trait_modality, Value)) %>% 
  group_by(across(all_of(intended_taxonomic_level)), Trait, Modality, Trait_modality) %>%
  mutate(Value=sum(Value, na.rm=T)) %>%
  distinct() %>%
  group_by(across(all_of(intended_taxonomic_level)), Trait) %>%
  mutate(SUM_TRAIT=sum(Value, na.rm=T)) %>%
  ungroup() %>%
  distinct() %>%
  mutate(Value=Value/SUM_TRAIT,
         Value=if_else(condition=is.nan(Value), true=NA, false=Value)) %>%
  select(-c(Trait, Modality, SUM_TRAIT)) %>%
  ungroup() %>%
  distinct() %>%
  pivot_wider(names_from="Trait_modality", values_from="Value") %>%
  select(c(Total_BacDive_ids, all_of(intended_taxonomic_level), starts_with(unlist(list_traits)))) %>%
  mutate(across(where(is.character), ~na_if(., ""))) %>% 
  write.csv2(., "OUTPUTS/BACTOTRAITS_DATASET_FOCUSLVL.csv", row.names=F)

