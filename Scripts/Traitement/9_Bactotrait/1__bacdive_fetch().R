
### Project           : BactoTraits, a trait database for exploring functional diversity of bacterial communities
### Author(s)         : Vincent Laderriere, Philippe Usseglio-Polatera, Florence Maunoury-Danger, Aurélie Cébron
### Date              : 01/2026
### Article DOI       : https://doi.org/10.1038/s41597-026-06652-2
### Requirements      : R version 4.5.2
###                   In order to use BacDive API, a user account is required. 
###                   See https://api.bacdive.dsmz.de/.
### Step              : #1, download and formatting BACDIVE data
### Related inputs    : none
### Related outputs   : BACDIVE_DATA_UNFORMATTED.csv; BACDIVE_DATA_FORMATTED.csv


### Setup
message("Script #1: Setup
        You need credentials to use the API and download bacDive. 
        If not the case, please visit https://api.bacdive.dsmz.de/ to create an account")
rm(list=ls()[ls() %not_in% c("my_bacdive_username","my_bacdive_password","start_time","%not_in%","lib.localisation")])
# library(BacDive) 
# library(tidyverse)
# library(rrapply)
# library(stringr)
# library(purrr)
# library(conflicted)
# library(progress)
# conflict_prefer_all(winner = "dplyr")


### Generic functions
`%not_in%` <- Negate(`%in%`)

# Order alphabetically a cell when several words are present and separated by "-", 
# avoid multiple combinations of words.
order_alphabetically <- function(x,separator) paste(sort(unlist(strsplit(as.character(x), separator))), collapse=separator)

# If data is loaded via csv directly downloaded from the bacdive site 
# and thus if the API is therefore not used), some cells don't have the 
# IDs because of many references, the function allows to fill the missing IDs.
write_ids <- function (DF) {
  for(numb in 1:nrow(DF)) {
    print(numb)
    if(!is.na(DF[numb,"ID"])) {
      x <- DF[numb,"ID"]
    }
    if(is.na(DF[numb,"ID"]))
      DF[numb,"ID"] <- x
  }                                        
  return(DF)
}


####
#### 1/3 # BACDIVE DOWNLOADING -------------------------------------------------
####


### IMPORT OF DATA
# You need a Bacdive account to use the API, see https://api.bacdive.dsmz.de/ to create
# your credentials. 
if(!exists("my_bacdive_username")) { 
  #my_bacdive_username <- readline(prompt="BACDIVE_USERNAME:") 
  my_bacdive_username <- user_input("BACDIVE_USERNAME:")
}
if(!exists("my_bacdive_password")) {
  #my_bacdive_password <- readline(prompt="BACDIVE_PASSWORD:") 
  my_bacdive_password <- user_input("BACDIVE_PASSWORD:")
}

tryCatch({
  Sys.setenv("BACDIVE_USERNAME"=my_bacdive_username, "BACDIVE_PASSWORD"=my_bacdive_password)
  bacdive <- open_bacdive(username=my_bacdive_username, password=my_bacdive_password)}, 
  error = function(e) {
    message("Error loading BacDive environment. Did you misspelled your credentials ?
            You need BacDive credentials to use the API, see https://api.bacdive.dsmz.de/")
  })


### Bacdive IDs
# The file can be downloaded and saved manually by using the URL provided and be charged in R via read.csv.
# Last updated file also supplied in csv format in the "INPUTS" folder : "advsearch_bacdive_2026-01-28.csv" in
# case of error with the URL method.
tryCatch({
  # Attempt to download the file
  download.file(url="https://bacdive.dsmz.de/advsearch/csv",
                destfile=paste0("INPUTS/advsearch_bacdive_", format(Sys.time(), "%Y-%m-%d"), ".csv"),
                method="curl",
                quiet=T)
  IDs <- read.csv(paste0("INPUTS/advsearch_bacdive_", format(Sys.time(), "%Y-%m-%d"), ".csv"), 
                  header=F, sep=",", check.names=F) },
  error = function(e) {
    # If error: print an error message
    message("Error downloading the file: use of INPUTS/advsearch_bacdive_2026-01-28.csv file.
            You can download an updated version manually from the advanced search tab on the 
            bacdive website if the error persists: https://bacdive.dsmz.de/advsearch") })

if("IDs" %not_in% ls() ) {   
  IDs <- read.csv("INPUTS/advsearch_bacdive_2026-01-28.csv", header=F, sep=",", check.names=F) } 

IDs <- IDs %>% 
  slice(str_which(V1, "ID")[1]:nrow(IDs)) %>% 
  set_names(.[.$V1 == "ID",]) %>% 
  slice(-1) %>% 
  rename("bacdive_id"="ID")
list_IDs <- IDs$bacdive_id

### Do you want to test the architecture of a fetch output for a sample of 100 ids ?
list_test_ids <- IDs %>% slice(sample(x=1:nrow(IDs),size=100)) %>% select(bacdive_id) %>% as.vector()
architecture_test <- fetch(object=bacdive, ids=list_test_ids)
test_bacdive <- rrapply(architecture_test$results, how="melt")


### BACDIVE DOWNLOAD
# LOOP using the fetch functions from BacDive package in order to collect all information about all IDs
# listed on BacDive.

# For all strains, 100 by 100
df_fetch <- NULL

seq_ids <- seq(from=1, to=length(list_IDs), by=100) # Warnings for the 54 last IDs
seq_ids_extra <- append(x=seq_ids[2:length(seq_ids)], values=length(list_IDs), after=length(seq_ids)) # If the last groups of strains are below 100

progressionBar <- progress_bar$new(format = "(:spin) [:bar] :percent [Elapsed time: :elapsedfull || Estimated time remaining: :eta]",
                                   total = length(seq_ids),
                                   complete = "=",   # Completion bar character
                                   incomplete = "-", # Incomplete bar character
                                   current = ">",    # Current bar character
                                   clear = T,        # If TRUE, clears the bar when finish
                                   width = 120)      # Width of the progress bar

# LOOP
message("Script #1: Downloading BacDive data")
for(i in 1:length(seq_ids)) {   
  
  progressionBar$tick()
  id <- list_IDs[seq_ids[i] : (seq_ids_extra[i]-1)]
  
  selected_strains <- fetch(object=bacdive, ids=id)
  query <- as.data.frame(rrapply(selected_strains$results, how="melt"))
  
  if(any(!is.na(query$value))) {
    #--------------------------------------------------------------------------- General
    bacdive_id <- 
      ncbi_tax_id <- 
      ncbi_associated_level <- 
      bacdive_doi <- 
      strain_history_ref <- NULL
    
    tryCatch(bacdive_id <- subset(query, L2 == "General") %>%
               filter_all(any_vars(grepl("^BacDive-ID$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(ncbi_tax_id <- subset(query, L2 == "General") %>%
               filter_all(any_vars(grepl("^NCBI tax id$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(ncbi_associated_level <- subset(query, L2 == "General") %>%
               filter_all(any_vars(grepl("^Matching leve$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(bacdive_doi <- subset(query, L2 == "General") %>%
               filter_all(any_vars(grepl("^doi$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(strain_history_ref <-  query %>% 
               filter(L2 == "General" & L3 == "strain history") %>% 
               filter_all(any_vars(grepl("^@ref$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    #--------------------------------------------------------------------------- Name and taxonomic classification
    domain <- 
      phylum <- 
      class <- 
      order <- 
      family <- 
      genus <- 
      species <- 
      full_scientific_name <- 
      NULL
    
    tryCatch(domain <- query %>% 
               filter(L2 == "Name and taxonomic classification") %>% 
               filter_all(any_vars(grepl("^domain$", .))) %>% 
               group_by(L1) %>% 
               mutate(n_method=n()) %>%
               ungroup() %>% 
               filter(case_when(
                 n_method == 1  ~ TRUE,
                 n_method > 1 & L3=="LPSN" ~ TRUE,
                 TRUE ~ FALSE)) %>% 
               select(-n_method) %>%  
               mutate_all(as.character), error=function(e){})
    
    tryCatch(phylum <-  query %>% 
               filter(L2 == "Name and taxonomic classification") %>% 
               filter_all(any_vars(grepl("^phylum$", .))) %>% 
               group_by(L1) %>% 
               mutate(n_method=n()) %>%
               ungroup() %>% 
               filter(case_when(
                 n_method == 1  ~ TRUE,
                 n_method > 1 & L3=="LPSN" ~ TRUE,
                 TRUE ~ FALSE)) %>% 
               select(-n_method) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(class <-  query %>% 
               filter(L2 == "Name and taxonomic classification") %>% 
               filter_all(any_vars(grepl("^class$", .))) %>% 
               group_by(L1) %>% 
               mutate(n_method=n()) %>%
               ungroup() %>% 
               filter(case_when(
                 n_method == 1  ~ TRUE,
                 n_method > 1 & L3=="LPSN" ~ TRUE,
                 TRUE ~ FALSE)) %>% 
               select(-n_method) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(order <-  query %>% 
               filter(L2 == "Name and taxonomic classification") %>% 
               filter_all(any_vars(grepl("^order$", .))) %>% 
               group_by(L1) %>% 
               mutate(n_method=n()) %>%
               ungroup() %>% 
               filter(case_when(
                 n_method == 1  ~ TRUE,
                 n_method > 1 & L3=="LPSN" ~ TRUE,
                 TRUE ~ FALSE)) %>% 
               select(-n_method) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(family <-  query %>% 
               filter(L2 == "Name and taxonomic classification") %>% 
               filter_all(any_vars(grepl("^family$", .))) %>% 
               group_by(L1) %>% 
               mutate(n_method=n()) %>%
               ungroup() %>% 
               filter(case_when(
                 n_method == 1  ~ TRUE,
                 n_method > 1 & L3=="LPSN" ~ TRUE,
                 TRUE ~ FALSE)) %>% 
               select(-n_method) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(genus <-  query %>% 
               filter(L2 == "Name and taxonomic classification") %>% 
               filter_all(any_vars(grepl("^genus$", .))) %>% 
               group_by(L1) %>% 
               mutate(n_method=n()) %>%
               ungroup() %>% 
               filter(case_when(
                 n_method == 1  ~ TRUE,
                 n_method > 1 & L3=="LPSN" ~ TRUE,
                 TRUE ~ FALSE)) %>% 
               select(-n_method) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(species <-  query %>% 
               filter(L2 == "Name and taxonomic classification") %>% 
               filter_all(any_vars(grepl("^species$", .))) %>% 
               group_by(L1) %>% 
               mutate(n_method=n()) %>%
               ungroup() %>% 
               filter(case_when(
                 n_method == 1  ~ TRUE,
                 n_method > 1 & L3=="LPSN" ~ TRUE,
                 TRUE ~ FALSE)) %>% 
               select(-n_method) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(full_scientific_name <- query %>% 
               filter(L2 == "Name and taxonomic classification") %>% 
               filter_all(any_vars(grepl("^full scientific name$", .))) %>% 
               group_by(L1) %>% 
               mutate(n_method=n()) %>%
               ungroup() %>% 
               filter(case_when(
                 n_method == 1  ~ TRUE,
                 n_method > 1 & L3=="LPSN" ~ TRUE,
                 TRUE ~ FALSE)) %>% 
               select(-n_method) %>% 
               mutate_all(as.character), error=function(e){})
    
    #--------------------------------------------------------------------------- Morphology
    gram <- 
      length <- 
      width <- 
      shape <- 
      motility <- 
      forms_multicellular_complex <- 
      complex_name <- 
      complex_color <- 
      colony_size <- 
      colony_color <- 
      pigmentation_production <- 
      pigmentation_name <- 
      flagellum_arrangement <- 
      NULL
    
    tryCatch(gram <-  query %>% 
               filter(L2 == "Morphology" & L3 == "cell morphology") %>% 
               filter_all(any_vars(grepl("^gram stain$", .))) %>%  
               mutate_all(as.character), error=function(e){})
    
    tryCatch(length <- query %>% 
               filter(L2 == "Morphology"  & L3 == "cell morphology") %>% 
               filter_all(any_vars(grepl("^cell length$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(width <- query %>% 
               filter(L2 == "Morphology"  & L3 == "cell morphology") %>% 
               filter_all(any_vars(grepl("^cell width$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(shape <- query %>% 
               filter(L2 == "Morphology"  & L3 == "cell morphology") %>% 
               filter_all(any_vars(grepl("^cell shape$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(motility <- query %>%
               filter(L2 == "Morphology"  & L3 == "cell morphology") %>% 
               filter_all(any_vars(grepl("^motility$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(forms_multicellular_complex <- query %>% 
               filter(L2 == "Morphology"  & L3 == "multicellular morphology") %>% 
               filter_all(any_vars(grepl("^forms multicellular complex$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(complex_name <- query %>% 
               filter(L2 == "Morphology"  & L3 == "multicellular morphology") %>% 
               filter_all(any_vars(grepl("^complex name$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(complex_color <- query %>% 
               filter(L2 == "Morphology"  & L3 == "multicellular morphology") %>% 
               filter_all(any_vars(grepl("^complex color$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(colony_size <- query %>% 
               filter(L2 == "Morphology"  & L3 == "colony morphology") %>% 
               filter_all(any_vars(grepl("^colony size$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(colony_color <- query %>% 
               filter(L2 == "Morphology"  & L3 == "colony morphology") %>% 
               filter_all(any_vars(grepl("^colony color$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(pigmentation_production <- query %>% 
               filter(L2 == "Morphology"  & L3 == "pigmentation") %>% 
               filter_all(any_vars(grepl("^production$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(pigmentation_name <- query %>% 
               filter(L2 == "Morphology"  & L3 == "pigmentation") %>% 
               filter_all(any_vars(grepl("^name$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(flagellum_arrangement <- query %>% 
               filter(L2 == "Morphology"  & L3 == "cell morphology") %>% 
               filter_all(any_vars(grepl("^flagellum arrangement$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    #--------------------------------------------------------------------------- Culture and growth conditions
    temperature <- 
      temperature_range <- 
      temperature_type <- 
      pH <- 
      pH_range <- 
      pH_type <- NULL
    
    tryCatch(temperature <- query %>% 
               filter(L2 == "Culture and growth conditions"  & L3 == "culture temp") %>% 
               filter_all(any_vars(grepl("^temperature$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    if(is.null(temperature)){temperature <- NA}
    
    tryCatch(temperature_range <- query %>% 
               filter(L2 == "Culture and growth conditions" & L3 == "culture temp") %>%
               filter_all(any_vars(grepl("^range$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    if(is.null(temperature_range)){temperature_range <- NA}
    
    tryCatch(temperature_type <- query %>% 
               filter(L2 == "Culture and growth conditions" & L3 == "culture temp") %>%
               filter_all(any_vars(grepl("^type$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    if(is.null(temperature_type)){temperature_type <- NA}
    
    tryCatch(pH <- query %>% 
               filter(L2 == "Culture and growth conditions" & L3 == "culture pH") %>%
               filter_all(any_vars(grepl("^pH$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    if(is.null(pH)){pH <- NA}
    
    tryCatch(pH_range <- query %>% 
               filter(L2 == "Culture and growth conditions" & L3 == "culture pH") %>%
               filter_all(any_vars(grepl("^PH range$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    if(is.null(pH_range)){pH_range <- NA}
    
    tryCatch(pH_type <- query %>% 
               filter(L2 == "Culture and growth conditions" & L3 == "culture pH") %>%
               filter_all(any_vars(grepl("^type$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    if(is.null(pH_type)){pH_type <- NA}
    
    #--------------------------------------------------------------------------- Physiology and metabolism
    salt_type <- 
      halophily <- 
      halophily_type <- 
      halophily_concentration <- 
      halophily_growth <- 
      spore <- 
      spore_type <- 
      oxygen_tolerance <- 
      compound_production <- 
      metabolite <- 
      is_metabolite_utilization <- 
      metabolite_utilization_kind <- 
      metabolite_production <- 
      is_metabolite_production <- 
      enzymes <- enzymes_activity <- 
      enzymes_ec <- 
      fatty_acid <- 
      fatty_acid_percentage <- 
      fatty_acid_ecl <- 
      fatty_acid_analysis <- 
      fatty_acid_method <- 
      antibiotic_metabolite <- 
      is_metabolite_antibiotic <- 
      is_antibiotic_sensitive <- 
      is_antibiotic_resistant <- 
      antibiotic_sensitivity_conc <- 
      nutrition_type <- 
      NULL
    
    tryCatch(salt_type <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 ==	"halophily") %>%
               filter_all(any_vars(grepl("^salt$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(halophily <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 ==	"halophily") %>%
               filter_all(any_vars(grepl("^growth$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(halophily_type <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 ==	"halophily") %>%
               filter_all(any_vars(grepl("^tested relation$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(halophily_concentration <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 ==	"halophily") %>%
               filter_all(any_vars(grepl("^concentration$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(halophily_growth <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 ==	"halophily") %>%
               filter_all(any_vars(grepl("^growth$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(spore  <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 ==	"spore formation" & L4 == "spore formation") %>%
               filter_all(any_vars(grepl("^spore formation$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(spore_type  <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "spore formation") %>%
               filter_all(any_vars(grepl("^type of spore$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(oxygen_tolerance <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "oxygen tolerance" & L4 == "oxygen tolerance") %>%
               filter_all(any_vars(grepl("^oxygen tolerance$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(compound_production <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "compound production") %>%
               filter_all(any_vars(grepl("^compound$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(metabolite <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "metabolite utilization") %>%
               filter_all(any_vars(grepl("^metabolite$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(is_metabolite_utilization <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "metabolite utilization") %>%
               filter_all(any_vars(grepl("^utilization activity$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(metabolite_utilization_kind <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "metabolite utilization") %>%
               filter_all(any_vars(grepl("^kind of utilization tested$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(metabolite_production <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "metabolite production") %>%
               filter_all(any_vars(grepl("^metabolite$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(is_metabolite_production <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "metabolite production") %>%
               filter_all(any_vars(grepl("^production$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(enzymes <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "enzymes") %>%
               filter_all(any_vars(grepl("^value$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(enzymes_activity <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "enzymes") %>%
               filter_all(any_vars(grepl("^activity$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(enzymes_ec <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "enzymes") %>%
               filter_all(any_vars(grepl("^ec$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(fatty_acid <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "fatty acid profile" & L5 =="fatty acid" | L6 =="fatty acid") %>%
               filter_all(any_vars(grepl("^fatty acid$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(fatty_acid_percentage <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "fatty acid profile") %>%
               filter_all(any_vars(grepl("^percentage$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(fatty_acid_ecl <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "fatty acid profile") %>%
               filter_all(any_vars(grepl("^ECL$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(fatty_acid_analysis <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "fatty acid profile") %>%
               filter_all(any_vars(grepl("^type of FA analysis$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(fatty_acid_method <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "fatty acid profile") %>%
               filter_all(any_vars(grepl("^method/protocol$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(antibiotic_metabolite <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "antibiotic resistance") %>%
               filter_all(any_vars(grepl("^metabolite$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(is_metabolite_antibiotic <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "antibiotic resistance") %>%
               filter_all(any_vars(grepl("^is antibiotic$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(is_antibiotic_sensitive <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "antibiotic resistance") %>%
               filter_all(any_vars(grepl("^is sensitive$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(is_antibiotic_resistant <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "antibiotic resistance") %>%
               filter_all(any_vars(grepl("^is resistant$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(antibiotic_sensitivity_conc <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "antibiotic resistance") %>%
               filter_all(any_vars(grepl("^sensitivity conc.$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(nutrition_type <- query %>% 
               filter(L2 == "Physiology and metabolism" & L3 == "nutrition type") %>%
               filter_all(any_vars(grepl("^type$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    #--------------------------------------------------------------------------- Isolation, sampling and environmental information
    isolation_sources_tag_1 <- 
      isolation_sources_tag_2 <- 
      isolation_sources_tag_3 <- 
      sampling_date <- 
      sample_type <- 
      geographic_location <- 
      country <- 
      rdna16s_sequence <- 
      rdna16s_sequence_identity <- 
      total_samples <- 
      soil_counts <- 
      aquatic_counts <- 
      animal_counts <- 
      plant_counts <- 
      NULL
    
    tryCatch(isolation_sources_tag_1 <- query %>% 
               filter(L2 == "Isolation, sampling and environmental information" & L3 == "isolation source categories") %>%
               filter_all(any_vars(grepl("^Cat1$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(isolation_sources_tag_2 <- query %>% 
               filter(L2 == "Isolation, sampling and environmental information" & L3 == "isolation source categories") %>%
               filter_all(any_vars(grepl("^Cat2$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(isolation_sources_tag_3 <- query %>% 
               filter(L2 == "Isolation, sampling and environmental information" & L3 == "isolation source categories") %>%
               filter_all(any_vars(grepl("^Cat3$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(sample_type <-query %>% 
               filter(L2 == "Isolation, sampling and environmental information" & L3 == "isolation") %>%
               filter_all(any_vars(grepl("^sample type$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(sampling_date <- query %>% 
               filter(L2 == "Isolation, sampling and environmental information" & L3 == "isolation") %>%
               filter_all(any_vars(grepl("^sampling date$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(sampleType <- query %>% 
               filter(L2 == "Isolation, sampling and environmental information" & L3 == "isolation") %>%
               filter_all(any_vars(grepl("^sample type$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(geographic_location <- query %>% 
               filter(L2 == "Isolation, sampling and environmental information" & L3 == "isolation") %>%
               filter_all(any_vars(grepl("^geographic location$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(country <- query %>% 
               filter(L2 == "Isolation, sampling and environmental information" & L3 == "isolation") %>%
               filter_all(any_vars(grepl("^country$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(rdna16s_sequence <- query %>% 
               filter(L2 == "Isolation, sampling and environmental information" & L3 == "taxonmaps") %>%
               filter_all(any_vars(grepl("^16S sequence$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(rdna16s_sequence_identity <- query %>% 
               filter(L2 == "Isolation, sampling and environmental information" & L3 == "taxonmaps") %>%
               filter_all(any_vars(grepl("^Sequence Identity$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(total_samples <- query %>% 
               filter(L2 == "Isolation, sampling and environmental information" & L3 == "taxonmaps") %>%
               filter_all(any_vars(grepl("^Total samples$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(soil_counts <- query %>% 
               filter(L2 == "Isolation, sampling and environmental information" & L3 == "taxonmaps") %>%
               filter_all(any_vars(grepl("^soil counts$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(aquatic_counts <- query %>% 
               filter(L2 == "Isolation, sampling and environmental information" & L3 == "taxonmaps") %>%
               filter_all(any_vars(grepl("^aquatic counts$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(animal_counts <- query %>% 
               filter(L2 == "Isolation, sampling and environmental information" & L3 == "taxonmaps") %>%
               filter_all(any_vars(grepl("^animal counts$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(plant_counts <- query %>% 
               filter(L2 == "Isolation, sampling and environmental information" & L3 == "taxonmaps") %>%
               filter_all(any_vars(grepl("^plant counts$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    #--------------------------------------------------------------------------- Interaction and safety
    pathogenicity_human <- 
      pathogenicity_animal <- 
      pathogenicity_plant <- 
      biosafety_level <- 
      NULL
    
    tryCatch(pathogenicity_human <- query %>% 
               filter(L2 == "Interaction and safety" & L3 == "risk assessment") %>%
               filter_all(any_vars(grepl("^pathogenicity human$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(pathogenicity_animal <- query %>% 
               filter(L2 == "Interaction and safety" & L3 == "risk assessment") %>%
               filter_all(any_vars(grepl("^pathogenicity animal$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(pathogenicity_plant <- query %>% 
               filter(L2 == "Interaction and safety" & L3 == "risk assessment") %>%
               filter_all(any_vars(grepl("^pathogenicity plant$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(biosafety_level <- query %>% 
               filter(L2 == "Interaction and safety" & L3 == "risk assessment") %>%
               filter_all(any_vars(grepl("^biosafety level$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(biosafety_level_comment <- query %>% 
               filter(L2 == "Interaction and safety" & L3 == "risk assessment") %>%
               filter_all(any_vars(grepl("^biosafety level comment$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    #--------------------------------------------------------------------------- Sequence information
    gc_content <- 
      gc_content_method <- 
      rdna16s_sequence_description <- 
      rdna16s_sequence_accession <- 
      genome_sequence_database <- 
      rdna16s_sequence_length <- 
      rdna16s_sequence_database <- 
      rdna16s_sequence_ncbi_id <- 
      genome_sequence_description <- 
      genome_sequence_accession <- 
      genome_sequence_ncbi_id <- 
      genome_assembly_level <- 
      NULL
    
    tryCatch(gc_content <- query %>% 
               filter(L2 == "Sequence information" & L3 == "GC content") %>%
               filter_all(any_vars(grepl("^GC-content$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(gc_content_method <- query %>% 
               filter(L2 == "Sequence information" & L3 == "GC content") %>%
               filter_all(any_vars(grepl("^method$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(rdna16s_sequence_description <- query %>% 
               filter(L2 == "Sequence information" & L3 == "16S sequences") %>%
               filter_all(any_vars(grepl("^description$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(rdna16s_sequence_accession <- query %>% 
               filter(L2 == "Sequence information" & L3 == "16S sequences") %>%
               filter_all(any_vars(grepl("^accession$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(rdna16s_sequence_length <- query %>% 
               filter(L2 == "Sequence information" & L3 == "16S sequences") %>%
               filter_all(any_vars(grepl("^length$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(rdna16s_sequence_database <- query %>% 
               filter(L2 == "Sequence information" & L3 == "16S sequences") %>%
               filter_all(any_vars(grepl("^database$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(rdna16s_sequence_ncbi_id <- query %>% 
               filter(L2 == "Sequence information" & L3 == "16S sequences") %>%
               filter_all(any_vars(grepl("^NCBI tax ID$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(genome_sequence_description <- query %>% 
               filter(L2 == "Sequence information" & L3 == "Genome sequences") %>%
               filter_all(any_vars(grepl("^description$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(genome_sequence_accession <- query %>% 
               filter(L2 == "Sequence information" & L3 == "Genome sequences") %>%
               filter_all(any_vars(grepl("^accession$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(genome_sequence_ncbi_id <- query %>% 
               filter(L2 == "Sequence information" & L3 == "Genome sequences") %>%
               filter_all(any_vars(grepl("^NCBI tax ID$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    tryCatch(genome_assembly_level <- query %>% 
               filter(L2 == "Sequence information" & L3 == "Genome sequences") %>%
               filter_all(any_vars(grepl("^assembly level$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    #--------------------------------------------------------------------------- Reference
    reference_doi <- NULL
    
    tryCatch(reference_doi <- subset(query, L2 == "Reference") %>%
               filter_all(any_vars(grepl("^doi/url$", .))) %>% 
               mutate_all(as.character), error=function(e){})
    
    #--------------------------------------------------------------------------- COMPILATION
    df_fetch <- df_fetch %>% 
      bind_rows(
        # General
        bacdive_id, 
        ncbi_tax_id, 
        ncbi_associated_level, 
        bacdive_doi, 
        strain_history_ref, 
        # Name and taxonomic classification
        domain, 
        phylum, 
        class, 
        order, 
        family, 
        genus, 
        species, 
        full_scientific_name, 
        # Morphology
        gram, 
        length, 
        width, 
        shape, 
        motility, 
        forms_multicellular_complex, 
        complex_name, complex_color,
        colony_size, colony_color, 
        pigmentation_production, 
        pigmentation_name, 
        flagellum_arrangement,
        # Culture and growth conditions
        temperature, 
        temperature_range, 
        temperature_type, 
        pH, 
        pH_range, 
        pH_type,
        # Physiology and metabolism
        salt_type, 
        halophily, 
        halophily_type, 
        halophily_concentration, 
        halophily_growth, 
        spore, 
        spore_type, 
        oxygen_tolerance, 
        compound_production, 
        metabolite, 
        is_metabolite_utilization, 
        metabolite_utilization_kind, 
        metabolite_production, 
        is_metabolite_production, 
        enzymes, 
        enzymes_activity, 
        enzymes_ec, 
        fatty_acid, 
        fatty_acid_percentage, 
        fatty_acid_ecl, 
        fatty_acid_analysis, 
        fatty_acid_method, 
        antibiotic_metabolite, 
        is_metabolite_antibiotic, 
        is_antibiotic_sensitive, 
        is_antibiotic_resistant, 
        antibiotic_sensitivity_conc, 
        nutrition_type,
        # Isolation, sampling and environmental information
        isolation_sources_tag_1, 
        isolation_sources_tag_2, 
        isolation_sources_tag_3, 
        sampling_date, 
        sample_type, 
        geographic_location, 
        country, 
        rdna16s_sequence, 
        rdna16s_sequence_identity, 
        total_samples, 
        soil_counts, 
        aquatic_counts, 
        animal_counts, 
        plant_counts,
        # Safety information
        pathogenicity_human, 
        pathogenicity_animal, 
        pathogenicity_plant, 
        biosafety_level,
        # Sequence information
        gc_content, 
        gc_content_method, 
        rdna16s_sequence_description, 
        rdna16s_sequence_accession, 
        genome_sequence_database, 
        rdna16s_sequence_length, 
        rdna16s_sequence_database, 
        rdna16s_sequence_ncbi_id, 
        genome_sequence_description, 
        genome_sequence_accession, 
        genome_sequence_ncbi_id, 
        genome_assembly_level,
        # Reference
        reference_doi
      )
    
  }
  
  rm(list=ls()[ls() %not_in% c(lsf.str(), 
                               "bacdive", 
                               "IDs",
                               "progressionBar", 
                               "df_fetch", 
                               "my_bacdive_username",
                               "my_bacdive_password", 
                               "list_IDs", 
                               "seq_ids", 
                               "seq_ids_extra",
                               "start_time",
                               "%not_in%",
                               "lib.localisation")])
  
} 


### Save
write.csv2(df_fetch,"INPUTS/BACDIVE_DATA_UNFORMATTED.csv", row.names=F)


####
# 2/3 # FORMATTING EACH TRAIT FROM BACDIVE DATA --------------------------------
####


### For numerical traits, presence of warnings () :
# Example : Expected 2 pieces. Missing pieces filled with `NA` in 2495 rows [4, 8, ...]. This is normal due to the automatic conversion of strings 
# to NA when no data is present.
# Use "options(warm=0)" in order to hide warnings() if desired.
message("Script #1: Formatting BacDive data")


### Import of the database
BACDIVE <- read.csv2("INPUTS/BACDIVE_DATA_UNFORMATTED.csv",                                     
                     na=c("NaN","NA",""," "), 
                     stringsAsFactors=F, 
                     check.names=F) %>% 
  rename("bacdive_id"="L1") %>%
  mutate(bacdive_id=as.character(bacdive_id)) %>% 
  distinct()


### 1 `General` and `16S sequences`
# bacdive tax id, NCBI tax id, taxonomic matching level and sequence accession number
message("01/25: cell ids")
identification_df <- BACDIVE %>% 
  filter(L2=="General"|L2=="Sequence information") %>% 
  filter(L3=="NCBI tax id"|L3=="16S sequences"|L3=="Genome sequences"|L3=="doi") %>% 
  mutate(L5=if_else(str_detect(L4, "^[0-9]+$"), 
                    true=L5, 
                    false=L4),
         L4=if_else(str_detect(L4, "^[0-9]+$"), 
                    true=L4,
                    false="1"),
         L5=if_else(L3=="16S sequences" & L5=="accession", 
                    true="rdna16s_accession", 
                    false=L5)) %>% 
  filter(is.na(L5)|L5=="NCBI tax id"|L5=="Matching level"|L5=="rdna16s_accession"|L5=="genome_accession") %>% 
  mutate(L5=if_else(L2=="General" & L3=="doi",
                    true=L3,
                    false=L5),
         L5=if_else(is.na(L5), 
                    true=L4,
                    false=L5)) %>% 
  select(bacdive_id, L4, L5, value) %>% 
  pivot_wider(names_from=L5, values_from=value) %>%  
  group_by(bacdive_id) %>% 
  summarise(across(everything(), \(x) paste(na.omit(x), collapse="|"))) %>% 
  select(-L4) %>% 
  rename("bacdive_doi"="doi",
         "ncbi_tax_id"="NCBI tax id", 
         "ncbi_associated_level"="Matching level") %>% 
  ungroup() %>% 
  distinct()


### 2 `Taxonomy`  
# domain, phylum, class, order, family, genus, species, full_scientific_name
message("02/25: cell taxonomy")
taxonomy_df  <- BACDIVE %>% 
  filter(L2=="Name and taxonomic classification") %>% 
  filter(L3=="domain"|L3=="phylum"|L3=="class"|L3=="order"|L3=="family"|L3=="genus"|L3=="species"|L3=="full scientific name"|
           L4=="domain"|L4=="phylum"|L4=="class"|L4=="order"|L4=="family"|L4=="genus"|L4=="species"|L4=="full scientific name") %>% 
  mutate(L4=if_else(L3 %in% c("domain",
                              "phylum",
                              "class",
                              "order",
                              "family",
                              "genus",
                              "species",
                              "full scientific name") & is.na(L4), true=L3, false=L4)) %>% 
  select(bacdive_id, L4, value) %>% 
  mutate(value=if_else(str_detect(value, "assigned"), true="", false=value),
         value=if_else(str_detect(value, "unclassified"), true="", false=value)) %>% 
  pivot_wider(names_from=L4, values_from=value) %>% 
  group_by(bacdive_id) %>% 
  summarise(across(everything(), \(x) paste(unique(na.omit(x)), collapse=";"))) %>% 
  select(bacdive_id, domain, phylum, class, order, family, genus, species, "full scientific name") %>% 
  rename("full_scientific_name"="full scientific name") %>% 
  ungroup() %>% 
  distinct()


### 3 `gram stain`
# No action required: + or - 
# Need to recode "variable", as "negative;positive" to avoid an third modality and to reorder alphabetically 
# in order to unique multiple possibilities as factors.
message("03/25: cell gram staining")
gram_stain_df <- BACDIVE %>% 
  filter(L3=="cell morphology") %>% 
  filter(L4=="gram stain" | L5=="gram stain") %>% 
  rename("gram_stain"="value") %>% 
  mutate(gram_stain=tolower(gram_stain)) %>% 
  group_by(bacdive_id) %>% 
  summarise(across(gram_stain, \(x) paste(na.omit(x), collapse=";"))) %>% 
  rowwise() %>% 
  mutate(gram_stain=if_else(condition=str_detect(gram_stain, "variable"), 
                            true="negative;positive", 
                            false=gram_stain),
         gram_stain=order_alphabetically(gram_stain, ";")) %>% 
  ungroup() %>% 
  distinct()


### 4 `cell length`
# Subdivision into median, min and max when several values. Otherwise, just paste the unique value. 
# The separator used here is ";". Presence of "<" or ">" for certain cells : discard, too vague.
# Multiple units : nm, µm, mm. Need to convert every values in µm (10-6 m).
message("04/25: Cell length data")
cell_length_df <- BACDIVE %>% 
  filter(L3=="cell morphology")  %>% 
  filter(L4=="cell length" | L5=="cell length") %>%
  mutate(value=if_else(str_detect(value, "<[0-9]+.[0-9]+"), 
                       true=NA, 
                       false=value), 
         value=if_else(str_detect(value, "<[0-9]+"), 
                       true=NA, 
                       false=value),
         value=if_else(str_detect(value, ">[0-9]+.[0-9]+"), 
                       true=NA, 
                       false=value),
         value=if_else(str_detect(value, ">[0-9]+"), 
                       true=NA, 
                       false=value),
         value=str_replace(value, pattern=" - ", replacement="-"),
         value=str_replace(value, pattern=" ", replacement="")) %>% 
  # Error IDs [158660, 140601, 132482, 164504] presenting 3 pieces instead of 2
  mutate(value=if_else(str_detect(value, "0.98-1-22 µm"), 
                       true="0.98-22 µm", 
                       false=value),
         value=if_else(str_detect(value, "1.0-1.-3 µm"), 
                       true="1.0-3 µm", 
                       false=value),
         value=if_else(str_detect(value, "1.5-2-5 µm"), 
                       true="1.5-5 µm", 
                       false=value),
         value=if_else(str_detect(value, "1.4-5-8 µm"), 
                       true="1.4-8 µm", 
                       false=value)) %>%
  #
  separate(value, into=c("length_1","length_2"), sep="-", extra="merge", fill="right") %>% 
  separate(length_1, into=c("length_1","unit_1"), sep=" ", extra="merge", fill="right") %>% 
  separate(length_2, into=c("length_2","unit_2"), sep=" ", extra="merge", fill="right") %>% 
  unite("unit", c(unit_1,unit_2), na.rm=T) %>% 
  mutate_all(na_if,"") %>% 
  mutate(unit=if_else(is.na(unit), 
                      true="µm", 
                      false=unit),
         length_1=as.numeric(length_1),
         length_2=as.numeric(length_2),
         length_1=if_else(unit=="nm", 
                          true=length_1*1000, 
                          false=length_1),
         length_1=if_else(unit=="mm", 
                          true=length_1/1000, 
                          false=length_1),
         length_2=if_else(unit=="nm", 
                          true=length_2*1000, 
                          false=length_2),
         length_2=if_else(unit=="mm", 
                          true=length_2/1000, 
                          false=length_2),
         unit=if_else(unit=="nm", 
                      true="µm", 
                      false=unit),
         unit=if_else(unit=="mm", 
                      true="µm", 
                      false=unit),
         cell_length=if_else(!is.na(length_2), 
                             true=as.character(paste0(length_1,"-",length_2)), 
                             false=as.character(length_1))) %>% 
  rowwise() %>% 
  mutate(cell_length_median=if_else(str_detect(cell_length, "-"), 
                                    true=median(as.numeric(flatten_chr(strsplit(cell_length,"-"))), na.rm=T), 
                                    false=as.numeric(cell_length)),
         cell_length_min=if_else(str_detect(cell_length, "-"), 
                                 true=min(as.numeric(flatten_chr(strsplit(cell_length,"-"))), na.rm=T), 
                                 false=NA),
         cell_length_max=if_else(str_detect(cell_length, "-"),
                                 true=max(as.numeric(flatten_chr(strsplit(cell_length,"-"))), na.rm=T), 
                                 false=NA)) %>% 
  group_by(bacdive_id) %>% 
  summarise(across(c(cell_length,cell_length_median,cell_length_min,cell_length_max), \(x) paste(na.omit(x), collapse=";"))) %>% 
  ungroup() %>% 
  mutate_all(na_if,"") %>% 
  rowwise() %>% 
  mutate(cell_length_median=if_else(str_detect(cell_length_median, ";"), 
                                    true=median(as.numeric(flatten_chr(strsplit(cell_length_median,";"))), na.rm=T), 
                                    false=as.numeric(cell_length_median)),
         cell_length_min=if_else(str_detect(cell_length_min, ";"), 
                                 true=min(as.numeric(flatten_chr(strsplit(cell_length_min,";"))), na.rm=T), 
                                 false=as.numeric(cell_length_min)),
         cell_length_max=if_else(str_detect(cell_length_max, ";"),
                                 true=max(as.numeric(flatten_chr(strsplit(cell_length_max,";"))), na.rm=T), 
                                 false=as.numeric(cell_length_max))) %>% 
  ungroup() %>% 
  distinct()


###5 `cell width`
# Subdivision into median, min and max when several values. Otherwise, just paste the unique value. 
# The separator used here is ";". Presence of "<" or ">" for certain cells : discard, too vague.
# Multiple units : nm, µm, mm. Need to convert every values in µm (10-6 m).
message("05/25: cell width")
cell_width_df <- BACDIVE %>% 
  filter(L3=="cell morphology") %>% 
  filter(L4=="cell width" | L5=="cell width") %>%
  mutate(value=if_else(str_detect(value, "<[0-9]+.[0-9]+"), 
                       true=NA, 
                       false=value), 
         value=if_else(str_detect(value, "<[0-9]+"), 
                       true=NA, 
                       false=value),
         value=if_else(str_detect(value, ">[0-9]+.[0-9]+"),
                       true=NA, 
                       false=value),
         value=if_else(str_detect(value, ">[0-9]+"), 
                       true=NA, 
                       false=value),
         value=str_replace(value, pattern=" - ", replacement="-"),
         value=str_replace(value, pattern=" ", replacement="")) %>% 
  # Error ID [1511] presenting 3 pieces instead of 2
  mutate(value=if_else(str_detect(value, "2.0-4-0 µm"), 
                       true="2.0-4 µm", 
                       false=value)) %>%
  #
  separate(value, into=c("width_1","width_2"), sep="-", extra="merge", fill="right") %>% 
  separate(width_1, into=c("width_1","unit_1"), sep=" ", extra="merge", fill="right") %>% 
  separate(width_2, into=c("width_2","unit_2"), sep=" ", extra="merge", fill="right") %>% 
  unite("unit", c(unit_1,unit_2), na.rm=T) %>% 
  mutate_all(na_if,"") %>% 
  mutate(unit=if_else(is.na(unit), 
                      true="µm", 
                      false=unit),
         width_1=as.numeric(width_1),
         width_2=as.numeric(width_2),
         width_1=if_else(unit=="nm", 
                         true=width_1*1000, 
                         false=width_1),
         width_1=if_else(unit=="mm", 
                         true=width_1/1000, 
                         false=width_1),
         width_2=if_else(unit=="nm", 
                         true=width_2*1000, 
                         false=width_2),
         width_2=if_else(unit=="mm", 
                         true=width_2/1000, 
                         false=width_2),
         unit=if_else(unit=="nm", 
                      true="µm", 
                      false=unit),
         unit=if_else(unit=="mm", 
                      true="µm", 
                      false=unit),
         cell_width=if_else(!is.na(width_2), 
                            true=as.character(paste0(width_1,"-",width_2)),
                            false=as.character(width_1))) %>% 
  rowwise() %>% 
  mutate(cell_width_median=if_else(str_detect(cell_width, "-"), 
                                   true=median(as.numeric(flatten_chr(strsplit(cell_width,"-"))), na.rm=T), 
                                   false=as.numeric(cell_width)),
         cell_width_min=if_else(str_detect(cell_width, "-"), 
                                true=min(as.numeric(flatten_chr(strsplit(cell_width,"-"))), na.rm=T), 
                                false=NA),
         cell_width_max=if_else(str_detect(cell_width, "-"),
                                true=max(as.numeric(flatten_chr(strsplit(cell_width,"-"))), na.rm=T), 
                                false=NA)) %>% 
  group_by(bacdive_id) %>% 
  summarise(across(c(cell_width,cell_width_median,cell_width_min,cell_width_max), \(x) paste(na.omit(x), collapse=";"))) %>%
  ungroup() %>% 
  mutate_all(na_if,"") %>% 
  rowwise() %>% 
  mutate(cell_width_median=if_else(str_detect(cell_width_median, ";"), 
                                   true=median(as.numeric(flatten_chr(strsplit(cell_width_median,";")))), 
                                   false=as.numeric(cell_width_median)),
         cell_width_min=if_else(str_detect(cell_width_min, ";"), 
                                true=min(as.numeric(flatten_chr(strsplit(cell_width_min,";")))), 
                                false=as.numeric(cell_width_min)),
         cell_width_max=if_else(str_detect(cell_width_max, ";"),
                                true=max(as.numeric(flatten_chr(strsplit(cell_width_max,";")))), 
                                false=as.numeric(cell_width_max))) %>% 
  ungroup() %>% 
  distinct()


### 6 `cell shape`
# Need to reorder alphabetically in order to unique multiple possibilities as factors.
# cell_shape_table <- as.data.frame(table(flatten_chr(strsplit(cell_shape_df$cell_shape,";"))))
message("06/25: cell shape")
cell_shape_df <- BACDIVE %>% 
  filter(L3=="cell morphology") %>% 
  filter(L4=="cell shape" | L5=="cell shape") %>%
  rename("cell_shape"="value") %>% 
  mutate(cell_shape=tolower(cell_shape))

# Loop to recode shapes into specified categories
for(i in 1:nrow(cell_shape_df)) {
  if (!is.na(cell_shape_df$cell_shape[i])) {
    
    if (grepl(pattern="oval", x=cell_shape_df$cell_shape[i]) | 
        grepl(pattern="ellipsoidal", x=cell_shape_df$cell_shape[i]) ) 
    { cell_shape_df$cell_shape[i] <- "ovoid-shaped" }
    if (grepl(pattern="helical", x=cell_shape_df$cell_shape[i]) ) 
    { cell_shape_df$cell_shape[i] <- "spiral-shaped" }
    if (grepl(pattern="sphere", x=cell_shape_df$cell_shape[i]) ) 
    { cell_shape_df$cell_shape[i] <- "coccus-shaped" }
    if (grepl(pattern="vibrio", x=cell_shape_df$cell_shape[i]) | 
        grepl(pattern="crescent", x=cell_shape_df$cell_shape[i]) ) 
    { cell_shape_df$cell_shape[i] <- "curved-shaped" }
    if (grepl(pattern="flask", x=cell_shape_df$cell_shape[i]) | 
        grepl(pattern="spore", x=cell_shape_df$cell_shape[i]) | 
        grepl(pattern="oval", x=cell_shape_df$cell_shape[i]) | 
        grepl(pattern="ring", x=cell_shape_df$cell_shape[i]) | 
        grepl(pattern="dumbbell", x=cell_shape_df$cell_shape[i]) | 
        grepl(pattern="diplococcus", x=cell_shape_df$cell_shape[i]) | 
        grepl(pattern="star", x=cell_shape_df$cell_shape[i]) ) 
    { cell_shape_df$cell_shape[i] <- "other" }
    
  } else { cell_shape_df$cell_shape[i] <- NA } }

# Formatting
cell_shape_df <- cell_shape_df %>% 
  group_by(bacdive_id) %>% 
  summarise(across(cell_shape, \(x) paste(na.omit(x), collapse=";"))) %>% 
  rowwise() %>% 
  mutate(cell_shape=order_alphabetically(cell_shape, ";")) %>% 
  ungroup() %>% 
  distinct()


### 7 `motility`
# Need to reorder alphabetically in order to unique multiple possibilities as factors.
# yes or no
message("07/25: cell motility")
motility_df <- BACDIVE %>% 
  filter(L3=="cell morphology") %>% 
  filter(L4=="motility" | L5=="motility") %>%
  rename("motility"="value") %>% 
  mutate(motility=tolower(motility)) %>% 
  group_by(bacdive_id) %>% 
  summarise(across(motility, \(x) paste(na.omit(x), collapse=";"))) %>% 
  rowwise() %>% 
  mutate(motility=order_alphabetically(motility, ";")) %>% 
  ungroup() %>% 
  distinct()


### 8 `forms multicellular complex`
# Need to reorder alphabetically in order to unique multiple possibilities as factors.
# yes or no
message("08/25: multicellular complex forming ability")
forms_multicellular_complex_df <- BACDIVE %>% 
  filter(L3=="multicellular morphology") %>%  
  filter(L4=="forms multicellular complex" | L5=="forms multicellular complex") %>%
  rename("forms_multicellular_complex"="value") %>% 
  mutate(forms_multicellular_complex=tolower(forms_multicellular_complex)) %>% 
  group_by(bacdive_id) %>% 
  summarise(across(forms_multicellular_complex, \(x) paste(na.omit(x), collapse=";"))) %>% 
  rowwise() %>% 
  mutate(forms_multicellular_complex=order_alphabetically(forms_multicellular_complex, ";")) %>% 
  ungroup() %>% 
  distinct()


### 9 `Colony size` (10-6 m)
# Subdivision into median, min and max when several values. Otherwise, just paste the unique value. 
# The separator used here is ";". Presence of "<" or ">" for certain cells : discard, too vague.
# Multiple units : nm, µm, mm. Need to convert every values in µm (10-6 m).
message("09/25: colony size")
colony_size_df <- BACDIVE %>% 
  filter(L3=="colony morphology") %>% 
  filter(L4=="colony size" | L5=="colony size") %>%
  mutate(value=if_else(str_detect(value, "<[0-9]+.[0-9]+"), 
                       true=NA, 
                       false=value), 
         value=if_else(str_detect(value, "<[0-9]+"), 
                       true=NA, 
                       false=value),
         value=if_else(str_detect(value, ">[0-9]+.[0-9]+"), 
                       true=NA, 
                       false=value),
         value=if_else(str_detect(value, ">[0-9]+"), 
                       true=NA, 
                       false=value),
         value=str_replace(value, pattern=" - ", replacement="-"),
         value=str_replace(value, pattern=" ", replacement="")) %>% 
  separate(value, into=c("size_1","size_2"), sep="-", extra="merge", fill="right") %>% 
  separate(size_1, into=c("size_1","unit_1"), sep=" ", extra="merge", fill="right") %>% 
  separate(size_2, into=c("size_2","unit_2"), sep=" ", extra="merge", fill="right") %>% 
  unite("unit", c(unit_1,unit_2), na.rm=T) %>% 
  mutate_all(na_if,"") %>% 
  mutate(unit=if_else(is.na(unit), 
                      true="µm", 
                      false=unit),
         size_1=as.numeric(size_1),
         size_2=as.numeric(size_2),
         size_1=if_else(unit=="nm", 
                        true=size_1*1000, 
                        false=size_1),
         size_1=if_else(unit=="mm", 
                        true=size_1/1000, 
                        false=size_1),
         size_2=if_else(unit=="nm", 
                        true=size_2*1000, 
                        false=size_2),
         size_2=if_else(unit=="mm", 
                        true=size_2/1000, 
                        false=size_2),
         unit=if_else(unit=="nm", 
                      true="µm", 
                      false=unit),
         unit=if_else(unit=="mm", 
                      true="µm", 
                      false=unit),
         colony_size=if_else(!is.na(size_2), 
                             true=as.character(paste0(size_1,"-",size_2)), 
                             false=as.character(size_1))) %>% 
  rowwise() %>% 
  mutate(colony_size_median=if_else(str_detect(colony_size, "-"), 
                                    true=median(as.numeric(flatten_chr(strsplit(colony_size,"-"))), na.rm=T), 
                                    false=as.numeric(colony_size)),
         colony_size_min=if_else(str_detect(colony_size, "-"), 
                                 true=min(as.numeric(flatten_chr(strsplit(colony_size,"-"))), na.rm=T), 
                                 false=NA),
         colony_size_max=if_else(str_detect(colony_size, "-"),
                                 true=max(as.numeric(flatten_chr(strsplit(colony_size,"-"))), na.rm=T), 
                                 false=NA)) %>% 
  group_by(bacdive_id) %>% 
  summarise(across(c(colony_size,colony_size_median,colony_size_min,colony_size_max), \(x) paste(na.omit(x), collapse=";"))) %>%
  ungroup() %>% 
  mutate_all(na_if,"") %>% 
  rowwise() %>% 
  mutate(colony_size_median=if_else(str_detect(colony_size_median, ";"), 
                                    true=median(as.numeric(flatten_chr(strsplit(colony_size_median,";"))), na.rm=T), 
                                    false=as.numeric(colony_size_median)),
         colony_size_min=if_else(str_detect(colony_size_min, ";"), 
                                 true=min(as.numeric(flatten_chr(strsplit(colony_size_min,";"))), na.rm=T), 
                                 false=as.numeric(colony_size_min)),
         colony_size_max=if_else(str_detect(colony_size_max, ";"),
                                 true=max(as.numeric(flatten_chr(strsplit(colony_size_max,";"))), na.rm=T), 
                                 false=as.numeric(colony_size_max))) %>% 
  ungroup() %>% 
  distinct()


### 10 `colony color`
# Too much colors, need to recode the values.
# colony_color_table <- as.data.frame(table(flatten_chr(strsplit(colony_color_df$colony_color," "))))
message("10/25: colony color")
colony_color_df <- BACDIVE %>% 
  filter(L3=="colony morphology") %>%  filter(L4=="colony color" | L5=="colony color") %>%
  rename("colony_color"="value") %>% 
  mutate(colony_color=tolower(colony_color),
         blue=NA,
         pink=NA,
         cream=NA,
         white=NA,
         red=NA,
         orange=NA,
         yellow=NA,
         green=NA,
         brown=NA,
         grey=NA,
         colorless=NA)

# Loop to recode colors into specified categories
for(i in 1:nrow(colony_color_df)) {
  if (!is.na(colony_color_df$colony_color[i])) {
    
    if (grepl(pattern="blue", x=colony_color_df$colony_color[i]) |
        grepl(pattern="saphire", x=colony_color_df$colony_color[i]) |
        grepl(pattern="blush", x=colony_color_df$colony_color[i]) |
        grepl(pattern="bluish", x=colony_color_df$colony_color[i]) ) 
    { colony_color_df$blue[i] <- "blue" }
    if (grepl(pattern="pink", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="pinkish", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="violet", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="purple", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="magenta", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="rosy", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="rose", x=colony_color_df$colony_color[i]) ) 
    { colony_color_df$pink[i] <- "pink" }
    if (grepl(pattern="cream", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="creme", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="ivory", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="whitish", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="pasty", x=colony_color_df$colony_color[i]) ) 
    { colony_color_df$cream[i] <- "cream" } 
    if (grepl(pattern="white", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="milk", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="pale", x=colony_color_df$colony_color[i]) ) 
    { colony_color_df$white[i] <- "white" } 
    if (grepl(pattern="red", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="reddhish", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="raspberry", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="strawberry", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="cherry", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="brick", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="claret", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="amaranth", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="tomato", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="ruby", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="wine", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="vermillion", x=colony_color_df$colony_color[i]) ) 
    { colony_color_df$red[i] <- "red" } 
    if (grepl(pattern="orange", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="salmon", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="coral", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="carrot", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="melon", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="amber", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="peach", x=colony_color_df$colony_color[i]) |
        grepl(pattern="tangerine", x=colony_color_df$colony_color[i]) |
        grepl(pattern="apricot", x=colony_color_df$colony_color[i]) ) 
    { colony_color_df$orange[i] <- "orange" } 
    if (grepl(pattern="yellow", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="yellowish", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="sulfur", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="lemon", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="mustard", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="canary", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="sun", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="sand", x=colony_color_df$colony_color[i]) |         
        grepl(pattern="cadmium", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="curry", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="saffron", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="safron", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="saffran", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="safran", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="honey", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="gold", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="straw", x=colony_color_df$colony_color[i]) ) 
    { colony_color_df$yellow[i] <- "yellow" } 
    if (grepl(pattern="green", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="greenish", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="leaf", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="olive", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="moss", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="khaki", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="drab", x=colony_color_df$colony_color[i]) ) 
    { colony_color_df$green[i] <- "green" } 
    if (grepl(pattern="brown", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="brwon", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="brownish", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="beige", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="iron", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="fawn", x=colony_color_df$colony_color[i]) |
        grepl(pattern="terra", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="chocolate", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="sepia", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="ochre", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="ochar", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="nut", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="clay", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="rust", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="mahogany", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="tan", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="copper", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="tawny", x=colony_color_df$colony_color[i]) ) 
    { colony_color_df$brown[i] <- "brown" } 
    if (grepl(pattern="black", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="grey", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="zinc", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="graphite", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="dusty", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="stone", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="grayish", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="silver", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="basalt", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="mouse", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="chrome", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="metallic", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="pewter", x=colony_color_df$colony_color[i]) ) 
    { colony_color_df$grey[i] <- "grey" } 
    if (grepl(pattern="colorless", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="colourless", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="transparent", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="translucent", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="semi-transparent", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="unpigmented", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="lack color", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="no color", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="none", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="non pigmented", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="without pigment", x=colony_color_df$colony_color[i]) | 
        grepl(pattern="non-pigmented", x=colony_color_df$colony_color[i]) |
        grepl(pattern="mom-pigmented", x=colony_color_df$colony_color[i]) ) 
    { colony_color_df$colorless[i] <- "colorless" } 
    
  } else { colony_color_df$colony_color[i] <- colony_color[i] } }

# Formatting
colony_color_df <- colony_color_df %>% 
  unite("colony_color",blue,pink,cream,white,red,orange,yellow,green,brown,grey,colorless, sep=";", na.rm=T) %>% 
  mutate(colony_color=if_else(colony_color=="", 
                              true=NA, 
                              false=colony_color)) %>% 
  group_by(bacdive_id) %>% 
  summarise(across(colony_color, \(x) paste(na.omit(x), collapse=";"))) %>% 
  rowwise() %>% 
  mutate(colony_color=order_alphabetically(colony_color, ";")) %>% 
  ungroup() %>% 
  distinct()


### 11 `pigmentation`
# Need to reorder alphabetically in order to unique multiple possibilities as factors.
# yes or no
message("11/25: cell pigmentation")
pigmentation_production_df <- BACDIVE %>% 
  filter(L3=="pigmentation") %>% 
  filter(L4=="production" | L5=="production") %>%
  rename("pigmentation_production"="value") %>% 
  mutate(pigmentation_production=tolower(pigmentation_production)) %>% 
  group_by(bacdive_id) %>% 
  summarise(across(pigmentation_production, \(x) paste(na.omit(x), collapse=";"))) %>% 
  rowwise() %>% 
  mutate(pigmentation_production=order_alphabetically(pigmentation_production, ";")) %>% 
  ungroup() %>% 
  distinct()


### 12 `flagellum arrangement`
# Presence of space after the separator when multiple factors. Need to reorder alphabetically in order to 
# unique multiple possibilities as factors.
# flagellum_arrangement_table <- as.data.frame(table(flatten_chr(strsplit(flagellum_arrangement_df$flagellum_arrangement,";"))))
message("12/25: cell flagellum arrangement")
flagellum_arrangement_df <- BACDIVE %>% 
  filter(L3=="cell morphology") %>% 
  filter(L4=="flagellum arrangement" | L5=="flagellum arrangement") %>%
  mutate(value=str_replace(value, pattern=", ", replacement=";"), 
         value=str_replace(value, pattern=",", replacement=";")) %>% 
  rename("flagellum_arrangement"="value") %>% 
  mutate(flagellum_arrangement=tolower(flagellum_arrangement))

# Loop to recode shapes into specified categories
for(i in 1:nrow(flagellum_arrangement_df)) {
  if (!is.na(flagellum_arrangement_df$flagellum_arrangement[i])) {
    
    if (grepl(pattern="monotrichous", x=flagellum_arrangement_df$flagellum_arrangement[i]) | 
        grepl(pattern="lophotrichous", x=flagellum_arrangement_df$flagellum_arrangement[i]) | 
        grepl(pattern="amphitrichous", x=flagellum_arrangement_df$flagellum_arrangement[i]) | 
        grepl(pattern="polytrichous;monopolar", x=flagellum_arrangement_df$flagellum_arrangement[i]) | 
        grepl(pattern="polytrichous", x=flagellum_arrangement_df$flagellum_arrangement[i]) | 
        grepl(pattern="monopolar", x=flagellum_arrangement_df$flagellum_arrangement[i]) | 
        grepl(pattern="subpolar", x=flagellum_arrangement_df$flagellum_arrangement[i]) ) 
    { flagellum_arrangement_df$flagellum_arrangement[i] <- "polar" }
    
  } else { flagellum_arrangement_df$flagellum_arrangement[i] <- NA } }

# Formatting
flagellum_arrangement_df <- flagellum_arrangement_df %>% 
  group_by(bacdive_id) %>% 
  summarise(across(flagellum_arrangement, \(x) paste(na.omit(x), collapse=";"))) %>% 
  rowwise() %>% 
  mutate(flagellum_arrangement=order_alphabetically(flagellum_arrangement, ";")) %>% 
  ungroup() %>% 
  distinct()


### 13 `temperature`
# WARNING : For "Kind of temperature", exist two non relevant modalities : "other" and "empty". 
# Discard because not sure about the real meaning. Presence of "<" or ">" for certain cells : discard, too vague.
# Also, presence of negative values, but "-" is used as separator in the base, need to rewrite the "-" 
# into ":" considering the position of the "-". We don't want to change the first "-" if it"s a negative 
# value.
message("13/25: cell temperature preference")
temperature_df <- BACDIVE %>% 
  filter(L3=="culture temp") %>% 
  mutate(L5=if_else(str_detect(L4, "^[0-9]+$"), 
                    true=L5, 
                    false=L4),
         L4=if_else(str_detect(L4, "^[0-9]+$"), 
                    true=L4, 
                    false="1")) %>% 
  pivot_wider(names_from=L5, values_from=value) %>% 
  mutate(temperature=if_else(str_detect(temperature, "-<[0-9]+.[0-9]+"), 
                             true=NA, 
                             false=temperature),
         temperature=if_else(str_detect(temperature, "-<[0-9]+"), 
                             true=NA, 
                             false=temperature),
         temperature=if_else(str_detect(temperature, "->[0-9]+.[0-9]+"), 
                             true=NA, 
                             false=temperature),
         temperature=if_else(str_detect(temperature, "->[0-9]+"), 
                             true=NA, 
                             false=temperature),
         temperature=if_else(str_detect(temperature, "<[0-9]+.[0-9]+"), 
                             true=NA, 
                             false=temperature), 
         temperature=if_else(str_detect(temperature, "<[0-9]+"), 
                             true=NA, 
                             false=temperature), 
         temperature=if_else(str_detect(temperature, ">[0-9]+.[0-9]+"), 
                             true=NA, 
                             false=temperature),
         temperature=if_else(str_detect(temperature, ">[0-9]+"), 
                             true=NA, 
                             false=temperature)) %>% 
  # Error IDs [132532, 140564], synthax error
  mutate(temperature=str_replace(temperature, pattern=" - ", replacement="-"),
         temperature=str_replace(temperature, pattern=" ", replacement=""),
         error_test=str_count(temperature, "-")) %>%  # if>2, error detected
  #filter(error_test < 2) %>% 
  mutate(temperature=if_else(temperature == "25--30", 
                             true="25-30", 
                             false=temperature), 
         temperature=if_else(temperature == "(-2)-(-1)", 
                             true="-2", 
                             false=temperature)) %>%  
  select(-error_test)

# Change the separator "-" into ":" when it's a separator and not indicating a negative value
for (j in 1:(nrow(temperature_df))) {
  if(!is.na(temperature_df$temperature[j])) {
    n=max(c(unlist(gregexpr("-", temperature_df$temperature[j]))[2], 
            unlist(gregexpr("-", temperature_df$temperature[j]))[1]), na.rm=T) 
    if (n %in% c(-1,1)) { next() }
    substr(temperature_df$temperature[j], n, n)=":" } }


# Formatting
temperature_df <- temperature_df %>% 
  pivot_wider(names_from=type, values_from=temperature) %>% 
  select(-other) %>% 
  rename("temperature_growth"="growth","temperature_min"="minimum","temperature_max"="maximum","temperature_opt"="optimum") %>% 
  unite(col="temperature_all", temperature_growth:temperature_opt, sep=":", remove=F, na.rm=T) %>% 
  ungroup() %>% 
  mutate_all(na_if,"") %>% 
  rowwise() %>% 
  mutate(temperature_delta=temperature_all,
         temperature_opt_median=if_else(!is.na(temperature_opt), 
                                        true=median(as.numeric(flatten_chr(strsplit(temperature_opt,":"))), na.rm=T), 
                                        false=median(as.numeric(flatten_chr(strsplit(temperature_growth,":"))), na.rm=T)),
         temperature_min=if_else(str_detect(temperature_min, ":"), 
                                 true=min(as.numeric(flatten_chr(strsplit(temperature_min,":"))), na.rm=T), 
                                 false=as.numeric(temperature_min)),
         temperature_max=if_else(str_detect(temperature_max, ":"), 
                                 true=max(as.numeric(flatten_chr(strsplit(temperature_max,":"))), na.rm=T), 
                                 false=as.numeric(temperature_max))) %>% 
  group_by(bacdive_id) %>% 
  summarise(across(c(temperature_delta), \(x) paste(na.omit(unique(x)), collapse=":")),
            across(c(temperature_all,
                     temperature_growth,
                     temperature_min,
                     temperature_max,
                     temperature_opt,
                     temperature_opt_median), \(x) paste(na.omit(x), collapse=";"))) %>%
  ungroup() %>% 
  mutate_all(na_if,"") %>% 
  rowwise() %>% 
  mutate(temperature_delta=if_else(str_detect(temperature_delta, ":"),
                                   true=max(as.numeric(flatten_chr(strsplit(temperature_delta,":"))), na.rm=T) -
                                     min(as.numeric(flatten_chr(strsplit(temperature_delta,":"))), na.rm=T),
                                   false=NA),
         temperature_opt_median=if_else(str_detect(temperature_opt_median, ";"), 
                                        true=median(as.numeric(flatten_chr(strsplit(temperature_opt_median,";"))), na.rm=T), 
                                        false=as.numeric(temperature_opt_median)),
         temperature_min=if_else(str_detect(temperature_min, ";"), 
                                 true=min(as.numeric(flatten_chr(strsplit(temperature_min,";"))), na.rm=T), 
                                 false=as.numeric(temperature_min)),
         temperature_max=if_else(str_detect(temperature_max, ";"),
                                 true=max(as.numeric(flatten_chr(strsplit(temperature_max,";"))), na.rm=T), 
                                 false=as.numeric(temperature_max))) %>% 
  ungroup() %>% 
  distinct()


### 14 `pH`
# The separator used here is "-". Presence of "<" or ">" for certain cells : discard, too vague.
# Type of data sometimes not specified (e.g. growth, optimum, min, max ?). When this is the case, 
# considered as growth type.
message("14/25: cell pH preference")
ph_df <- BACDIVE %>% 
  filter(L3=="culture pH") %>% 
  mutate(L5=if_else(str_detect(L4, "^[0-9]+$"), 
                    true=L5, 
                    false=L4),
         L4=if_else(str_detect(L4, "^[0-9]+$"), 
                    true=L4, 
                    false="1")) %>% 
  pivot_wider(names_from=L5, values_from=value) %>% 
  mutate(pH=if_else(str_detect(pH, ">[0-9]+.[0-9]+"), 
                    true=NA, 
                    false=pH),
         pH=if_else(str_detect(pH, ">[0-9]+"), 
                    true=NA, 
                    false=pH), 
         pH=if_else(str_detect(pH, "<[0-9]+.[0-9]+"), 
                    true=NA, 
                    false=pH), 
         pH=if_else(str_detect(pH, "<[0-9]+"), 
                    true=NA, 
                    false=pH),
         pH=str_replace(pH, pattern=" - ", replacement="-"),
         pH=str_replace(pH, pattern=" ", replacement=""),
         error_test=str_count(pH, "-")) %>%  # if=2, error detected
  #filter(error_test < 2) %>% 
  # Error IDs [164479, 168658, 167356, 168509, 5977, 140293, 166140], synthax error
  mutate(pH=if_else(pH == "5.5;9-0", 
                    true="5.5;9", 
                    false=pH),
         pH=if_else(pH == "6.5;9-5", 
                    true="6.5;9", 
                    false=pH), 
         pH=if_else(pH == "5.0;9-0", 
                    true="5.0;9", 
                    false=pH),
         pH=if_else(pH == "8.5;9-0", 
                    true="8.5;9", 
                    false=pH),
         pH=if_else(pH == "4.4.-4.5", 
                    true="4.4-4.5", 
                    false=pH),
         pH=if_else(pH == "6.6.-7.7", 
                    true="6.6-7.7", 
                    false=pH),
         pH=if_else(pH == "7.0.-7.5", 
                    true="7.0-7.5", 
                    false=pH)) %>% 
  select(-error_test) %>% 
  pivot_wider(names_from=type, values_from=pH) %>% 
  rename("pH_range"="PH range","pH_growth"="growth","pH_min"="minimum","pH_max"="maximum","pH_opt"="optimum") %>% 
  unite(col="pH_all", pH_growth:pH_opt, sep="-", remove=F, na.rm=T) %>% 
  ungroup() %>% 
  mutate_all(na_if,"") %>% 
  rowwise() %>% 
  mutate(pH_delta=pH_all,
         pH_opt_median=if_else(!is.na(pH_opt), 
                               true=median(as.numeric(flatten_chr(strsplit(pH_opt,"-"))), na.rm=T), 
                               false=median(as.numeric(flatten_chr(strsplit(pH_growth,"-"))), na.rm=T)),
         pH_min=if_else(str_detect(pH_min, "-"), 
                        true=min(as.numeric(flatten_chr(strsplit(pH_min,"-"))), na.rm=T), 
                        false=as.numeric(pH_min)),
         pH_max=if_else(str_detect(pH_max, "-"), 
                        true=max(as.numeric(flatten_chr(strsplit(pH_max,"-"))), na.rm=T), 
                        false=as.numeric(pH_max))) %>% 
  group_by(bacdive_id) %>% 
  summarise(across(c(pH_delta), \(x) paste(na.omit(unique(x)), collapse="-")),
            across(c(pH_range,
                     pH_all,
                     pH_delta,
                     pH_growth,
                     pH_min,
                     pH_max,
                     pH_opt,
                     pH_opt_median), \(x) paste(na.omit(x), collapse=";"))) %>% 
  ungroup() %>%  
  mutate_all(na_if,"") %>% 
  rowwise() %>% 
  mutate(pH_delta=if_else(str_detect(pH_delta, "-"), 
                          true=max(as.numeric(flatten_chr(strsplit(pH_delta,"-"))), na.rm=T)-
                            min(as.numeric(flatten_chr(strsplit(pH_delta,"-"))), na.rm=T),
                          false=NA),
         pH_opt_median=if_else(str_detect(pH_opt_median, ";"), 
                               true=median(as.numeric(flatten_chr(strsplit(pH_opt_median,";"))), na.rm=T), 
                               false=as.numeric(pH_opt_median)),
         pH_min=if_else(str_detect(pH_min, ";"), 
                        true=min(as.numeric(flatten_chr(strsplit(pH_min,";"))), na.rm=T), 
                        false=as.numeric(pH_min)),
         pH_max=if_else(str_detect(pH_max, ";"),
                        true=max(as.numeric(flatten_chr(strsplit(pH_max,";"))), na.rm=T), 
                        false=as.numeric(pH_max))) %>% 
  ungroup() %>% 
  distinct()


### 15 `salt`
# Exist different modalities of "Salt", focus on "NaCl".
# Exist two modalities of `salt concentration unit` that are redundant, "%" and "%(w/v)" : change for "%". 
# Also, 10515%, 79 g/L and 125M : focus on %. Presence of "<" or ">" for certain cells : discard, too vague.
message("15/25: cell halophily preference")
halophily_df <- BACDIVE %>% 
  filter(L3=="halophily") %>% 
  mutate(L5=if_else(str_detect(L4, "^[0-9]+$"), 
                    true=L5, 
                    false=L4),
         L4=if_else(str_detect(L4, "^[0-9]+$"), 
                    true=L4, 
                    false="1")) %>% 
  pivot_wider(names_from=L5, values_from=value) %>% 
  filter(!grepl("/L", concentration)) %>% filter(!grepl("M", concentration)) %>% 
  mutate(concentration=str_replace(concentration, pattern="\\(w/v\\)", replacement=""), 
         concentration=str_replace(concentration, pattern="%", replacement=""),
         concentration=str_replace(concentration, pattern=" ", replacement=""),
         concentration=if_else(condition=str_detect(concentration, ">[0-9]+.[0-9]+"), 
                               true=NA, 
                               false=concentration),
         concentration=if_else(str_detect(concentration, ">[0-9]+"), 
                               true=NA, 
                               false=concentration),
         concentration=if_else(str_detect(concentration, "<[0-9]+.[0-9]+"), 
                               true=NA, 
                               false=concentration),
         concentration=if_else(str_detect(concentration, "<[0-9]+"), 
                               true=NA, 
                               false=concentration),
         concentration=str_replace(concentration, pattern=" - ", replacement="-"),
         error_test=str_count(concentration, "-")) %>% # if=2, error detected
  # Error IDs [132526], synthax error
  #filter(error_test == 1) %>% 
  mutate(concentration=if_else(concentration == "0-4-2.5", 
                               true="0-4", 
                               false=concentration)) %>% 
  select(-error_test) %>% 
  #
  mutate(salt=str_replace(salt, pattern="x6H2O", replacement=""), 
         salt=str_replace(salt, pattern="x7H2O", replacement=""),
         `tested relation`=tolower(`tested relation`)) %>% 
  rename("halophily_growth_relation"="growth","tested_relation"="tested relation") %>% 
  #filter(salt_type == "NaCl") %>% 
  pivot_wider(names_from=tested_relation, values_from=concentration) %>% 
  #select(-other, `NA`) %>%
  rename("halophily_growth"="growth","halophily_min"="minimum","halophily_max"="maximum",
         "halophily_opt"="optimum","halophily_resistant"="resistant") %>% 
  unite(col="halophily_all", halophily_growth:halophily_resistant, sep="-", remove=F, na.rm=T) %>% 
  ungroup() %>% 
  mutate_all(na_if,"") %>% 
  rowwise() %>% 
  mutate(halophily_delta=halophily_all,
         halophily_growth=if_else(is.na(halophily_growth), 
                                  true=halophily_resistant, 
                                  false=halophily_growth),
         halophily_opt_median=if_else(!is.na(halophily_opt), 
                                      true=median(as.numeric(flatten_chr(strsplit(halophily_opt,"-"))), na.rm=T), 
                                      false=median(as.numeric(flatten_chr(strsplit(halophily_growth,"-"))), na.rm=T)),
         halophily_min=if_else(str_detect(halophily_min, "-"), 
                               true=min(as.numeric(flatten_chr(strsplit(halophily_min,"-"))), na.rm=T), 
                               false=as.numeric(halophily_min)),
         halophily_max=if_else(str_detect(halophily_max, "-"), 
                               true=max(as.numeric(flatten_chr(strsplit(halophily_max,"-"))), na.rm=T), 
                               false=as.numeric(halophily_max))) %>%
  group_by(bacdive_id) %>% 
  summarise(across(c(halophily_delta), \(x) paste(na.omit(unique(x)), collapse="-")),
            across(c(halophily_growth_relation,
                     halophily_all,
                     halophily_growth,
                     halophily_opt,
                     halophily_min,
                     halophily_max,
                     halophily_opt_median), \(x) paste(na.omit(x), collapse=";"))) %>% 
  ungroup() %>%  
  mutate_all(na_if,"") %>% 
  rowwise() %>% 
  mutate(halophily_delta=if_else(str_detect(halophily_delta, "-"), 
                                 true=max(as.numeric(flatten_chr(strsplit(halophily_delta,"-"))), na.rm=T)-
                                   min(as.numeric(flatten_chr(strsplit(halophily_delta,"-"))), na.rm=T),
                                 false=NA),
         halophily_opt_median=if_else(str_detect(halophily_opt_median, ";"), 
                                      true=median(as.numeric(flatten_chr(strsplit(halophily_opt_median,";"))), na.rm=T), 
                                      false=as.numeric(halophily_opt_median)),
         halophily_min=if_else(str_detect(halophily_min, ";"), 
                               true=min(as.numeric(flatten_chr(strsplit(halophily_min,";"))), na.rm=T), 
                               false=as.numeric(halophily_min)),
         halophily_max=if_else(str_detect(halophily_max, ";"),
                               true=max(as.numeric(flatten_chr(strsplit(halophily_max,";"))), na.rm=T), 
                               false=as.numeric(halophily_max))) %>% 
  ungroup() %>% 
  distinct()


### 16 `spore` formation
# Need to reorder alphabetically in order to unique multiple possibilities as factors.
# yes or no
message("16/25: cell spore formation ability")
spore_formation_df <- BACDIVE %>% 
  filter(L3=="spore formation") %>% filter(L4=="spore formation"| L5=="spore formation") %>% 
  rename("spore_formation"="value") %>% 
  mutate(spore_formation=tolower(spore_formation)) %>% 
  group_by(bacdive_id) %>% 
  summarise(across(spore_formation, \(x) paste(na.omit(x), collapse=";"))) %>% 
  rowwise() %>% 
  mutate(spore_formation=order_alphabetically(spore_formation, ";")) %>% 
  ungroup() %>% 
  distinct()


### 16 `oxygen tolerance`
# Need to reorder alphabetically in order to unique multiple possibilities as factors.
message("17/25: cell oxygen tolerance")
oxygen_tolerance_df <- BACDIVE %>% 
  filter(L3=="oxygen tolerance") %>% 
  filter(L4=="oxygen tolerance" | L5=="oxygen tolerance") %>%
  rename("oxygen_tolerance"="value") %>% 
  mutate(oxygen_tolerance=tolower(oxygen_tolerance))

# Loop to recode shapes into specified categories
for(i in 1:nrow(oxygen_tolerance_df)) {
  if (!is.na(oxygen_tolerance_df$oxygen_tolerance[i])) {
    
    if (grepl(pattern="facultative", x=oxygen_tolerance_df$oxygen_tolerance[i]) ) 
    { oxygen_tolerance_df$oxygen_tolerance[i] <- "facultative" }
    if (grepl(pattern="anaerobe", x=oxygen_tolerance_df$oxygen_tolerance[i]) |
        grepl(pattern="aerotolerant", x=oxygen_tolerance_df$oxygen_tolerance[i]) ) 
    { oxygen_tolerance_df$oxygen_tolerance[i] <- "anaerobe" }
    if (grepl(pattern="obligate", x=oxygen_tolerance_df$oxygen_tolerance[i]) ) 
    { oxygen_tolerance_df$oxygen_tolerance[i] <- "aerobe" }
    if (grepl(pattern="micoaerophile", x=oxygen_tolerance_df$oxygen_tolerance[i]) | 
        grepl(pattern="micoaerotolerant", x=oxygen_tolerance_df$oxygen_tolerance[i]) ) 
    { oxygen_tolerance_df$oxygen_tolerance[i] <- "microaerophile" }
    
  } else { oxygen_tolerance_df$oxygen_tolerance[i] <- NA } }

# Formatting
oxygen_tolerance_df <- oxygen_tolerance_df %>% 
  group_by(bacdive_id) %>% 
  summarise(across(oxygen_tolerance, \(x) paste(na.omit(x), collapse=";"))) %>% 
  rowwise() %>% 
  mutate(oxygen_tolerance=order_alphabetically(oxygen_tolerance, ";")) %>% 
  ungroup() %>% 
  distinct()


### 18 `metabolite utilization` kind
# Need to reorder alphabetically in order to unique multiple possibilities as factors.
message("18/25: cell metabolite utilization kind")
metabolite_utilization_kind_df <- BACDIVE %>% 
  filter(L3=="metabolite utilization") %>% 
  filter(L4=="kind of utilization tested" | L5=="kind of utilization tested") %>% 
  rename("metabolite_utilization_kind"="value") %>% 
  mutate(metabolite_utilization_kind=tolower(metabolite_utilization_kind)) %>% 
  group_by(bacdive_id) %>% 
  summarise(across(metabolite_utilization_kind, \(x) paste(na.omit(x), collapse=";"))) %>% 
  rowwise() %>% 
  mutate(metabolite_utilization_kind=order_alphabetically(metabolite_utilization_kind, ";")) %>% 
  ungroup() %>% 
  distinct()


###  19 antibiotic `metabolite`
# No action required.
message("19/25: cell antibiotic resistance frequency")
antibiotic_df <- BACDIVE %>% 
  filter(L3=="antibiotic resistance") %>% 
  mutate(L5=if_else(str_detect(L4, "^[0-9]+$"), 
                    true=L5, 
                    false=L4),
         L4=if_else(str_detect(L4, "^[0-9]+$"), 
                    true=L4, 
                    false="1")) %>% 
  pivot_wider(names_from=L5, values_from=value) %>% 
  mutate(antibiotic_resistance=case_when(`is sensitive`=="yes"  | `is resistant`=="no" ~ '0',
                                         `is sensitive`=="no"  | `is resistant`=="yes" ~ '1')) %>% 
  separate(`sensitivity conc.`, into=c("concentration","unit"), sep=" ", extra="merge", fill="right") %>% 
  select(bacdive_id, metabolite, `is antibiotic`, antibiotic_resistance) %>% 
  distinct() %>% 
  group_by(bacdive_id) %>%
  mutate(number_metabolites=length((metabolite)),
         antibiotic_resistance_frequency=round(sum(as.numeric(antibiotic_resistance), na.rm=T)/as.numeric(number_metabolites), digits=2)) %>% 
  summarise(across(c(metabolite,number_metabolites,antibiotic_resistance_frequency), \(x) paste(na.omit(unique(x)), collapse=";"))) %>% 
  ungroup() %>% 
  distinct()


### 20 `nutrition type`
# Replace "#". Need to reorder alphabetically in order to unique multiple possibilities as factors.
message("20/25: cell nutrition type")
nutrition_type_df <- BACDIVE %>% 
  filter(L3=="nutrition type") %>% 
  filter(L4=="type" | L5=="type") %>%
  rename("nutrition_type"="value") %>% 
  mutate(nutrition_type=tolower(nutrition_type),
         energy_source=NA, 
         electron_donnor=NA, 
         carbon_source=NA)

# Loop to recode shapes into specified categories
for(i in 1:nrow(nutrition_type_df)) {
  if (!is.na(nutrition_type_df$nutrition_type[i])) {
    
    if (grepl(pattern="chemo", x=nutrition_type_df$nutrition_type[i]) ) 
    { nutrition_type_df$energy_source[i] <- "chemotroph" }
    if(grepl(pattern="photo", x=nutrition_type_df$nutrition_type[i]) ) 
    { nutrition_type_df$energy_source[i] <- "phototroph" }
    
    if (grepl(pattern="litho", x=nutrition_type_df$nutrition_type[i])) 
    { nutrition_type_df$electron_donnor[i] <- "lithotroph" } 
    if (grepl(pattern="organo", x=nutrition_type_df$nutrition_type[i])) 
    { nutrition_type_df$electron_donnor[i] <- "organotroph" } 
    
    if (grepl(pattern="autotroph", x=nutrition_type_df$nutrition_type[i])) 
    { nutrition_type_df$carbon_source[i] <- "autotroph" } 
    if (grepl(pattern="heterotroph", x=nutrition_type_df$nutrition_type[i])) 
    { nutrition_type_df$carbon_source[i] <- "heterotroph" } 
    
  } else { nutrition_type_df$energy_source[i] <- NA 
  nutrition_type_df$electron_donnor[i] <- NA 
  nutrition_type_df$carbon_source[i] <- NA } }

nutrition_type_df <- nutrition_type_df %>% 
  group_by(bacdive_id) %>% select(-c(nutrition_type)) %>% 
  summarise(across(c(energy_source, 
                     electron_donnor, 
                     carbon_source), \(x) paste(na.omit(x), collapse=";"))) %>% 
  rowwise() %>% 
  mutate(energy_source=order_alphabetically(energy_source, ";"),
         electron_donnor=order_alphabetically(electron_donnor, ";"),
         carbon_source=order_alphabetically(carbon_source, ";")) %>%
  ungroup() %>% 
  distinct()


### 21 `isolation sources tag` `Cat#`
# Replace "#" 
# Need to reorder alphabetically in order to unique multiple possibilities as factors.
# table_isolation_source_tag_1 <- as.data.frame(table(flatten_chr(strsplit(isolation_source_tag_df$isolation_source_tag_1,";"))))
message("21/25: cell isolation sources tag")
isolation_sources_tag_df <- BACDIVE %>% 
  filter(L3=="isolation source categories") %>% 
  mutate(L5=if_else(str_detect(L4, "^[0-9]+$"), 
                    true=L5, 
                    false=L4),
         L4=if_else(str_detect(L4, "^[0-9]+$"), 
                    true=L4, 
                    false="1")) %>% 
  pivot_wider(names_from=L5, values_from=value) %>% 
  rename("isolation_source_tag_1"="Cat1","isolation_source_tag_2"="Cat2","isolation_source_tag_3"="Cat3") %>% 
  mutate(isolation_source_tag_1=tolower(isolation_source_tag_1),
         isolation_source_tag_1=str_replace(isolation_source_tag_1, pattern="#", replacement=""),
         isolation_source_tag_2=tolower(isolation_source_tag_2),
         isolation_source_tag_2=str_replace(isolation_source_tag_2, pattern="#", replacement=""),
         isolation_source_tag_3=tolower(isolation_source_tag_3),
         isolation_source_tag_3=str_replace(isolation_source_tag_3, pattern="#", replacement="")) %>%
  group_by(bacdive_id) %>% 
  summarise(across(c(isolation_source_tag_1,
                     isolation_source_tag_2,
                     isolation_source_tag_3), \(x) paste(na.omit(x), collapse=";"))) %>% 
  rowwise() %>% 
  mutate(isolation_source_tag_1=order_alphabetically(isolation_source_tag_1, ";"), 
         isolation_source_tag_2=order_alphabetically(isolation_source_tag_2, ";"), 
         isolation_source_tag_3=order_alphabetically(isolation_source_tag_3, ";")) %>% 
  ungroup() %>% 
  distinct()


### 22 `sample type`
# Too much modalities without changing them by occurences of specific words such as "soil", "water", "human", etc.
# Use of tolower in order to switch majuscule to minuscule. Considering only words with occurences > 100 
# except for unclear words. Need to reorder alphabetically in order to unique multiple possibilities as factors.
# sample_type_table <- as.data.frame(table(flatten_chr(strsplit(sample_type_df$sample_type,";"))))
message("22/25: cell sample type")
sample_type_df <- BACDIVE %>% 
  filter(L3=="isolation") %>% 
  filter(L4=="sample type" | L5=="sample type") %>%  
  rename("sample_type"="value") %>% 
  mutate(sample_type=tolower(sample_type),
         soil=NA,
         plant=NA,
         seawater=NA,
         freshwater=NA,
         sediment=NA,
         human=NA,
         animal=NA)

# Loop to recode sentences contained in sample type into specified categories
for(i in 1:nrow(sample_type_df)) {
  if (!is.na(sample_type_df$sample_type[i])) {
    
    if (grepl(pattern="soil", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="sludge", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="mud", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="mine", x=sample_type_df$sample_type[i]) |
        grepl(pattern="desert", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="compost", x=sample_type_df$sample_type[i]) |
        grepl(pattern="humus", x=sample_type_df$sample_type[i]) ) 
    { sample_type_df$soil[i] <- "soil" } 
    if (grepl(pattern="plant", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="root", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="forest", x=sample_type_df$sample_type[i]) |
        grepl(pattern="rhizosphere", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="bark", x=sample_type_df$sample_type[i]) |
        grepl(pattern="lime", x=sample_type_df$sample_type[i]) |
        grepl(pattern="garden", x=sample_type_df$sample_type[i]) |
        grepl(pattern="rice", x=sample_type_df$sample_type[i]) |
        grepl(pattern="ginseng", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="mangrove", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="thaliana", x=sample_type_df$sample_type[i]) |
        grepl(pattern="tree", x=sample_type_df$sample_type[i]) |
        grepl(pattern="shakdara", x=sample_type_df$sample_type[i]) |
        grepl(pattern="alga", x=sample_type_df$sample_type[i]) |
        grepl(pattern="biofilm", x=sample_type_df$sample_type[i]) |
        grepl(pattern="stem", x=sample_type_df$sample_type[i]) |
        grepl(pattern="cane", x=sample_type_df$sample_type[i]) ) 
    { sample_type_df$plant[i] <- "plant" } 
    if (grepl(pattern="sea", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="marine", x=sample_type_df$sample_type[i]) |
        grepl(pattern="coastal", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="tidal", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="saltern", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="saline", x=sample_type_df$sample_type[i]) ) 
    { sample_type_df$seawater[i] <- "seawater" } 
    if (grepl(pattern="water", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="lake", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="river", x=sample_type_df$sample_type[i]) |
        grepl(pattern="sewage", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="wastewater", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="pond", x=sample_type_df$sample_type[i]) |
        grepl(pattern="hydrothermal", x=sample_type_df$sample_type[i]) ) 
    { sample_type_df$freshwater[i] <- "freshwater" } 
    if (grepl(pattern="sediment", x=sample_type_df$sample_type[i]) |
        grepl(pattern="sand", x=sample_type_df$sample_type[i]) |
        grepl(pattern="prebbles", x=sample_type_df$sample_type[i]) |
        grepl(pattern="stone", x=sample_type_df$sample_type[i]) |
        grepl(pattern="rock", x=sample_type_df$sample_type[i]) ) 
    { sample_type_df$sediment[i] <- "sediment" }
    if (grepl(pattern="blood", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="human", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="woman", x=sample_type_df$sample_type[i]) |
        grepl(pattern="man", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="patient", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="human", x=sample_type_df$sample_type[i]) | 
        grepl(pattern="boy", x=sample_type_df$sample_type[i]) |
        grepl(pattern="vagina", x=sample_type_df$sample_type[i]) |
        grepl(pattern="girl", x=sample_type_df$sample_type[i]) ) 
    { sample_type_df$human[i] <- "human" } 
    if(grepl(pattern="animal", x=sample_type_df$sample_type[i]) | 
       grepl(pattern="pig", x=sample_type_df$sample_type[i]) | 
       grepl(pattern="chicken", x=sample_type_df$sample_type[i]) |
       grepl(pattern="mouse", x=sample_type_df$sample_type[i]) | 
       grepl(pattern="bovine", x=sample_type_df$sample_type[i]) |
       grepl(pattern="rabbit", x=sample_type_df$sample_type[i]) |
       grepl(pattern="fish", x=sample_type_df$sample_type[i]) |
       grepl(pattern="cow", x=sample_type_df$sample_type[i]) |
       grepl(pattern="goat", x=sample_type_df$sample_type[i]) |
       grepl(pattern="cattle", x=sample_type_df$sample_type[i]) |
       grepl(pattern="sheep", x=sample_type_df$sample_type[i]) |
       grepl(pattern="dog", x=sample_type_df$sample_type[i]) |
       grepl(pattern="horse", x=sample_type_df$sample_type[i]) |
       grepl(pattern="pork", x=sample_type_df$sample_type[i]) |
       grepl(pattern="sponge", x=sample_type_df$sample_type[i]) |
       grepl(pattern="equine", x=sample_type_df$sample_type[i]) |
       grepl(pattern="manure", x=sample_type_df$sample_type[i]) ) 
    { sample_type_df$animal[i] <- "animal" } 
    
  } else { sample_type_df$sample_type[i] <- NA }  } 

# Formatting
sample_type_df <- sample_type_df %>% 
  unite("sample_type", soil, plant, seawater, freshwater, sediment, human ,animal, sep=";", na.rm=T) %>% 
  mutate(sample_type=if_else(sample_type=="", NA, sample_type)) %>%
  group_by(bacdive_id) %>% 
  summarise(across(sample_type, \(x) paste(na.omit(x), collapse=";"))) %>% 
  rowwise() %>% 
  mutate(sample_type=order_alphabetically(sample_type, ";")) %>% 
  ungroup() %>% 
  distinct()


### 23 `pathogenicity` and `biosafety level`
# For pathogenicity: human, plant or animal.
# For biosafety level: suppression of strings "[+]", "[L]" and "[*][*]" for 3 levels, 1, 2 and 3.
# Need to reorder alphabetically in order to unique multiple possibilities as factors.
message("23/25: cell pathogenicity and associated biosafety level")
risk_assessment_df <- BACDIVE %>% 
  filter(L3=="risk assessment") %>% 
  mutate(L5=if_else(str_detect(L4, "^[0-9]+$"), 
                    true=L5, 
                    false=L4),
         L4=if_else(str_detect(L4, "^[0-9]+$"), 
                    true=L4, 
                    false="1")) %>% 
  pivot_wider(names_from=L5, values_from=value) %>% 
  rename("pathogenicity_human"=`pathogenicity human`,
         "pathogenicity_animal"=`pathogenicity animal`,
         "pathogenicity_plant"=`pathogenicity plant`,
         "biosafety_level"=`biosafety level`) %>% 
  mutate(pathogenicity_human=if_else(condition=!is.na(pathogenicity_human), 
                                     true="human", 
                                     false=pathogenicity_human),
         pathogenicity_animal=if_else(condition=!is.na(pathogenicity_animal), 
                                      true="animal", 
                                      false=pathogenicity_animal),
         pathogenicity_plant=if_else(condition=!is.na(pathogenicity_plant), 
                                     true="plant", 
                                     false=pathogenicity_plant),
         biosafety_level=str_replace(biosafety_level, pattern="[+]", replacement=""),
         biosafety_level=str_replace(biosafety_level, pattern="[L]", replacement=""),
         biosafety_level=str_replace(biosafety_level, pattern="[*][*]", replacement="")) %>%
  mutate_all(na_if, "") %>% 
  unite("pathogenicity", pathogenicity_human, pathogenicity_animal, pathogenicity_plant, sep=";", na.rm=T) %>% 
  group_by(bacdive_id) %>% 
  summarise(across(c(pathogenicity,biosafety_level), \(x) paste(na.omit(x), collapse=";"))) %>% 
  rowwise() %>% 
  mutate(biosafety_level=order_alphabetically(biosafety_level, sep=";"),
         pathogenicity=order_alphabetically(pathogenicity, sep=";")) %>% 
  ungroup() %>% 
  distinct()


### 24 `GC-content`
# Presence of "±". Discard.
message("24/25: cell gc content")
gc_content_df <- BACDIVE %>% 
  filter(L3=="GC content") %>% 
  mutate(L5=if_else(str_detect(L4, "^[0-9]+$"), 
                    true=L5, 
                    false=L4),
         L4=if_else(str_detect(L4, "^[0-9]+$"), 
                    true=L4, 
                    false="1")) %>% 
  pivot_wider(names_from=L5, values_from=value) %>% 
  mutate(`GC-content`=str_replace(`GC-content`, pattern="±[0-9]+.[0-9]+", replacement=""), 
         `GC-content`=str_replace(`GC-content`, pattern="±[0-9]+", replacement=""),
         `GC-content`=str_replace(`GC-content`, pattern=" - ", replacement="-"),
         `GC-content`=str_replace(`GC-content`, pattern=" ", replacement="")) %>% 
  rename("gc_content"="GC-content") %>%
  ungroup() %>% 
  mutate_all(na_if, "") %>% 
  rowwise() %>% 
  mutate(gc_content_median=if_else(str_detect(gc_content, "-"), 
                                   true=median(as.numeric(flatten_chr(strsplit(gc_content,"-"))), na.rm=T), 
                                   false=as.numeric(gc_content)),
         gc_content_min=if_else(str_detect(gc_content, "-"), 
                                true=min(as.numeric(flatten_chr(strsplit(gc_content,"-"))), na.rm=T), 
                                false=min(as.numeric(gc_content))),
         gc_content_max=if_else(str_detect(gc_content, "-"), 
                                true=max(as.numeric(flatten_chr(strsplit(gc_content,"-"))), na.rm=T), 
                                false=max(as.numeric(gc_content)))) %>% 
  group_by(bacdive_id) %>% 
  summarise(across(c(gc_content_median,gc_content_min,gc_content_max,gc_content), \(x) paste(na.omit(x), collapse=";"))) %>% 
  rowwise() %>% 
  mutate(gc_content_median=if_else(str_detect(gc_content_median, ";"), 
                                   true=median(as.numeric(flatten_chr(strsplit(gc_content_median,";"))), na.rm=T), 
                                   false=as.numeric(gc_content_median)),
         gc_content_min=if_else(str_detect(gc_content_min, ";"), 
                                true=min(as.numeric(flatten_chr(strsplit(gc_content_min,";"))), na.rm=T), 
                                false=as.numeric(gc_content_min)),
         gc_content_max=if_else(str_detect(gc_content_max, ";"),
                                true=max(as.numeric(flatten_chr(strsplit(gc_content_max,";"))), na.rm=T), 
                                false=as.numeric(gc_content_max))) %>% 
  ungroup() %>% 
  distinct()


### 24 `reference doi`
message("25/25: reference doi")
reference_doi_df <- BACDIVE %>% 
  filter(L2=="Reference") %>% 
  filter(L3=="doi/url" | L4=="doi/url") %>%  
  rename("ref_doi"="value") %>% 
  group_by(bacdive_id) %>% 
  summarise(across(ref_doi, \(x) paste(unique(na.omit(x)), collapse=";"))) %>% 
  ungroup() %>% 
  distinct()


####
#### 3/3 # COMPILATION OF ALL DATAFRAMES AND SAVE ------------------------------
####


message("Script #1: Compilation of formatted data")

### List of your selected trait's dataframes
list_IDs <- IDs %>% select(bacdive_id)
list_selected_traits <- list(list_IDs,
                             identification_df,
                             taxonomy_df,
                             reference_doi_df,
                             gram_stain_df, 
                             cell_length_df, 
                             cell_width_df,
                             cell_shape_df, 
                             motility_df, 
                             colony_size_df,
                             forms_multicellular_complex_df,
                             colony_color_df,
                             pigmentation_production_df,
                             flagellum_arrangement_df, 
                             temperature_df,
                             ph_df,
                             halophily_df,
                             spore_formation_df,
                             oxygen_tolerance_df,
                             metabolite_utilization_kind_df,
                             antibiotic_df,
                             nutrition_type_df,
                             isolation_sources_tag_df,
                             sample_type_df,
                             risk_assessment_df,
                             gc_content_df)


### Binding each dataframes corresponding to each single trait
bacdive_data <- reduce(list_selected_traits, full_join, by="bacdive_id") %>% 
  relocate(bacdive_id, 
           ncbi_tax_id, 
           ncbi_associated_level,
           rdna16s_accession,
           domain,
           phylum,
           class,
           order,
           family,
           genus,
           species,
           full_scientific_name)


### Converting empty space ("") into NA and filtering Archaea or unaffiliated strains
bacdive_data <- bacdive_data %>% 
  mutate(across(where(is.character), ~na_if(., ""))) %>% 
  filter(domain=="Bacteria") %>% 
  filter(!if_all(c("ncbi_tax_id":"species"), is.na)) %>% 
  rename("BacDive_id"="bacdive_id") %>% 
  distinct()


### Save the dataframe as a csv
write.csv2(bacdive_data, "INPUTS/BACDIVE_DATA_FORMATTED.csv", row.names=F)

