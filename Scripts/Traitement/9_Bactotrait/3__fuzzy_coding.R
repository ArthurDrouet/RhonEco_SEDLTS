
### Project           : BactoTraits, a trait database for exploring functional diversity of bacterial communities
### Author(s)         : Vincent Laderriere, Philippe Usseglio-Polatera, Florence Maunoury-Danger, Aurélie Cébron
### Date              : 01/2026
### Article DOI       : https://doi.org/10.1038/s41597-026-06652-2
### Requirements      : R version 4.5.2
### Step              : #3, class and fuzzy coding
### Related inputs    : BACDIVE_DATA_FORMATTED.csv; genomesize_R_dataset; rrnDB_dataset
### Related outputs   : one _fuzzy.csv file per trait


### Setup
message("Script #3: Setup")
rm(list=ls()[ls() %not_in% c("start_time","%not_in%","lib.localisation")])
#library(tidyverse)
#library(purrr)
#library(conflicted)
#library(progress)
#library(ggplot2)
#conflict_prefer_all(winner = "dplyr")


### Generic functions
`%not_in%` <- Negate(`%in%`)


### Import of bacdive_data_formatted from script #1
bacdive_data_formatted <- read.csv2("INPUTS/BACDIVE_DATA_FORMATTED.csv", 
                                    na=c("NaN","NA",""," "), 
                                    stringsAsFactors=F, 
                                    check.names=F,
                                    colClasses=c(BacDive_id="character")) %>% 
  distinct()

bacdive_taxonomy <- bacdive_data_formatted %>% 
  select(BacDive_id, ncbi_tax_id, ncbi_associated_level)


### Import of rrnDB dataset
rrnDB_dataset <- read.csv2("INPUTS/rrnDB_dataset.csv", 
                           na=c("NaN","NA",""," "), 
                           stringsAsFactors=F, 
                           check.names=F,
                           colClasses=c(BacDive_id="character",
                                        NCBI_tax_id="character",
                                        rRNA16S_gene_copies="character",
                                        rRNA16S_gene_copies_median="numeric")) %>% 
  select(BacDive_id, rRNA16S_gene_copies, rRNA16S_gene_copies_median) %>% 
  distinct()


### Import of genomesizeR dataset
genomesize_R_dataset <- read.csv2("INPUTS/genomesize_R_dataset.csv", 
                                  na=c("NaN","NA",""," "), 
                                  stringsAsFactors=F, 
                                  check.names=F,
                                  colClasses=c(BacDive_id="character",
                                               NCBI_tax_id="character",
                                               estimated_genome_size="character",
                                               estimated_genome_size_median="numeric")) %>% 
  select(BacDive_id, estimated_genome_size, estimated_genome_size_median) %>% 
  distinct()


### Compilation of the three datasets into a single dataframe
data_to_traits <- bacdive_data_formatted %>% 
  full_join(rrnDB_dataset, by="BacDive_id", relationship="many-to-many") %>% 
  full_join(genomesize_R_dataset, by="BacDive_id", relationship="many-to-many") %>% 
  distinct()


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


####
#### 1/4 # FUNCTIONS -----------------------------------------------------------
####


# Fuzzy coding using bacdive_data_formatted.csv produced in script #1 and a specified separator,
# the same used to summarize the bacdive_data_formatted in script #1: ";". For each row, if is different of NA, 
# check if the desired separator is present. If is present, split the cell into a vector to recuperate 
# the informations. Then, if cell presents bacdive_data_formatted, return "1" in the specific column according to the value 
# of the cell. Else "0".

### Order alphabetically a cell when several words are present and separated by "-", 
# avoid multiple combinations of words.
order_alphabetically <- function(x, separator) paste(sort(unlist(strsplit(as.character(x), separator))), collapse=separator)


### fuzzy_coding_numerical function 
# For numerical traits considering a single median/optimal value
fuzzy_coding_numerical <- function(variable, reference_separator, range_separator) {
  
  progressionBar <- progress_bar$new(format = "(:spin) [:bar] :percent [Elapsed time: :elapsedfull || Estimated time remaining: :eta]",
                                     total = nrow(data_to_traits),
                                     complete = "=",   # Completion bar character
                                     incomplete = "-", # Incomplete bar character
                                     current = ">",    # Current bar character
                                     clear = T,    # If TRUE, clears the bar when finish
                                     width = 100)      # Width of the progress bar
  
  for (i in 1:nrow(data_to_traits)) {
    progressionBar$tick()
    x <- character(0)
    y <- character(0)
    
    if (!is.na(variable[i])) {
      x <- as.character(variable[i]) 
      
      if(grepl(range_separator, x)) {
        if(grepl(reference_separator, x)) {
          x <- flatten_chr(strsplit(x, reference_separator))
          y <- x[c(grep(range_separator, x))] 
          x <- x[-c(grep(range_separator, x))]
        } else { y <- x 
        x <- character(0) } 
      } else { x <- flatten_chr(strsplit(x, reference_separator)) }
      
      if(!is_empty(y)) {
        # y: data_to_traits with "-" indicating a range_separator 
        
        for(n in 1:length(y)) {
          min_value <- min(as.numeric(flatten_chr(strsplit(y[n], range_separator))), na.rm=T)
          max_value <- max(as.numeric(flatten_chr(strsplit(y[n], range_separator))), na.rm=T)
          
          for (j in 1:ncol(tab_to_fill)) {
            if(is.na(tab_to_fill[i,j])) { tab_to_fill[i,j] <- as.numeric(0) } 
            else { tab_to_fill[i,j] <- tab_to_fill[i,j] } 
            
            if (j %in% (2:(ncol(tab_to_fill)-1))) {
              class <- colnames(tab_to_fill[j])
              split <- flatten_chr(strsplit(class, "_to_")) %>% sub(pattern= ">_", replacement="", x=.)
              min_class <- as.numeric(split[1])
              max_class <-  as.numeric(split[2])
              if ((!is.na(min_value) || !is.na(max_value)) && 
                  (min_value > min_class || max_value > min_class) && 
                  (min_value <= max_class || max_value <= max_class)) { 
                tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) + 1 
              } else { tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) }
              
            } else { if (j %in% 1) {
              class <- colnames(tab_to_fill[j])
              max_class <- as.numeric(flatten_chr(strsplit(class, "<=_"))[2])
              if ((!is.na(min_value) && min_value <= max_class) || 
                  (!is.na(max_value) && max_value <= max_class)) {
                tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) + 1 
              } else { tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) }
              
            } else { if (j %in% ncol(tab_to_fill)) {
              class <- colnames(tab_to_fill[j])
              min_class <- as.numeric(flatten_chr(strsplit(class, ">_"))[2])
              if ((!is.na(min_value) && min_value > min_class) || 
                  (!is.na(max_value) && max_value > min_class)) {
                tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) + 1
              } else { tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) }
            }
            }
            }
          }
        } 
      }
      if(!is_empty(x)) {
        # x: data_to_traits without "-" indicating a single value
        for(m in 1:length(x)) {
          value <- as.numeric(x[m])
          
          for (j in 1:ncol(tab_to_fill)) {
            if(is.na(tab_to_fill[i,j])) { tab_to_fill[i,j] <- as.numeric(0) } 
            else { tab_to_fill[i,j] <- tab_to_fill[i,j] } 
            
            if (j %in% (2:(ncol(tab_to_fill)-1))) {
              class <- colnames(tab_to_fill[j])
              split <- flatten_chr(strsplit(class, "_to_")) %>% sub(pattern= ">_", replacement="", x=.)
              min_class <- as.numeric(split[1])
              max_class <-  as.numeric(split[2])
              if (!is.na(value) && value > min_class && value <= max_class) {
                tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) + 1 
              } else { tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) }
              
            } else { if (j %in% 1) {
              class <- colnames(tab_to_fill[j])
              max_class <- as.numeric(flatten_chr(strsplit(class, "<=_"))[2])
              if (!is.na(value) && value <= max_class) {
                tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) + 1 
              } else { tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) }
              
            } else { if (j %in% ncol(tab_to_fill)) {
              class <- colnames(tab_to_fill[j])
              min_class <- as.numeric(flatten_chr(strsplit(class, ">_"))[2])
              if (!is.na(value) && value > min_class) {
                tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) + 1 
              } else { tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) }
            }
            }      
            }
          }      
        }
      }
    }
  }
  return(tab_to_fill)
}


### fuzzy_coding_numerical_range function
# For numerical traits considering a range_separator between maximum and minimum : 
# used for temperature_range_separator, pH_range_separator and halophily_range_separator
fuzzy_coding_numerical_range <- function(variable_min, variable_max) {
  
  progressionBar <- progress_bar$new(format = "(:spin) [:bar] :percent [Elapsed time: :elapsedfull || Estimated time remaining: :eta]",
                                     total = nrow(data_to_traits),
                                     complete = "=",   # Completion bar character
                                     incomplete = "-", # Incomplete bar character
                                     current = ">",    # Current bar character
                                     clear = T,    # If TRUE, clears the bar when finish
                                     width = 100)      # Width of the progress bar
  
  for (i in 1:nrow(data_to_traits)) {
    progressionBar$tick()
    
    if (!is.na(variable_min[i]) && !is.na(variable_max[i])) {
      min_value <- as.numeric(variable_min[i])
      max_value <- as.numeric(variable_max[i])
      
      for (j in 1:ncol(tab_to_fill)) { 
        if(is.na(tab_to_fill[i,j])) { tab_to_fill[i,j] <- as.numeric(0) } 
        else { tab_to_fill[i,j] <- tab_to_fill[i,j] } 
        
        if (j %in% (2:(ncol(tab_to_fill)-1))) {
          class <- colnames(tab_to_fill[j])
          split <- flatten_chr(strsplit(class, "_to_")) %>% sub(pattern= ">_", replacement="", x=.)      
          min_class <- as.numeric (split[1])
          max_class <-  as.numeric(split[2])
          if ((!is.na(min_value) || !is.na(max_value)) && 
              (min_value > min_class || max_value > min_class) && 
              (min_value <= max_class || max_value <= max_class)) {
            tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) + 1 } 
          else { tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) }
          
        } else { if (j %in% 1) {
          class <- colnames(tab_to_fill[j])
          split <- flatten_chr(strsplit(class, "<=_"))
          max_class <-  as.numeric(split[2])
          if ((!is.na(min_value) && min_value <= max_class) || 
              (!is.na(max_value) && max_value <= max_class)) {
            tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) + 1 } 
          else { tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) }
          
        } else { if (j %in% ncol(tab_to_fill)) {
          class <- colnames(tab_to_fill[j])
          split <- flatten_chr(strsplit(class, ">_"))
          min_class <- as.numeric(split[2])
          if ((!is.na(min_value) && min_value > min_class) || 
              (!is.na(max_value) && max_value > min_class)) {
            tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) + 1 } 
          else { tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) }
        }      
        }
        }      
      }
    }
  }
  return(tab_to_fill)
}


### fuzzy_coding_numerical_delta function
# For numerical traits considering the delta value between the maximum and minimum : 
# used for temperature_delta, pH_delta and halophily_delta
fuzzy_coding_numerical_delta <- function(variable_delta) {
  
  progressionBar <- progress_bar$new(format = "(:spin) [:bar] :percent [Elapsed time: :elapsedfull || Estimated time remaining: :eta]",
                                     total = nrow(data_to_traits),
                                     complete = "=",   # Completion bar character
                                     incomplete = "-", # Incomplete bar character
                                     current = ">",    # Current bar character
                                     clear = T,    # If TRUE, clears the bar when finish
                                     width = 100)      # Width of the progress bar
  
  for (i in 1:nrow(data_to_traits)) {
    progressionBar$tick()
    
    if (!is.na(variable_delta[i])) {
      delta_value <- as.numeric(variable_delta[i])
      
      for (j in 1:ncol(tab_to_fill)) { 
        if(is.na(tab_to_fill[i,j])) { tab_to_fill[i,j] <- as.numeric(0) } 
        else { tab_to_fill[i,j] <- tab_to_fill[i,j] } 
        
        if (j %in% (2:(ncol(tab_to_fill)-1))) {
          class <- colnames(tab_to_fill[j])
          split <- flatten_chr(strsplit(class, "_to_")) %>% sub(pattern= ">_", replacement="", x=.) 
          min_class <- as.numeric (split[1])
          max_class <-  as.numeric(split[2])
          if (!is.na(delta_value) && delta_value > min_class && !is.na(delta_value) && delta_value <= max_class) { 
            tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) + 1 } 
          else { tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) }
          
        } else { 
          if (j %in% 1) {
            class <- colnames(tab_to_fill[j])
            split <- flatten_chr(strsplit(class, "<=_"))
            max_class <-  as.numeric(split[2])
            if (!is.na(delta_value) && delta_value <= max_class){
              tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) + 1 } 
            else { tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) }
            
          } else { 
            if (j %in% ncol(tab_to_fill)) {
              class <- colnames(tab_to_fill[j])
              split <- flatten_chr(strsplit(class, ">_"))
              min_class <- as.numeric(split[2])
              if (!is.na(delta_value) && delta_value > min_class) {
                tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) + 1 } 
              else { tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) }
            }      
          }
        }      
      }
    }
  }
  return(tab_to_fill)
}

### fuzzy_coding_discrete function
# For discrete traits
fuzzy_coding_discrete <- function(variable, separator) { 
  
  progressionBar <- progress_bar$new(format = "(:spin) [:bar] :percent [Elapsed time: :elapsedfull || Estimated time remaining: :eta]",
                                     total = nrow(data_to_traits),
                                     complete = "=",   # Completion bar character
                                     incomplete = "-", # Incomplete bar character
                                     current = ">",    # Current bar character
                                     clear = T,    # If TRUE, clears the bar when finish
                                     width = 100)      # Width of the progress bar
  
  for (i in 1:nrow(data_to_traits)) {
    progressionBar$tick()
    
    for (j in 1:ncol(tab_to_fill)) {
      x <- variable[i]
      
      if (!is.na(x)) {
        if(grepl(separator, x)) {
          x <- flatten_chr(strsplit(x, separator)) 
        } else { x <- x }
        
        for(n in 1:length(x)) {
          value <- as.character(x[n])
          
          if(is.na(tab_to_fill[i,j])) { tab_to_fill[i,j] <- as.numeric(0) } 
          else { tab_to_fill[i,j] <- tab_to_fill[i,j] } 
          if (value %in% colnames(tab_to_fill[j])) {
            tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) + 1
          } else { tab_to_fill[i,j] <- as.numeric(tab_to_fill[i,j]) }
        }
      }
    } 
  }
  return(tab_to_fill)
} 


####
#### 2/4 # DATAFRAME CONTAING ALL TRAITS AND ASSOCIATED INFORMATIONS -----------
####


### List of numerical trait
# Dataframe to be modified by the user if other class divisions are desired. 
df_traits <- data.frame(trait_name = c("gram_stain", 
                                       "cell_length", 
                                       "cell_width", 
                                       "cell_shape", 
                                       "motility", 
                                       "flagellum_arrangement",
                                       "pigmentation_production", 
                                       "colony_size", 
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
                                       "metabolite_utilization_kind", 
                                       "antibiotic_resistance_frequency",
                                       "energy_source",
                                       "electron_donnor",
                                       "carbon_source", 
                                       "isolation_source_tag_1", 
                                       "sample_type", 
                                       "pathogenicity", 
                                       "biosafety_level", 
                                       "gc_content",
                                       "rRNA16S_gene_copies",
                                       "estimated_genome_size")) %>% 
  mutate(type_of_trait = case_when(
    trait_name=="gram_stain" ~ "discrete",  
    trait_name=="cell_length" ~ "numerical",  
    trait_name=="cell_width" ~ "numerical",  
    trait_name=="cell_shape" ~ "discrete",  
    trait_name=="motility" ~ "discrete",  
    trait_name=="flagellum_arrangement" ~ "discrete", 
    trait_name=="pigmentation_production" ~ "discrete", 
    trait_name=="colony_size" ~ "numerical",  
    trait_name=="colony_color" ~ "discrete",  
    trait_name=="forms_multicellular_complex" ~ "discrete", 
    trait_name=="temperature_opt" ~ "numerical",  
    trait_name=="temperature_preference"~ "numerical",  
    trait_name=="temperature_range" ~ "numerical",  
    trait_name=="temperature_delta" ~ "numerical",  
    trait_name=="pH_opt" ~ "numerical",  
    trait_name=="pH_preference" ~ "numerical",  
    trait_name=="pH_range" ~ "numerical",  
    trait_name=="pH_delta" ~ "numerical",  
    trait_name=="spore_formation" ~ "discrete", 
    trait_name=="halophily_opt" ~ "numerical",  
    trait_name=="halophily_preference" ~ "numerical",  
    trait_name=="halophily_range" ~ "numerical", 
    trait_name=="halophily_delta" ~ "numerical",  
    trait_name=="oxygen_tolerance" ~ "discrete",  
    trait_name=="metabolite_utilization_kind" ~ "discrete",  
    trait_name=="antibiotic_resistance_frequency" ~ "numerical", 
    trait_name=="energy_source" ~ "discrete", 
    trait_name=="electron_donnor" ~ "discrete", 
    trait_name=="carbon_source" ~ "discrete",  
    trait_name=="isolation_source_tag_1" ~ "discrete",  
    trait_name=="sample_type" ~ "discrete",  
    trait_name=="pathogenicity" ~ "discrete",  
    trait_name=="biosafety_level" ~ "discrete", 
    trait_name=="gc_content" ~ "numerical",
    trait_name=="rRNA16S_gene_copies" ~ "numerical",
    trait_name=="estimated_genome_size" ~ "numerical"),
    
    
    trait_modalities = case_when(
      ### NUMERICAL TRAITS -----------------------------------------------------
      trait_name=="cell_length" ~ paste(
        paste0("<=_", 
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$cell_length_median), c(0.2), na.rm=T))), 
        paste0(">_",
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$cell_length_median), c(0.2), na.rm=T)),
               "_to_",
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$cell_length_median), c(0.5), na.rm=T))),
        paste0(">_",
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$cell_length_median), c(0.5), na.rm=T)),
               "_to_",
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$cell_length_median), c(0.8), na.rm=T))),
        paste0(">_", 
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$cell_length_median), c(0.8), na.rm=T))), sep = ";"),
      trait_name=="cell_width" ~ paste(
        paste0("<=_", 
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$cell_width_median), c(0.2), na.rm=T))), 
        paste0(">_",
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$cell_width_median), c(0.2), na.rm=T)),
               "_to_",
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$cell_width_median), c(0.5), na.rm=T))),
        paste0(">_",
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$cell_width_median), c(0.5), na.rm=T)),
               "_to_",
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$cell_width_median), c(0.8), na.rm=T))),
        paste0(">_", 
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$cell_width_median), c(0.8), na.rm=T))), sep = ";"),
      trait_name=="colony_size" ~ paste(
        paste0("<=_", 
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$colony_size_median), c(0.2), na.rm=T))),
        paste0(">_",
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$colony_size_median), c(0.2), na.rm=T)),
               "_to_",
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$colony_size_median), c(0.5), na.rm=T))),
        paste0(">_",
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$colony_size_median), c(0.5), na.rm=T)),
               "_to_",
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$colony_size_median), c(0.8), na.rm=T))),
        paste0(">_", 
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$colony_size_median), c(0.8), na.rm=T))), sep = ";"),
      trait_name=="temperature_opt" ~ "<=_10;>_10_to_22;>_22_to_32;>_32_to_42;>_42",
      trait_name=="temperature_preference" ~ "<=_15;15_to_30;30_to_45;>_45",
      trait_name=="temperature_range" ~ "<=_10;>_10_to_22;>_22_to_32;>_32_to_42;>_42",
      trait_name=="temperature_delta" ~ "<=_10;>_10_to_25;>_25_to_40;>_40",
      trait_name=="pH_opt" ~ "<=_5;>_5_to_6.5;>_6.5_to_7.5;>_7.5_to_8.5;>_8.5",
      trait_name=="pH_preference" ~ "<=_5;5_to_6.5;6.5_to_7.5;7.5_to_8.5;>_8.5",
      trait_name=="pH_range" ~ "<=_5;>_5_to_6.5;>_6.5_to_7.5;>_7.5_to_8.5;>_8.5",
      trait_name=="pH_delta" ~ "<=_1.5;>_1.5_to_3.5;>_3.5_to_5.5;>_5.5",
      trait_name=="halophily_opt" ~ "<=_1;>_1_to_4;>_4_to_8;>_8",
      trait_name=="halophily_preference" ~ "<=_1;1_to_5;5_to_10;>_10",
      trait_name=="halophily_range" ~ "<=_1;>_1_to_4;>_4_to_8;>_8",
      trait_name=="halophily_delta" ~ "<=_1;>_1_to_5;>_5_to_9;>_9",
      trait_name=="gc_content" ~ paste(
        paste0("<=_",
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$gc_content_median), c(0.2), na.rm=T))), 
        paste0(">_",
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$gc_content_median), c(0.2), na.rm=T)),
               "_to_",
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$gc_content_median), c(0.5), na.rm=T))),
        paste0(">_",
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$gc_content_median), c(0.5), na.rm=T)),
               "_to_",
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$gc_content_median), c(0.8), na.rm=T))),
        paste0(">_", 
               unname(
                 quantile(
                   as.numeric(
                     data_to_traits$gc_content_median), c(0.8), na.rm=T))),                                
        sep = ";"),
      trait_name=="antibiotic_resistance_frequency" ~ "<=_0.15;>_0.15_to_0.85;>_0.85",
      trait_name=="rRNA16S_gene_copies" ~ paste(
        paste0("<=_",
               unname(
                 quantile(
                   as.numeric(
                     rrnDB_dataset$rRNA16S_gene_copies_median), c(0.2), na.rm=T))), 
        paste0(">_",
               unname(
                 quantile(
                   as.numeric(
                     rrnDB_dataset$rRNA16S_gene_copies_median), c(0.2), na.rm=T)),
               "_to_",
               unname(
                 quantile(
                   as.numeric(
                     rrnDB_dataset$rRNA16S_gene_copies_median), c(0.5), na.rm=T))),
        paste0(">_",
               unname(
                 quantile(
                   as.numeric(
                     rrnDB_dataset$rRNA16S_gene_copies_median), c(0.5), na.rm=T)),
               "_to_",
               unname(
                 quantile(
                   as.numeric(
                     rrnDB_dataset$rRNA16S_gene_copies_median), c(0.8), na.rm=T))),
        paste0(">_", 
               unname(
                 quantile(
                   as.numeric(
                     rrnDB_dataset$rRNA16S_gene_copies_median), c(0.8), na.rm=T))),                                
        sep = ";"),
      trait_name=="estimated_genome_size" ~ paste(
        paste0("<=_",
               unname(
                 quantile(
                   as.numeric(
                     genomesize_R_dataset$estimated_genome_size_median), c(0.2), na.rm=T))), 
        paste0(">_",
               unname(
                 quantile(
                   as.numeric(
                     genomesize_R_dataset$estimated_genome_size_median), c(0.2), na.rm=T)),
               "_to_",
               unname(
                 quantile(
                   as.numeric(
                     genomesize_R_dataset$estimated_genome_size_median), c(0.5), na.rm=T))),
        paste0(">_",
               unname(
                 quantile(
                   as.numeric(
                     genomesize_R_dataset$estimated_genome_size_median), c(0.5), na.rm=T)),
               "_to_",
               unname(
                 quantile(
                   as.numeric(
                     genomesize_R_dataset$estimated_genome_size_median), c(0.8), na.rm=T))),
        paste0(">_", 
               unname(
                 quantile(
                   as.numeric(
                     genomesize_R_dataset$estimated_genome_size_median), c(0.8), na.rm=T))), sep = ";"),
      
      
      ### DISCRETE TRAITS ------------------------------------------------------
      trait_name=="gram_stain" ~ 
        paste(
          na.omit(
            unique(
              flatten_chr(
                strsplit(
                  unique(
                    data_to_traits$gram_stain), ";")))), collapse=";"), 
      trait_name=="cell_shape" ~ 
        paste(
          na.omit(
            unique(
              flatten_chr(
                strsplit(
                  unique(
                    data_to_traits$cell_shape), ";")))), collapse=";"),  
      trait_name=="motility" ~ 
        paste(
          na.omit(
            unique(
              flatten_chr(
                strsplit(
                  unique(
                    data_to_traits$motility), ";")))), collapse=";"),  
      trait_name=="flagellum_arrangement" ~ 
        paste(
          na.omit(
            unique(
              flatten_chr(
                strsplit(
                  unique(
                    data_to_traits$flagellum_arrangement), ";")))), collapse=";"), 
      trait_name=="pigmentation_production" ~ 
        paste(
          na.omit(
            unique(
              flatten_chr(
                strsplit(
                  unique(
                    data_to_traits$pigmentation_production), ";")))), collapse=";"),  
      trait_name=="colony_color" ~ 
        paste(
          na.omit(
            unique(
              flatten_chr(
                strsplit(
                  unique(
                    data_to_traits$colony_color), ";")))), collapse=";"),  
      trait_name=="forms_multicellular_complex" ~ 
        paste(
          na.omit(
            unique(
              flatten_chr(
                strsplit(
                  unique(
                    data_to_traits$forms_multicellular_complex), ";")))), collapse=";"),  
      trait_name=="spore_formation" ~ 
        paste(
          na.omit(
            unique(
              flatten_chr(
                strsplit(
                  unique(
                    data_to_traits$spore_formation), ";")))), collapse=";"), 
      trait_name=="oxygen_tolerance" ~ 
        paste(
          na.omit(
            unique(
              flatten_chr(
                strsplit(
                  unique(
                    data_to_traits$oxygen_tolerance), ";")))), collapse=";"),  
      trait_name=="metabolite_utilization_kind" ~ 
        paste(
          na.omit(
            unique(
              flatten_chr(
                strsplit(
                  unique(
                    data_to_traits$metabolite_utilization_kind), ";")))), collapse=";"),  
      trait_name=="energy_source" ~ 
        paste(
          na.omit(
            unique(
              flatten_chr(
                strsplit(
                  unique(
                    data_to_traits$energy_source), ";")))), collapse=";"), 
      trait_name=="electron_donnor" ~ 
        paste(
          na.omit(
            unique(
              flatten_chr(
                strsplit(
                  unique(
                    data_to_traits$electron_donnor), ";")))), collapse=";"), 
      trait_name=="carbon_source" ~ 
        paste(
          na.omit(
            unique(
              flatten_chr(
                strsplit(
                  unique(
                    data_to_traits$carbon_source), ";")))), collapse=";"), 
      trait_name=="isolation_source_tag_1" ~ 
        paste(
          na.omit(
            unique(
              flatten_chr(
                strsplit(
                  unique(
                    data_to_traits$isolation_source_tag_1), ";")))), collapse=";"), 
      trait_name=="sample_type" ~ 
        paste(
          na.omit(
            unique(
              flatten_chr(
                strsplit(
                  unique(
                    data_to_traits$sample_type), ";")))), collapse=";"), 
      trait_name=="pathogenicity" ~ 
        paste(
          na.omit(
            unique(
              flatten_chr(
                strsplit(
                  unique(
                    data_to_traits$pathogenicity), ";")))), collapse=";"), 
      trait_name=="biosafety_level" ~ 
        paste(
          na.omit(
            unique(
              flatten_chr(
                strsplit(
                  unique(
                    data_to_traits$biosafety_level), ";")))), collapse=";"),), 
    associated_variable = case_when(
      trait_name=="gram_stain" ~ "gram_stain",  
      trait_name=="cell_length" ~ "cell_length", 
      trait_name=="cell_width" ~ "cell_width", 
      trait_name=="cell_shape" ~ "cell_shape",  
      trait_name=="motility" ~ "motility",
      trait_name=="flagellum_arrangement" ~ "flagellum_arrangement",
      trait_name=="pigmentation_production" ~ "pigmentation_production", 
      trait_name=="colony_size" ~ "colony_size",  
      trait_name=="colony_color" ~ "colony_color", 
      trait_name=="forms_multicellular_complex" ~ "forms_multicellular_complex", 
      trait_name=="temperature_opt" ~ "temperature_opt", 
      trait_name=="temperature_preference" ~ "temperature_all", 
      trait_name=="temperature_range" ~ "temperature_min;temperature_max", 
      trait_name=="temperature_delta" ~ "temperature_delta", 
      trait_name=="pH_opt" ~ "pH_opt",
      trait_name=="pH_preference" ~ "pH_all", 
      trait_name=="pH_range" ~ "pH_min;pH_max", 
      trait_name=="pH_delta"~ "pH_delta", 
      trait_name=="spore_formation"  ~ "spore_formation",
      trait_name=="halophily_opt" ~ "halophily_opt", 
      trait_name=="halophily_preference" ~ "halophily_all", 
      trait_name=="halophily_range" ~ "halophily_min;halophily_max",
      trait_name=="halophily_delta" ~ "halophily_delta",
      trait_name=="oxygen_tolerance" ~ "oxygen_tolerance", 
      trait_name=="metabolite_utilization_kind" ~ "metabolite_utilization_kind", 
      trait_name=="antibiotic_resistance_frequency" ~ "antibiotic_resistance_frequency",
      trait_name=="energy_source" ~ "energy_source",
      trait_name=="electron_donnor" ~ "electron_donnor",
      trait_name=="carbon_source" ~ "carbon_source", 
      trait_name=="isolation_source_tag_1" ~ "isolation_source_tag_1", 
      trait_name=="sample_type" ~ "sample_type", 
      trait_name=="pathogenicity" ~ "pathogenicity", 
      trait_name=="biosafety_level" ~ "biosafety_level", 
      trait_name=="gc_content" ~ "gc_content",
      trait_name=="rRNA16S_gene_copies" ~ "rRNA16S_gene_copies",
      trait_name=="estimated_genome_size" ~ "estimated_genome_size"),
    range_separator = case_when(
      trait_name=="gram_stain" ~ NA,  
      trait_name=="cell_length" ~ "-", 
      trait_name=="cell_width" ~ "-", 
      trait_name=="cell_shape" ~ NA,  
      trait_name=="motility" ~ NA,
      trait_name=="flagellum_arrangement" ~ NA,
      trait_name=="pigmentation_production" ~ NA, 
      trait_name=="colony_size" ~ "-",  
      trait_name=="colony_color" ~ NA, 
      trait_name=="forms_multicellular_complex" ~ NA, 
      trait_name=="temperature_opt" ~ ":", 
      trait_name=="temperature_preference" ~ ":", 
      trait_name=="temperature_range" ~ ":", 
      trait_name=="temperature_delta" ~ ":", 
      trait_name=="pH_opt" ~ "-",
      trait_name=="pH_preference" ~ "-", 
      trait_name=="pH_range" ~ "-", 
      trait_name=="pH_delta"~ "-", 
      trait_name=="spore_formation"  ~ NA,
      trait_name=="halophily_opt" ~ "-", 
      trait_name=="halophily_preference" ~ "-", 
      trait_name=="halophily_range" ~ "-",
      trait_name=="halophily_delta" ~ "-",
      trait_name=="oxygen_tolerance" ~ NA, 
      trait_name=="metabolite_utilization_kind" ~ NA, 
      trait_name=="antibiotic_resistance_frequency" ~ "-",
      trait_name=="energy_source" ~ NA,
      trait_name=="electron_donnor" ~ NA,
      trait_name=="carbon_source" ~ NA, 
      trait_name=="isolation_source_tag_1" ~ NA, 
      trait_name=="sample_type" ~ NA, 
      trait_name=="pathogenicity" ~ NA, 
      trait_name=="biosafety_level" ~ NA, 
      trait_name=="gc_content" ~ "-",
      trait_name=="rRNA16S_gene_copies" ~ "-",
      trait_name=="estimated_genome_size" ~ "-"),
    reference_separator = case_when(
      trait_name=="gram_stain" ~ ";",  
      trait_name=="cell_length" ~ ";", 
      trait_name=="cell_width" ~ ";", 
      trait_name=="cell_shape" ~ ";",  
      trait_name=="motility" ~ ";",
      trait_name=="flagellum_arrangement" ~ ";",
      trait_name=="pigmentation_production" ~ ";", 
      trait_name=="colony_size" ~ ";",  
      trait_name=="colony_color" ~ ";", 
      trait_name=="forms_multicellular_complex" ~ ";", 
      trait_name=="temperature_opt" ~ ";", 
      trait_name=="temperature_preference" ~ ";", 
      trait_name=="temperature_range" ~ ";", 
      trait_name=="temperature_delta" ~ ";", 
      trait_name=="pH_opt" ~ ";",
      trait_name=="pH_preference" ~ ";", 
      trait_name=="pH_range" ~ ";", 
      trait_name=="pH_delta"~ ";", 
      trait_name=="spore_formation"  ~ ";",
      trait_name=="halophily_opt" ~ ";", 
      trait_name=="halophily_preference" ~ ";", 
      trait_name=="halophily_range" ~ ";",
      trait_name=="halophily_delta" ~ ";",
      trait_name=="oxygen_tolerance" ~ ";", 
      trait_name=="metabolite_utilization_kind" ~ ";", 
      trait_name=="antibiotic_resistance_frequency" ~ ";",
      trait_name=="energy_source" ~ ";",
      trait_name=="electron_donnor" ~ ";",
      trait_name=="carbon_source" ~ ";", 
      trait_name=="isolation_source_tag_1" ~ ";", 
      trait_name=="sample_type" ~ ";", 
      trait_name=="pathogenicity" ~ ";", 
      trait_name=="biosafety_level" ~ ";", 
      trait_name=="gc_content" ~ ";",
      trait_name=="rRNA16S_gene_copies" ~ ";",
      trait_name=="estimated_genome_size" ~ ";")) %>% 
  filter(trait_name %in% list_traits)


### Graphical visualization of data densities for numerical data ?
# Density plot are provided for all traits in OUTPUTS/DENSITY_PLOT folder if the
# user wants to see the data densities and the associated class subdivision.
# For each strain, median is calculated so that each strain weighs the same.
numerical_data <- c("cell_length_median",
                    "cell_width_median",
                    "colony_size_median",
                    "pH_opt_median",
                    "pH_delta",
                    "halophily_opt_median",
                    "halophily_delta",
                    "temperature_opt_median",
                    "temperature_delta",
                    "gc_content_median",
                    "rRNA16S_gene_copies_median",
                    "estimated_genome_size_median")

for (i in numerical_data) {
  
  data <- data_to_traits %>%
    select(BacDive_id, contains(numerical_data)) %>%
    mutate_at(vars(-("BacDive_id")), as.numeric) %>%
    pivot_longer(cols=-BacDive_id, names_to="Trait_name", values_to="Value") %>%
    filter(Trait_name==i) %>% 
    mutate(quantile_20=quantile((Value), c(0.2), na.rm=T),
           quantile_50=quantile((Value), c(0.5), na.rm=T),
           quantile_80=quantile((Value), c(0.8), na.rm=T))
  
  density_plot <- ggplot2::ggplot(data=data,
                                  aes(x=Value)) +
    geom_density(color="#1d3557") +
    geom_vline(aes(xintercept=quantile_20), linewidth=1.1, linetype="dashed", color="#577590") +
    annotate("text", x = I(0.1), y = I(0.8), label = paste0("q20=",unique(data$quantile_20)),  color="#577590") +
    geom_vline(aes(xintercept=quantile_50), linewidth=1.1, linetype="dashed", color="#577590") +
    annotate("text", x = I(0.1), y = I(0.7), label = paste0("q50=",unique(data$quantile_50)),  color="#577590") +
    geom_vline(aes(xintercept=quantile_80), linewidth=1.1, linetype="dashed", color="#577590") +
    annotate("text", x = I(0.1), y = I(0.6), label = paste0("q80=",unique(data$quantile_80)),  color="#577590") +
    scale_x_log10() +
    annotation_logticks(sides='b') +
    labs(title=paste0(i), x="Value", y="Strain density") +
    theme_bw()
  suppressWarnings(print(density_plot))
  assign(value=density_plot, x=paste0(i,"_density_plot"))
  suppressWarnings(ggsave(filename=paste0("OUTPUTS/DENSITY_PLOT/",i,"_density_plot.tiff"), 
                          plot=density_plot,
                          width=6, height=4))
}


### Graphical visualization of data densities for discrete data ?
# Density plot are provided for all traits in OUTPUTS/DENSITY_PLOT folder if the
# user wants to see the data densities and the associated class subdivision.
discrete_data <- subset(df_traits, type_of_trait=="discrete")$trait_name

for (i in discrete_data) {
  
  data <- data_to_traits %>%
    select(BacDive_id, contains(discrete_data)) %>%
    pivot_longer(cols=-BacDive_id, names_to="Trait_name", values_to="Value") %>%
    filter(Trait_name==i) %>% 
    separate_wider_delim(Value, delim=";", names_sep="_", too_few="align_start") %>% 
    pivot_longer(cols=-c(BacDive_id, Trait_name),
                 names_to="Record", values_to="Trait_modality") %>% 
    filter(case_when(
      Record=="Value_1"  ~ T,
      Record!="Value_1" & !is.na(Trait_modality) ~ TRUE,
      TRUE ~ FALSE)) %>% 
    select(-Record) %>% 
    distinct() %>% 
    mutate(Trait_modality=if_else(is.na(Trait_modality), 
                                  true="NA", 
                                  false=Trait_modality)) %>% 
    group_by(Trait_modality) %>%
    summarize(Strain_density = n())
  
  density_plot <- ggplot2::ggplot(data=data,
                                  aes(x=Trait_modality, y=Strain_density)) +
    geom_bar(stat="identity", position="dodge", fill="#1d3557") +
    geom_text(aes(label=Strain_density), vjust=-1, color="#577590") + 
    scale_y_log10(expand = expansion(mult = .15)) +
    annotation_logticks(sides='l') +
    labs(title=paste0(i), x="Class", y="Strain density") +
    theme_bw() + 
    theme(axis.text.x = element_text(angle=45, vjust=1, hjust=1))
  suppressWarnings(print(density_plot))
  assign(value=density_plot, x=paste0(i,"_density_plot"))
  suppressWarnings(ggsave(filename=paste0("OUTPUTS/DENSITY_PLOT/",i,"_density_plot.tiff"), 
                          plot=density_plot,
                          width=6, height=4))
}



####
#### 3/4 # FROM NUMERICAL DATA TO NUMERICAL TRAITS -----------------------------
####


### Loop of fuzzy coding for numerical data
# For each numerical traits, creation of an empty dataframe (tab_to_fill) that is 
# filled by class assignment :
# "1" if the cell value is in the described class (i.e., modality). 
# "0" if the value is not in the described class.
# "NA" if no information is present for the strain. The class are determined by using 
# quantiles of medians calculated for each strains or by using threshold that makes biological 
# sense after data density checking.
list_numerical_traits <- subset(df_traits, type_of_trait=="numerical")$trait_name
n_iter = 0

for(ft in list_numerical_traits) {
  n_iter = n_iter +1
  message(paste("Script #3: Fuzzy coding of ", ft, " (numerical trait ", n_iter, "/", length(list_numerical_traits), ")", sep = ""))
  
  associated_variable <- unique(flatten_chr(strsplit((df_traits %>% filter(trait_name==ft))$associated_variable, ";")))
  range_separator <- (df_traits %>% filter(trait_name==ft))$range_separator
  reference_separator <- (df_traits %>% filter(trait_name==ft))$reference_separator
  query <- data_to_traits %>% select(BacDive_id, paste0(associated_variable)) %>% na.omit()
  tab_to_fill <- as.data.frame(matrix(NA, 
                                      nrow=nrow(query), 
                                      ncol=str_count((df_traits %>% filter(trait_name==ft))$trait_modalities, ";") + 1)) %>% 
    set_names(unlist(strsplit((df_traits %>% filter(trait_name==ft))$trait_modalities, ";")))
  rownames(tab_to_fill) <- query$BacDive_id
  
  if(str_detect(string=ft, pattern="_range")) { 
    tab_to_fill <- fuzzy_coding_numerical_range(variable_min=query[[paste0(associated_variable[1])]], 
                                                variable_max=query[[paste0(associated_variable[2])]]) %>% 
      rename_with(~paste0(ft, "_", .x)) %>% 
      rownames_to_column("BacDive_id") }
  
  if(str_detect(string=ft, pattern="_delta")) { 
    tab_to_fill <- fuzzy_coding_numerical_delta(variable=query[[paste0(associated_variable)]]) %>% 
      rename_with(~paste0(ft, "_", .x)) %>% 
      rownames_to_column("BacDive_id") }
  
  if(!str_detect(string=ft, pattern="_range") & !str_detect(string=ft, pattern="_delta")) { 
    tab_to_fill <- fuzzy_coding_numerical(variable=query[[paste0(associated_variable)]], 
                                          reference_separator=reference_separator, 
                                          range_separator=range_separator) %>% 
      rename_with(~paste0(ft, "_", .x)) %>% 
      rownames_to_column("BacDive_id") }
  
  assign(value=tab_to_fill, x=paste0(ft,"_fuzzy"))
  write.csv2(tab_to_fill, paste0("OUTPUTS/PER_TRAIT/", ft,"_fuzzy.csv"), row.names=F) 
  rm(list=c("query","tab_to_fill")) }


### For temperature_preference, pH_preference and halophily_preference, re-import 
# of the csv to modify colnames. This step is facultative in order to have more 
# accessible colnames and not just numerical classes as for the other temperature/pH/halophily 
# traits. This step is skipped if the user changed the trait_modalities in df_traits.
tryCatch(
  temperature_preference <- read.csv2("OUTPUTS/PER_TRAIT/temperature_preference_fuzzy.csv", check.names=F) %>% 
    rename("temperature_preference_psychrophilic"="temperature_preference_<=_15",
           "temperature_preference_psychrotrophic"="temperature_preference_15_to_30",
           "temperature_preference_mesophilic"="temperature_preference_30_to_45",
           "temperature_preference_thermophilic"="temperature_preference_>_45") %>% 
    write.csv2("OUTPUTS/PER_TRAIT/temperature_preference_fuzzy.csv", row.names=F), error=function(e){})
tryCatch(
  pH_preference <- read.csv2("OUTPUTS/PER_TRAIT/pH_preference_fuzzy.csv", check.names=F) %>% 
    rename("pH_preference_acidophile"="pH_preference_<=_5",
           "pH_preference_acido-neutrophile"="pH_preference_5_to_6.5",
           "pH_preference_neutrophile"="pH_preference_6.5_to_7.5",
           "pH_preference_alkalino-neutrophile"="pH_preference_7.5_to_8.5",
           "pH_preference_alkalino-alkaliphile"="pH_preference_>_8.5") %>% 
    write.csv2("OUTPUTS/PER_TRAIT/pH_preference_fuzzy.csv", row.names=F), error=function(e){})
tryCatch(
  halophily_preference <- read.csv2("OUTPUTS/PER_TRAIT/halophily_preference_fuzzy.csv", check.names=F) %>% 
    rename("halophily_preference_non-halophilic"="halophily_preference_<=_1",
           "halophily_preference_weakly"="halophily_preference_1_to_5",
           "halophily_preference_moderate"="halophily_preference_5_to_10",
           "halophily_preference_extreme"="halophily_preference_>_10") %>% 
    write.csv2("OUTPUTS/PER_TRAIT/halophily_preference_fuzzy.csv", row.names=F), error=function(e){})


####
#### 4/4 # FROM DISCRETE DATA TO DISCRETE TRAITS ----------------------------------
####


# For each categorical traits : creation of an empty dataframe (tab_to_fill) that is 
# filled by class assignment. In the case of discrete traits, no customized action is 
# required. A loop does the formatting and fuzzy coding :
# "1" if the cell value is in the described class. 
# "0" if the value is not in the described class.
# "NA" if no value is present for the strain.


### Loop for fuzzy coding of discrete traits
list_discrete_traits <- subset(df_traits, type_of_trait=="discrete")$trait_name
n_iter = 0

for(ft in list_discrete_traits) { 
  n_iter = n_iter + 1 
  message(paste("Script #3: Fuzzy coding of ", ft, " (discrete trait ", n_iter, "/", length(list_discrete_traits), ")", sep = ""))
  
  associated_variable <- (df_traits %>% filter(trait_name==ft))$associated_variable
  separator <- (df_traits %>% filter(trait_name==ft))$reference_separator
  query <- data_to_traits %>% select(BacDive_id, paste0(associated_variable)) %>% na.omit()
  unique_class <- unique(flatten_chr(strsplit((df_traits %>% filter(trait_name==ft))$trait_modalities, ";")))
  tab_to_fill <- as.data.frame(matrix(NA, nrow=nrow(query), ncol=length(unique_class)))
  colnames(tab_to_fill) <- unique_class
  rownames(tab_to_fill) <- query$BacDive_id
  tab_to_fill$"NA" <- NULL
  
  tab_to_fill <- fuzzy_coding_discrete(query[[paste0(associated_variable)]], 
                                       separator=separator) %>% 
    rename_with(~paste0(ft,"_", .x)) %>% 
    rownames_to_column("BacDive_id")
  write.csv2(tab_to_fill, paste0("OUTPUTS/PER_TRAIT/", ft,"_fuzzy.csv"), row.names=F) }

