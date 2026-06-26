
### Project           : BactoTraits, a trait database for exploring functional diversity of bacterial communities
### Author(s)         : Vincent Laderriere, Philippe Usseglio-Polatera, Florence Maunoury-Danger, Aurélie Cébron
### Date              : 01/2026
### Article DOI       : https://doi.org/10.1038/s41597-026-06652-2
### Requirements      : R version 4.5.2
### Step              : #5, taxonomical inference using csv user input, "taxonomy_user_data.csv"
### Related inputs    : BACTOTRAITS_DATASET.csv; taxonomy_user_data.csv (user file)
### Related outputs   : DATA_TRAITS_PER_OTU.csv; USER_AFFILIATION_SUMMARY.csv; USER_AFFILIATION_SUMMARY_PLOT.tiff


### Setup
message("Script #5: Setup")
rm(list=ls()[ls() %not_in% c("start_time","%not_in%","lib.localisation")])
library(tidyverse)
library(conflicted)
library(progress)
conflict_prefer_all(winner = "dplyr")


### Generic functions
`%not_in%` <- Negate(`%in%`)


####
#### 1/2 # TAXONOMIC INFERENCE OF BACTOTRAITS USING USER'S OTU TABLE -----------
####


# From the OTU file, this script match average modalities of each trait for each OTU based on taxonomy.
# From genus to phylum successively.


### List of traits
# Do you want all the coded traits in your final database ? 
# Here, we choose to withdraw the five following potential traits because they were coded despite 
# a lack of data or because if we are not sure we did code them concisely and correctly :
# "colony_size", "metabolite_utilization_kind", "isolation_source_tag_1", "sample_type" and "pathogenicity".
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


### Import of trait database
bactotraits_database <- read.csv2("OUTPUTS/BACTOTRAITS_DATASET.csv", 
                                  na=c("NaN","NA", "", " "), 
                                  stringsAsFactors=F, 
                                  check.names=F,
                                  colClasses=c(BacDive_id="character")) %>% 
  mutate_if(is.integer, as.numeric) %>% 
  mutate(across(c(BacDive_id:Species), ~ as.character(.)))

unique_taxonomic_affiliation <- unique(c(bactotraits_database$Phylum, 
                                         bactotraits_database$Class, 
                                         bactotraits_database$Order, 
                                         bactotraits_database$Family, 
                                         bactotraits_database$Genus))


### Import of OTU file
taxonomy_table <- read.csv2("INPUTS/PS_Filt/tax_table_BactoTraits_format.csv", na=c("NaN","NA",""," ")) %>% 
  select(ASV_name, Phylum, Class, Order, Family, Genus, Species) %>%  
  distinct() %>% 
  select(-Species)


### Taxonomy level matching between OTU file and trait database
# The loop considered unmatched taxonomic affiliation using other specific strings 
# than "NA" such as "unknown", "unclassified", "unidentified" or "uncultured". 
# The input file or the following code has to be modified if user input use different 
# denomination of unmatch.

# Empty dataframe to receive results
OTU_research <- as.data.frame(matrix(NA, nrow = nrow(taxonomy_table), ncol = 3)) %>% 
  set_names(c("Taxonomic_affiliation", "Taxonomic_match_level", "ASV_name")) %>% 
  mutate(across(everything(), as.character)) 

progressionBar <- progress_bar$new(format = "(:spin) [:bar] :percent [Elapsed time: :elapsedfull || Estimated time remaining: :eta]",
                                   total = nrow(taxonomy_table),
                                   complete = "=",   # Completion bar character
                                   incomplete = "-", # Incomplete bar character
                                   current = ">",    # Current bar character
                                   clear = T,        # If TRUE, clears the bar when finish
                                   width = 120)      # Width of the progress bar

message("Script #5: Search for the most accurate taxonomic level for each OTU/ASV")
for(i in 1:nrow(taxonomy_table)) {
  progressionBar$tick()
  
  if(!is.na(taxonomy_table[i,2]) && 
     !str_detect(taxonomy_table[i,2],"Unknown") && 
     !str_detect(taxonomy_table[i,2],"unknown") && 
     !str_detect(taxonomy_table[i,2],"Unidentified") && 
     !str_detect(taxonomy_table[i,2],"unidentified") && 
     !str_detect(taxonomy_table[i,2],"Uncultured") && 
     !str_detect(taxonomy_table[i,2],"uncultured") && 
     !str_detect(taxonomy_table[i,2],"Candidatus") && 
     !str_detect(taxonomy_table[i,2],"candidatus") && 
     !str_detect(taxonomy_table[i,2],"Unclassified") && 
     !str_detect(taxonomy_table[i,2],"unclassified")) {
    for(j in ncol(taxonomy_table):2) { 
      if(!is.na(taxonomy_table[i,j]) && 
         !str_detect(taxonomy_table[i,j],"Unknown") && 
         !str_detect(taxonomy_table[i,j],"unknown") && 
         !str_detect(taxonomy_table[i,j],"Unidentified") && 
         !str_detect(taxonomy_table[i,j],"unidentified") && 
         !str_detect(taxonomy_table[i,j],"Uncultured") && 
         !str_detect(taxonomy_table[i,j],"uncultured") && 
         !str_detect(taxonomy_table[i,j],"Unclassified") && 
         !str_detect(taxonomy_table[i,j],"unclassified") && 
         !str_detect(taxonomy_table[i,j],"Candidatus") && 
         !str_detect(taxonomy_table[i,j],"candidatus") && 
         taxonomy_table[i,j] %in% unique_taxonomic_affiliation) {
        OTU_research[i,"Taxonomic_affiliation"] <- taxonomy_table[i,j]
        OTU_research[i,"Taxonomic_match_level"] <- as.character(colnames((taxonomy_table[j])))
        if(nrow(OTU_research) > 0) { break }
        else { OTU_research[i,"Taxonomic_affiliation"]  <- NA
        OTU_research[i,"Taxonomic_match_level"]  <- NA 
        }
      }
    }
  }
  OTU_research[i,"OTU_name"] <- taxonomy_table$ASV_name[i]
}


### Assign modality averages for each trait to each OTU based on the taxonomy
tab_to_fill <- NULL

progressionBar <- progress_bar$new(format = "(:spin) [:bar] :percent [Elapsed time: :elapsedfull || Estimated time remaining: :eta]",
                                   total = nrow(OTU_research),
                                   complete = "=",   # Completion bar character
                                   incomplete = "-", # Incomplete bar character
                                   current = ">",    # Current bar character
                                   clear = T,    # If TRUE, clears the bar when finish
                                   width = 120)      # Width of the progress bar

message("Script #5: Taxonomic affiliation between traits database and updated taxonomy table of OTU/ASV")
for (i in 1:nrow(OTU_research)) {
  progressionBar$tick()
  frequence_traits <- NULL
  
  for (j in match("Genus",names(bactotraits_database)):match("Phylum",names(bactotraits_database))) { 
    data <- bactotraits_database[which(bactotraits_database[,j] == OTU_research$Taxonomic_affiliation[i]),]
    if (nrow(data) > 0) { break } }
  
  if (!is_null(data)) {
    query <- data[,((match("Species",names(bactotraits_database))+1):ncol(data))] %>% 
      summarise_all(sum, na.rm = T)
    
    for (k in list_traits) { 
      freq <- query[grep(paste0(k), colnames(query))]
      freq <- freq/rowSums(freq)
      if(nrow(freq)>0) { frequence_traits <- bind_cols(frequence_traits, freq) } }
    
    tab_to_fill <- bind_rows(tab_to_fill, frequence_traits) 
  } else { tab_to_fill[i,] <- NA } }


### Binding the OTU data with the traits data
data_traits_per_otu <- bind_cols(OTU_research, tab_to_fill) %>% 
  mutate_all(~replace(., is.nan(.), NA))


### Save
write.csv2(data_traits_per_otu, "OUTPUTS/PS_Filt/DATA_TRAITS_PER_OTU.csv", row.names=F)


####
#### 2/2 # c ---------------------
####


### User summary as a csv file
# This summary refers to the percentage of OTU/ASVs given by the user with information 
# (non NA) for each coded trait. The next columns show the percentage of OTU/ASVs given 
# by the user which are identified to the different taxonomic matching levels and 
# considering also the unaffiliated ones within the percentage given in the first column.


message("Script #5: Summary (USER_AFFILIATION_SUMMARY.csv and .tiff in OUTPUTS folder)")
taxonomic_level <- c("Phylum", "Class", "Order", "Family", "Genus", "Unaffiliated")
list_traits <- unlist(list_traits)

{
  position_vector <- NULL; n_modalities_per_trait <- NULL
  for(ft in list_traits) {
    n_modalities_per_trait <- c(n_modalities_per_trait, 
                                sum(startsWith(names(data_traits_per_otu), ft))) }
  for(ft in 1:length(n_modalities_per_trait)) { 
    sum <- sum(n_modalities_per_trait[1:ft]) - 1
    position_vector <- c(position_vector,sum) }
  
  user_affiliation_summary <- data_traits_per_otu %>% 
    select(starts_with(list_traits)) %>% 
    summarise(across(everything(), ~ 
                       (nrow(data_traits_per_otu) - sum(is.na(.x))) / nrow(data_traits_per_otu) * 100)) %>% 
    select(all_of(position_vector)) %>% 
    set_names(list_traits) %>% 
    t() %>% 
    as.data.frame() %>% 
    set_names("Total_filling_percentage") %>% 
    rownames_to_column("Trait_name") %>% 
    mutate(Phylum=NA,
           Class=NA,
           Order=NA,
           Family=NA,
           Genus=NA,
           Unaffiliated=NA)
  
  n_iter = 0
  for(ft in list_traits) { 
    n_iter = n_iter + 1 
    for(j in taxonomic_level) { 
      n_OTU_level <- NULL
      trait_percentage_level <- NULL
      
      query <- data_traits_per_otu %>% 
        mutate(Taxonomic_match_level=if_else(is.na(Taxonomic_match_level), "Unaffiliated", Taxonomic_match_level)) %>% 
        select(Taxonomic_match_level, starts_with(ft)) %>% 
        select(1,2)
      
      if(j=="Unaffiliated") { n_OTU_level <- sum(is.na(query[2])) } else { 
        n_OTU_level <- sum(!is.na(subset(query, Taxonomic_match_level==j)[2])) }
      
      trait_percentage_level <- as.numeric(n_OTU_level / nrow(query) * 100)
      user_affiliation_summary[n_iter,j] <- trait_percentage_level
      
    } 
  }
} 

write.csv2(user_affiliation_summary, "OUTPUTS/PS_Filt/USER_AFFILIATION_SUMMARY.csv", row.names=F)


### Plot version of user_affiliation_summary object saved in OUTPUTS folder
USER_AFFILIATION_SUMMARY_PLOT <- ggplot(data=user_affiliation_summary %>% 
                                          select(-Total_filling_percentage) %>% 
                                          pivot_longer(cols=-Trait_name, names_to="Taxonomic_level", values_to="Value") %>% 
                                          mutate(Taxonomic_level=factor(Taxonomic_level, levels=taxonomic_level),
                                                 Trait_name=factor(Trait_name, levels=list_traits)),
                                        aes(x=Trait_name, y=Value, fill=Taxonomic_level)) +
  geom_bar(stat="identity", position="stack", color="black") +
  scale_fill_manual(values=c("#D55E00","#009E73","#0072B2","#E67F00","#56B4E9","lightgrey")) +
  labs(title="Percentage of OTU/ASVs given by the user with information (non NA) for each coded trait",
       x="Traits", y="Proportion of strains (%)",
       fill="Taxonomic match level") + 
  theme_bw() + 
  theme(axis.text.x = element_text(angle=45, vjust=1, hjust=1),
        legend.position="right") 

suppressWarnings(print(USER_AFFILIATION_SUMMARY_PLOT))
suppressWarnings(ggsave(filename=paste0("OUTPUTS/PS_Filt/USER_AFFILIATION_SUMMARY_PLOT.tiff"), 
                        plot=USER_AFFILIATION_SUMMARY_PLOT,
                        width=10, height=6))

