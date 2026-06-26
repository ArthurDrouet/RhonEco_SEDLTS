
### Project           : BactoTraits, a trait database for exploring functional diversity of bacterial communities
### Author(s)         : Vincent Laderriere, Philippe Usseglio-Polatera, Florence Maunoury-Danger, Aurélie Cébron
### Date              : 01/2026
### Article DOI       : https://doi.org/10.1038/s41597-026-06652-2
### Requirements      : R version 4.5.2
### Step              : #2, download of the last updated taxonomy using SILVA as well as download of
###                   rrnDB and genomesizeR to add rRNA16S_gene_copies and estimated_genome_size traits 
###                   respectively
### Related inputs    : bacdive_data_formatted.csv
### Related outputs   : bacdive_taxonomy_upd.csv


### Setup
message("Script #2: Setup")
rm(list=ls()[ls() %not_in% c("start_time","%not_in%","lib.localisation")])
#library(tidyverse)
#library(readr)
#library(conflicted)
#library(progress)
#library(seqinr)
#library(R.utils)
#library(genomesizeR)
#conflict_prefer_all(winner = "dplyr")


### Generic functions
`%not_in%` <- Negate(`%in%`)


####
#### 1/3 # UPDATING THE TAXONOMY FROM BACDIVE USING SILVA WEBSITE --------------
####


# In order to take into account any recent changes to the taxonomy, we used the SILVA
# database. See the following URL for more details :
# https://www.arb-silva.de/
# https://academic.oup.com/nar/article/41/D1/D590/1069277


### Import of the last version of silva (v138.2)
# File in a gz format, use of gunzip function for decompressing the file.
# SILVA v138.2 (ssu) :  https://www.arb-silva.de/archive/release_138.2/Exports with
# SILVA_138.2_SSURef_tax_silva.fasta.gz file.
# URL : https://www.arb-silva.de/fileadmin/silva_databases/release_138.2/Exports/SILVA_138.2_SSURef_tax_silva.fasta.gz
tryCatch({
  if(!file.exists(file="INPUTS/SILVA_138.2_SSURef_tax_silva.fasta")) {
    # Attempt to download the file
    download.file(url="https://www.arb-silva.de/fileadmin/silva_databases/release_138.2/Exports/SILVA_138.2_SSURef_tax_silva.fasta.gz", 
                  destfile="INPUTS/SILVA_138.2_SSURef_tax_silva.fasta.gz", 
                  method="curl",
                  quiet=T)
    filename <- list.files(path="INPUTS/", pattern="SSURef_tax_silva.fasta")
    gunzip(paste0("INPUTS/", filename), remove=F, overwrite=T) } },
  error = function(e) {
    # If error: print an error message
    message("Error downloading the file")
  })

SILVA <- read.fasta(file="INPUTS/SILVA_138.2_SSURef_tax_silva.fasta", 
                    as.string=T, 
                    forceDNAtolower=F)

# Separation of the taxonomy column in order to have one variable per identification level.
#test = read.delim(text=unlist(getAnnot(SILVA)), sep=";", header=F) 
SILVA_tax_ssu <- unlist(getAnnot(SILVA)) %>% 
  as.data.frame() %>%
  set_names("V1") %>% 
  separate(col=V1, sep=" ", into=c("rdna16s_accession", "taxonomy"), extra="merge") %>% 
  filter(grepl("Bacteria", taxonomy)) %>% 
  separate(col=taxonomy, sep=";", into=c("domain", 
                                         "phylum", 
                                         "class", 
                                         "order", 
                                         "family", 
                                         "genus", 
                                         "species", 
                                         "additional_info"), extra="merge") %>% 
  mutate(rdna16s_accession=str_replace(string=rdna16s_accession, pattern=">", replacement="")) %>% 
  separate_wider_delim(rdna16s_accession, delim=".", 
                       names=c("rdna16s_accession","sequence_location","sequence_length"), 
                       too_few="align_start") %>% 
  distinct()


### Import of bacdive_data_formatted.csv (script #1) to compile a list of accession number
bacdive_data_formatted <- read.csv2("INPUTS/BACDIVE_DATA_FORMATTED.csv",
                                    na=c("NaN","NA",""," "), 
                                    stringsAsFactors=F, 
                                    check.names=F,
                                    colClasses=c(BacDive_id="character"))

bacdive_taxonomy <- bacdive_data_formatted %>% 
  select(BacDive_id:species) %>%
  separate_wider_delim(rdna16s_accession, delim="|", names_sep="_", too_few="align_start") %>% 
  pivot_longer(cols=-c(BacDive_id,  
                       ncbi_tax_id, 
                       ncbi_associated_level,
                       domain, 
                       phylum, 
                       class, 
                       order, 
                       family, 
                       genus, 
                       species),
               names_to="rdna16s_sequence", values_to="rdna16s_accession") %>% 
  filter(!is.na(rdna16s_accession) | rdna16s_sequence=="rdna16s_accession_1") %>% 
  select(-rdna16s_sequence) %>% 
  mutate(rdna16s_accession=str_replace(rdna16s_accession, pattern=">", replacement="")) %>% 
  distinct()


### Remove SILVA object for saving memory
rm(SILVA)
gc()


### Creation of an empty dataframe to collect the new taxonomy
bacdive_silva_updated <- as.data.frame(matrix(NA, nrow=nrow(bacdive_taxonomy), ncol=8)) %>% 
  set_names("Taxonomy_upd_method",
            "rRDNA16S_accession",
            "Phylum", 
            "Class", 
            "Order", 
            "Family", 
            "Genus", 
            "Species") %>% 
  mutate(BacDive_id=as.character(bacdive_taxonomy$BacDive_id),
         NCBI_tax_id=as.character(bacdive_taxonomy$ncbi_tax_id),
         NCBI_associated_level=as.character(bacdive_taxonomy$ncbi_associated_level)) %>% 
  relocate(BacDive_id, 
           NCBI_tax_id, 
           NCBI_associated_level, 
           rRDNA16S_accession, 
           Taxonomy_upd_method)


### Rebuilds the tree in a new csv with the upgraded taxonomy
# The update includes three possibilities, listed in order of accuracy:
# 1) Based on the accession number of the 16S rDNA sequence
# 2) If no match is found in step 1), the update attempts to use textual 
# recognition of the genus name
# 3) If steps 1) and 2) have not succeeded, the default BacDive taxonomy 
# is used (LSPN-based taxonomy).
progressionBar <- progress_bar$new(format = "(:spin) [:bar] :percent [Elapsed time: :elapsedfull || Estimated time remaining: :eta]",
                                   total = nrow(bacdive_taxonomy),
                                   complete = "=",   # Completion bar character
                                   incomplete = "-", # Incomplete bar character
                                   current = ">",    # Current bar character
                                   clear = T,        # If TRUE, clears the bar when finish
                                   width = 120)      # Width of the progress bar

# LOOP
message("Script #2: Updating the taxonomy from BacDive using SILVA data")
for (i in 1:nrow(bacdive_taxonomy)) {
  
  progressionBar$tick()
  silva_filtered <- NULL
  accession_n <- bacdive_taxonomy$rdna16s_accession[i]
  genus_n <- bacdive_taxonomy$genus[i]
  
  if(!is.na(accession_n)) {
    silva_filtered <- SILVA_tax_ssu %>% 
      filter(rdna16s_accession == accession_n) %>% 
      distinct()
    
    if(!is.null(silva_filtered) | dim(silva_filtered)[1]>0 && 
       accession_n == silva_filtered$rdna16s_accession[1]) {
      bacdive_silva_updated[i, "Taxonomy_upd_method"] <- "silva accession"
      bacdive_silva_updated[i, "rRDNA16S_accession"] <- accession_n 
      bacdive_silva_updated[i, "Phylum"] <- silva_filtered$phylum[1]
      bacdive_silva_updated[i, "Class"] <- silva_filtered$class[1]
      bacdive_silva_updated[i, "Order"] <- silva_filtered$order[1]
      bacdive_silva_updated[i, "Family"] <- silva_filtered$family[1]
      bacdive_silva_updated[i, "Genus"] <- silva_filtered$genus[1]
      bacdive_silva_updated[i, "Species"] <- bacdive_taxonomy$species[i]
    }
  }
  if(is.null(silva_filtered) | dim(silva_filtered)[1]==0 && !is.na(genus_n)) {
    silva_filtered <- SILVA_tax_ssu %>% 
      filter(genus == genus_n) %>% 
      select(phylum:genus) %>% 
      distinct()
    
    if(dim(silva_filtered)[1]>0 && genus_n == silva_filtered$genus[1]) {
      bacdive_silva_updated[i, "Taxonomy_upd_method"] <- "silva genus"
      bacdive_silva_updated[i, "rRDNA16S_accession"] <- accession_n
      bacdive_silva_updated[i, "Phylum"] <- silva_filtered$phylum[1]
      bacdive_silva_updated[i, "Class"] <- silva_filtered$class[1]
      bacdive_silva_updated[i, "Order"] <- silva_filtered$order[1]
      bacdive_silva_updated[i, "Family"] <- silva_filtered$family[1]
      bacdive_silva_updated[i, "Genus"] <- genus_n
      bacdive_silva_updated[i, "Species"] <- bacdive_taxonomy$species[i]
    }
  }
  if(is.na(genus_n) | is.null(silva_filtered) | dim(silva_filtered)[1]==0) {
    bacdive_silva_updated[i, "Taxonomy_upd_method"] <- "default bacdive"
    bacdive_silva_updated[i, "rRDNA16S_accession"] <- accession_n 
    bacdive_silva_updated[i, "Phylum"] <- bacdive_taxonomy$phylum[i]
    bacdive_silva_updated[i, "Class"] <- bacdive_taxonomy$class[i]
    bacdive_silva_updated[i, "Order"] <- bacdive_taxonomy$order[i]
    bacdive_silva_updated[i, "Family"] <- bacdive_taxonomy$family[i]
    bacdive_silva_updated[i, "Genus"] <- genus_n
    bacdive_silva_updated[i, "Species"] <- bacdive_taxonomy$species[i]
  }
}


### Formatting to have one line per BacDive id
# Because the taxonomy update step can be performed in several ways (accession number, 
# genus name, or reset the BacDive taxonomy if no match is found in silva), the dataframe 
# is thus formatted to have only one bacdive ID per line, retaining only the most 
# precise taxonomy method (silva accession > silva genus > default bacdive).
# Taxonomy_upd_method variable returns the method used.
# multiple_tax_match variable is set in order to identify bacDive IDs for which 
# multiple taxonomic trees are possible.
bacdive_silva_updated <- bacdive_silva_updated %>% 
  filter(!if_all(c("rRDNA16S_accession":"Species"), is.na)) %>% 
  group_by(BacDive_id) %>% 
  mutate(n_method=n_distinct(Taxonomy_upd_method)) %>%
  filter(case_when(
    n_method == 1  ~ T,
    n_method > 1 & 
      Taxonomy_upd_method %in% "silva accession" ~ TRUE,
    n_method > 1 & 
      any(Taxonomy_upd_method %not_in% c("silva accession")) & 
      Taxonomy_upd_method %in% "silva accession" ~ TRUE,
    TRUE ~ FALSE)) %>% 
  select(-n_method) %>% 
  group_by(BacDive_id) %>% 
  mutate(across(rRDNA16S_accession, \(x) paste(unique(na.omit(x)), collapse="|")),
         across(where(is.character), ~na_if(., ""))) %>% 
  ungroup() %>% 
  relocate(BacDive_id) %>% 
  group_by(BacDive_id, Phylum, Class, Order, Family, Genus, Species) %>% 
  mutate(n_row=n()) %>% 
  distinct() %>% 
  group_by(BacDive_id) %>% 
  mutate(multiple_tax_match=n()) %>% 
  filter(case_when(
    multiple_tax_match == 1  ~ T,
    multiple_tax_match > 1 & 
      n_row==max(n_row) ~ TRUE,
    TRUE ~ FALSE)) %>% 
  select(-n_row) %>% 
  select(-multiple_tax_match) %>% 
  distinct()


### In case of multiple taxonomy tree for a same BacDive id :
# There are cases where multiple taxonomies are detected via the accession number.
# In these cases, the basic BacDive taxonomy is restored.
multiple_tax_match_problem <- bacdive_silva_updated %>% 
  group_by(BacDive_id) %>% 
  mutate(multiple_tax_match=n()) %>% 
  ungroup() %>% 
  filter(multiple_tax_match>1)

for (i in 1:nrow(multiple_tax_match_problem)) {
  bacdive_filtered <- bacdive_taxonomy %>% 
    filter(BacDive_id == multiple_tax_match_problem$BacDive_id[i]) %>% 
    distinct()
  multiple_tax_match_problem[i, "Taxonomy_upd_method"] <- "default bacdive"
  multiple_tax_match_problem[i, "Phylum"] <- bacdive_filtered$phylum[1]
  multiple_tax_match_problem[i, "Class"] <- bacdive_filtered$class[1]
  multiple_tax_match_problem[i, "Order"] <- bacdive_filtered$order[1]
  multiple_tax_match_problem[i, "Family"] <- bacdive_filtered$family[1]
  multiple_tax_match_problem[i, "Genus"] <- bacdive_filtered$genus[1]
  multiple_tax_match_problem[i, "Species"] <- bacdive_filtered$species[1]
}


### Restoring BacDive taxonomy (LSPN based)
bacdive_silva_updated <- bacdive_silva_updated %>% 
  filter(BacDive_id %not_in% multiple_tax_match_problem$BacDive_id) %>% 
  bind_rows(multiple_tax_match_problem %>% 
              select(-multiple_tax_match) %>% 
              distinct()) %>% 
  ungroup() %>% 
  distinct() %>% 
  relocate(BacDive_id) #%>% group_by(BacDive_id) %>% add_count() # To test whether errors remain with n


### Save in a csv file
write.csv2(bacdive_silva_updated, "INPUTS/BACDIVE_SILVA_UPDATED.csv", row.names=F)


### Cleaning memory
rm(list=ls()[ls() %not_in% c("start_time","%not_in%","lib.localisation")])
gc()


####
#### 2/3 # IMPORT OF 16S rRNA GENE COPY NUMBERS FROM rrnDB DATABASE ------------
####


# In order to estimate the 16S rRNA gene copy numbers of the strain informed in BacDive, 
# we used the last version of rrnDB dataset.
# See the following URL for more details :
# https://rrndb.umms.med.umich.edu/
# https://pubmed.ncbi.nlm.nih.gov/25414355/


### Import of the BacDive taxonomy updated with SILVA database
bacdive_silva_updated <- read.csv2("INPUTS/BACDIVE_SILVA_UPDATED.csv", 
                                   check.names=F,
                                   colClasses=c(BacDive_id="character")) %>% 
  separate_wider_delim(NCBI_tax_id, delim="|", names_sep="_", too_few="align_start") %>% 
  pivot_longer(cols=c(contains("NCBI_tax_id")),
               names_to="NCBI_tax_id_synonyms", values_to="NCBI_tax_id") %>% 
  filter(!is.na(NCBI_tax_id)) %>% 
  select(-NCBI_tax_id_synonyms) %>% 
  distinct()


### Import of the last version of rrnDB dataset (v5.10)
# File in a zip format, use of unzip function for decompressing the file.
# rrnDB v5.10 :  https://rrndb.umms.med.umich.edu/downloads/ with
# rrnDB-5.10.tsv.zip file.
tryCatch({
  if(!file.exists(file="INPUTS/rrnDB-5.10.tsv")) {
    # Attempt to download the file
    download.file(url="https://rrndb.umms.med.umich.edu/downloads/rrnDB-5.10.tsv.zip", 
                  destfile="INPUTS/rrnDB-5.10.tsv.zip", 
                  method="curl",
                  quiet=T) 
    filename <- list.files(path="INPUTS/", pattern="rrnDB")
    unzip(paste0("INPUTS/", filename), exdir="INPUTS/", overwrite=T) } },
  error = function(e) {
    # If error: print an error message
    message("Error downloading the file")
  })


### Inference between the two datasets based on NCBI_tax_id
rrnDB_16S_rRNA_results <- read_tsv("INPUTS/rrnDB-5.10.tsv",
                                   show_col_types=F, 
                                   col_names=F) %>% 
  as.data.frame() %>% 
  set_names(.[.$X1 == "Data source record id",]) %>% 
  slice(-1) %>% 
  rename("NCBI_tax_id"="NCBI tax id", "rRNA16S_gene_copies"="16S gene count") %>% 
  select(NCBI_tax_id, rRNA16S_gene_copies) %>% 
  filter(!is.na(rRNA16S_gene_copies)) %>% 
  distinct() %>% 
  group_by(NCBI_tax_id) %>% 
  summarise(across(rRNA16S_gene_copies, \(x) paste(na.omit(x), collapse=";"))) %>% 
  ungroup() %>% 
  distinct() %>%
  mutate(NCBI_tax_id=as.character(NCBI_tax_id)) %>% 
  inner_join(bacdive_silva_updated, by="NCBI_tax_id", relationship="many-to-many") %>% 
  group_by(BacDive_id) %>% 
  mutate(across(NCBI_tax_id, \(x) paste(unique(na.omit(x)), collapse="|")),
         across(rRNA16S_gene_copies, \(x) paste(na.omit(x), collapse=";")),
         across(where(is.character), ~na_if(., ""))) %>% 
  distinct() %>% 
  group_by(BacDive_id) %>% 
  mutate(rRNA16S_gene_copies_median=if_else(condition=str_detect(rRNA16S_gene_copies, ";"), 
                                            true=median(as.numeric(flatten_chr(strsplit(rRNA16S_gene_copies,";"))), 
                                                        na.rm=T), 
                                            false=as.numeric(rRNA16S_gene_copies)),
         rRNA16S_gene_copies_median=round(rRNA16S_gene_copies_median, digits=0)) %>%
  ungroup() %>% 
  distinct() %>% 
  relocate(BacDive_id)


### Save
write.csv2(rrnDB_16S_rRNA_results, "INPUTS/rrnDB_dataset.csv", row.names=F)


### Cleaning memory
rm(list=ls()[ls() %not_in% c("start_time","%not_in%","lib.localisation")])
gc()


####
#### 3/3 # GENOME SIZE PREDICTION USING genomesizeR PACKAGE -------------------- 
####


# In order to estimate the genome size of the strain informed in BacDive, we used the 
# genomesizeR R package. See the following URL for more details :
# https://doi.org/10.1101/2024.09.08.611926 
# https://github.com/ScionResearch/genomesizeR
# Note that git software is a prerequisite in order to use the "install_github" function
# for the dowload of the genomesizeR archive dataset via the following code :


### Check if genomesizeR dataset file "genomesizeRdata_v1.0.3.tar.gz" already exist 
#in INPUTS folder. If not, download it as indicated on genomesizeR web page.
tryCatch({
  if(!file.exists(file="INPUTS/genomesizeRdata_v1.0.3.tar")) {
    # Attempt to download the file
    remotes::install_github("inbo/inborutils")
    inborutils::download_zenodo("10.5281/zenodo.13733183", path="INPUTS/") 
    filename <- list.files(path="INPUTS/", pattern="genomesizeRdata")
    gunzip(paste0("INPUTS/",filename), remove=F, overwrite=T) } },
  error = function(e) {
    # If error: print an error message
    message("Error downloading the file")
  })


### Import of the BacDive taxonomy updated with SILVA database
bacdive_silva_updated <- read.csv2("INPUTS/BACDIVE_SILVA_UPDATED.csv", 
                                   check.names=F,
                                   colClasses=c(BacDive_id="character")) %>% 
  separate_wider_delim(NCBI_tax_id, delim="|", names_sep="_", too_few="align_start") %>% 
  pivot_longer(cols=c(contains("NCBI_tax_id")),
               names_to="NCBI_tax_id_synonyms", values_to="NCBI_tax_id") %>% 
  filter(!is.na(NCBI_tax_id)) %>% 
  select(-NCBI_tax_id_synonyms) %>% 
  distinct()


### Use the updated via SILVA NCBI tax id for inference of genome size by using the
# estimate_genome_size function of genomesizeR package
# Because several NCBI tax id may correspond to the same BacDive id, the median 
# genome size is then calculated.
genomesize_R_query <- estimate_genome_size(queries=bacdive_silva_updated, 
                                             refdata_path="INPUTS/genomesizeRdata_v1.0.3.tar", 
                                             format = "dataframe",
                                             match_column="NCBI_tax_id", 
                                             output_format="input", 
                                             method = "bayesian",
                                             ci_threshold = 0.3,
                                             n_cores = "half")


### Save in order to skip the step because of its time consuming if necessary
write.csv2(genomesize_R_query, "INPUTS/genomesize_R_query_v1.0.3.csv", row.names=F)


### Formatting
# To skip the genomesizeR calculation step, you can modify the first line of formatting by :
# genomesize_R_query <- read.csv2("INPUTS/genomesize_R_query_v1.0.3.csv", check.names=F) %>% 
genomesize_R_results <- genomesize_R_query %>% 
  as.data.frame() %>% 
  mutate(NCBI_tax_id=as.character(NCBI_tax_id),
         estimated_genome_size=as.numeric(estimated_genome_size),
         estimated_genome_size=estimated_genome_size*10^-6, ### Transform pb to Mega pb
         estimated_genome_size=round(estimated_genome_size, digits=3)) %>% 
  filter(genome_size_estimation_status=="OK") %>% 
  select(NCBI_tax_id, estimated_genome_size) %>%
  distinct() %>% 
  inner_join(bacdive_silva_updated, by="NCBI_tax_id", relationship="many-to-many") %>% 
  group_by(BacDive_id) %>% 
  mutate(across(c(NCBI_tax_id), \(x) paste(unique(na.omit(x)), collapse="|")),
         across(c(estimated_genome_size), \(x) paste(na.omit(x), collapse=";"))) %>%
  ungroup() %>% 
  distinct() %>% 
  mutate_all(na_if,"") %>% 
  rowwise() %>% 
  mutate(estimated_genome_size_median=if_else(condition=str_detect(estimated_genome_size, ";"), 
                                              true=median(as.numeric(flatten_chr(strsplit(estimated_genome_size,";"))), 
                                                          na.rm=T), 
                                              false=as.numeric(estimated_genome_size))) %>% 
  ungroup() %>% 
  distinct() %>% 
  relocate(BacDive_id)


### Save
write.csv2(genomesize_R_results, "INPUTS/genomesize_R_dataset.csv", row.names=F)


### Cleaning memory
rm(list=ls()[ls() %not_in% c("start_time","%not_in%","lib.localisation")])
gc()

