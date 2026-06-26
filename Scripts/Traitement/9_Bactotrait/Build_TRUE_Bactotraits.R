data_traits_otu <- read.csv2("OUTPUTS/PS_Filt/DATA_TRAITS_PER_OTU.csv")
  
head(data_traits_otu)

library(dplyr)

traits_simple <- data_traits_otu %>%
  
  transmute(
    
    # -------------------------
    # Colonnes taxonomiques
    # -------------------------
    Taxonomic_affiliation,
    Taxonomic_match_level,
    OTU_name,
    
    # -------------------------
    # GRAM (+)
    # -------------------------
    Gram_positive = gram_stain_positive,
    
    # -------------------------
    # Cell size (+)
    # -------------------------
    Cell_length =
      cell_length_._1.3_to_2 +
      cell_length_._2,
    
    Cell_width =
      cell_width_._0.5_to_0.7 +
      cell_width_._0.7,
    
    # -------------------------
    # Cell shape (rod)
    # -------------------------
    Cell_shape_rod =
      cell_shape_rod.shaped,
    
    # -------------------------
    # Motility (yes)
    # -------------------------
    Motility = motility_yes,
    
    # -------------------------
    # Pigment (yes)
    # -------------------------
    Pigment = pigmentation_production_yes,
    
    # -------------------------
    # Temperature preference (chaud)
    # -------------------------
    Temperature_pref =
      temperature_preference_mesophilic +
      temperature_preference_thermophilic,
    
    # -------------------------
    # pH preference (Acide)
    # -------------------------
    PH_pref =
      (pH_preference_alkalino.alkaliphile +
      pH_preference_alkalino.neutrophile +
      pH_preference_neutrophile),
    
    # -------------------------
    # Spore formation (yes)
    # -------------------------
    Spore = spore_formation_yes,
    
    # -------------------------
    # Halophily (yes)
    # -------------------------
    Halophily =
      halophily_preference_weakly +
      halophily_preference_moderate +
      halophily_preference_extreme,
    
    # -------------------------
    # Oxygen tolerance (Aerobie)
    # -------------------------
    Oxygen =
      oxygen_tolerance_facultative +
      oxygen_tolerance_aerobe,
    
    # -------------------------
    # Energy source (chemotroph vs phototroph)
    # -------------------------
    Energy_source = energy_source_chemotroph,
    
    # -------------------------
    # Electron donor (organotroph vs lithotroph)
    # -------------------------
    Electron_donor = electron_donnor_organotroph,
    
    # -------------------------
    # Carbon source (heterotroph vs autotroph)
    # -------------------------
    Carbon_source = carbon_source_heterotroph
  )

write.csv2(
  traits_simple,
  "OUTPUTS/PS_Filt/DATA_TRAITS_PER_OTU_TRUE.csv",
  row.names = FALSE,
  na = "NA"
)

