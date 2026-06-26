#!/bin/bash
#SBATCH --job-name=NO_Demultiplex_1_Preprocessing_Cleanning
#SBATCH --mem=8G
#SBATCH --cpus-per-task=8
#SBATCH --time=24:00:00
#SBATCH --partition=normal
#SBATCH --output=/beegfs/home/adrouet/Stage_Lehna/MicroLones_Git/Scripts/ASV/1_Preprocessing/1_Preprocessing_NoDem_Cleanning.out
#SBATCH --error=/beegfs/home/adrouet/Stage_Lehna/MicroLones_Git/Scripts/ASV/1_Preprocessing/1_Preprocessing_NoDem_Cleanning.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=arthur.drouet@etu.univ-lyon1.fr

set -euo pipefail

#### PRETRAITEMENT PIPELINE ####
# Date :   20/01/2026
# Lieu :   Laboratoire LEHNA
# Projet : RHONECO
# Cadre :  Stage_M2
# Auteur : Arthur DROUET
# Titre :  Preprocess Script

# Steps of Preprocessing :
# 1. Paths and working directory
# 2. Tag & Primer
# 3. FastQC Brutes
# 4. MultiQC Brutes
# 5. Loops Demultiplex
# 6. Loops RemovePrimer
# 7. Number of reads
# 8. FastQC
# 9. MultiQC

#####################################
###### CutAdapt version : 3.5  ######
###### FastQC version : 0.11.9 ######
###### MultiQC version : 1.33  ######
#####################################

### 1. Paths and working directory ####
echo "1. Paths and working directory"

WORKDIR="/beegfs/data/adrouet/Stage_Lehna/MicroLones_Git"

INDIR="$WORKDIR/Data/Raw_Data/Data_Clean"
# Data = Raw data
# Data_Clean = remove Undetermined
# Data_Toy = petit jeu de donnée pour les tests
# no_UDI_V2 = mauvais demultiplexage
# Undetermined = fichier Undetermined

OUTDIR="$WORKDIR/Results/ASV/No_Demultiplex/1_Preprocessing"
#OUTDIR="$WORKDIR/Results/ASV/Demultiplex/1_Preprocessing"


LOGDIR="$OUTDIR/logs"

FASTQCBDIR="$OUTDIR/FastQC_Brute"
MULTIQCBDIR="$OUTDIR/MultiQC_Brute"

DEMULTIPLEXDIR="$OUTDIR/Demultiplex"
REMOVEPRIMERDIR="$OUTDIR/RemovePrimer"
COUNTDIR="$OUTDIR/NumberReads"
REJECTDIR="$OUTDIR/Rejected"

FASTQCDIR="$OUTDIR/FastQC"
MULTIQCDIR="$OUTDIR/MultiQC"

mkdir -p "$OUTDIR" "$LOGDIR" "$REMOVEPRIMERDIR" "$COUNTDIR" "$FASTQCDIR" "$MULTIQCDIR" "$FASTQCBDIR" "$MULTIQCBDIR" "$DEMULTIPLEXDIR" "$REJECTDIR"

CUTADAPT_SIF="$WORKDIR/Env/cutadapt_3.5.sif"
FASTQC_SIF="$WORKDIR/Env/fastqc_0.11.9.sif"
MULTIQC_SIF="$WORKDIR/Env/multiqc_v1.33.sif"

# Fonction counts
count_pairs_gz () {
  if [ -s "$1" ]; then
    zcat "$1" | awk 'END{print NR/4}'
  else
    echo 0
  fi
}

### 2. Tag & Primer ####
echo "2. Tag & Primer"

#Tag
TAG_A_R1="CAACAGTG"
TAG_A_R2="CAACAGTG"
TAG_B_R1="TGCGAATG"
TAG_B_R2="TGCGAATG"
TAG_C_R1="AAGGCATG"
TAG_C_R2="AAGGCATG"

: << 'SKIP'
TAG_A_R1="N{1}CAACAGTG"
TAG_A_R2="N{3}CAACAGTG"
TAG_B_R1="N{2}TGCGAATG"
TAG_B_R2="N{1}TGCGAATG"
TAG_C_R1="N{3}AAGGCATG"
TAG_C_R2="N{2}AAGGCATG"
SKIP

# Primer (F19-R20)
FORWARD_PRIMER="GTGYCAGCMGCCGCGGTAA"
REVERSE_PRIMER="CCGYCWATTYMTTTRAGTTT"

### 3. FastQC Brute ####
echo "3. FastQC Brute"

if [ ! -f "$LOGDIR/FastQC_Brute.log" ]
  then
  apptainer exec --bind /beegfs:/beegfs "$FASTQC_SIF" \
  fastqc \
    -t 8 \
    -o "$FASTQCBDIR" \
    "$INDIR"/*R1_001.fastq.gz \
    > "$LOGDIR/FastQC_R1_Brute.log" 2>&1

  apptainer exec --bind /beegfs:/beegfs "$FASTQC_SIF" \
  fastqc \
    -t 8 \
    -o "$FASTQCBDIR" \
    "$INDIR"/*R2_001.fastq.gz \
    > "$LOGDIR/FastQC_R2_Brute.log" 2>&1
  fi

rm -f $FASTQCBDIR/Undetermined_*

### 4. MultiQC Brute ####
echo "4. MultiQC Brute"

if [ ! -f "$MULTIQCBDIR/multiqc_report.html" ]
  then

  apptainer exec --bind /beegfs:/beegfs "$MULTIQC_SIF" \
  multiqc \
    "$FASTQCBDIR" \
    -o "$MULTIQCBDIR" \
  > "$LOGDIR/MultiQC_Brute.log" 2>&1
  fi


: << 'SKIP'

### 5. Loops Demultiplex (ABC chain + UNASSIGNED) #### "Loops_ChainABC"
echo "5. Loops Demultiplex (ABC chain + UNASSIGNED)"

mkdir -p "$DEMULTIPLEXDIR/_chain_tmp"

for R1 in "$INDIR"/*_R1_001.fastq.gz; do
  SAMPLE="$(basename "$R1")"
  SAMPLE="${SAMPLE%_R1_001.fastq.gz}"
  R2="$INDIR/${SAMPLE}_R2_001.fastq.gz"
  [ -f "$R2" ] || { echo "[WARN] Missing R2 for $SAMPLE"; continue; }

  echo "== Sample: $SAMPLE =="

  # Init TMP = RAW
  cp -f "$R1" "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_R1.fastq.gz"
  cp -f "$R2" "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_R2.fastq.gz"

  # Reset outputs
  rm -f "$DEMULTIPLEXDIR/${SAMPLE}_A_R1.fastq.gz" "$DEMULTIPLEXDIR/${SAMPLE}_A_R2.fastq.gz"
  rm -f "$DEMULTIPLEXDIR/${SAMPLE}_B_R1.fastq.gz" "$DEMULTIPLEXDIR/${SAMPLE}_B_R2.fastq.gz"
  rm -f "$DEMULTIPLEXDIR/${SAMPLE}_C_R1.fastq.gz" "$DEMULTIPLEXDIR/${SAMPLE}_C_R2.fastq.gz"

  # TAG A
  apptainer exec --bind /beegfs:/beegfs "$CUTADAPT_SIF" \
    cutadapt \
      -j 8 \
      -e 0 \
      -g "$TAG_A_R1" \
      -G "$TAG_A_R2" \
      -o "$DEMULTIPLEXDIR/${SAMPLE}_A_R1.fastq.gz" \
      -p "$DEMULTIPLEXDIR/${SAMPLE}_A_R2.fastq.gz" \
      --untrimmed-output "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_NEXT_R1.fastq.gz" \
      --untrimmed-paired-output "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_NEXT_R2.fastq.gz" \
      "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_R1.fastq.gz" \
      "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_R2.fastq.gz" \
    >> "$LOGDIR/${SAMPLE}_A.log" 2>&1

  mv -f "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_NEXT_R1.fastq.gz" "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_R1.fastq.gz"
  mv -f "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_NEXT_R2.fastq.gz" "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_R2.fastq.gz"

  # TAG B
  apptainer exec --bind /beegfs:/beegfs "$CUTADAPT_SIF" \
    cutadapt \
      -j 8 \
      -e 0 \
      -g "$TAG_B_R1" \
      -G "$TAG_B_R2" \
      -o "$DEMULTIPLEXDIR/${SAMPLE}_B_R1.fastq.gz" \
      -p "$DEMULTIPLEXDIR/${SAMPLE}_B_R2.fastq.gz" \
      --untrimmed-output "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_NEXT_R1.fastq.gz" \
      --untrimmed-paired-output "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_NEXT_R2.fastq.gz" \
      "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_R1.fastq.gz" \
      "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_R2.fastq.gz" \
    >> "$LOGDIR/${SAMPLE}_B.log" 2>&1

  mv -f "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_NEXT_R1.fastq.gz" "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_R1.fastq.gz"
  mv -f "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_NEXT_R2.fastq.gz" "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_R2.fastq.gz"

  # TAG C
  apptainer exec --bind /beegfs:/beegfs "$CUTADAPT_SIF" \
    cutadapt \
      -j 8 \
      -e 0 \
      -g "$TAG_C_R1" \
      -G "$TAG_C_R2" \
      -o "$DEMULTIPLEXDIR/${SAMPLE}_C_R1.fastq.gz" \
      -p "$DEMULTIPLEXDIR/${SAMPLE}_C_R2.fastq.gz" \
      --untrimmed-output "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_NEXT_R1.fastq.gz" \
      --untrimmed-paired-output "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_NEXT_R2.fastq.gz" \
      "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_R1.fastq.gz" \
      "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_R2.fastq.gz" \
    >> "$LOGDIR/${SAMPLE}_C.log" 2>&1

  mv -f "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_NEXT_R1.fastq.gz" "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_R1.fastq.gz"
  mv -f "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_NEXT_R2.fastq.gz" "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_R2.fastq.gz"

  # UNASSIGNED (remaining after C)
  mkdir -p "$REJECTDIR/${SAMPLE}_UNASSIGNED"
  cp -f "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_R1.fastq.gz" "$REJECTDIR/${SAMPLE}_UNASSIGNED/${SAMPLE}_UNASSIGNED_R1.fastq.gz"
  cp -f "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_R2.fastq.gz" "$REJECTDIR/${SAMPLE}_UNASSIGNED/${SAMPLE}_UNASSIGNED_R2.fastq.gz"

  # optional cleanup TMP for this sample (keeps only UNASSIGNED copy)
  rm -f "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_R1.fastq.gz" "$DEMULTIPLEXDIR/_chain_tmp/${SAMPLE}_TMP_R2.fastq.gz"
done

### 6. Loops RemovePrimer (after demultiplex) ####
echo "6. Loops RemovePrimer"

for R1 in "$DEMULTIPLEXDIR"/*_R1.fastq.gz; do
  BN=$(basename "$R1")
  SAMPLE="${BN%_R1.fastq.gz}"
  R2="$DEMULTIPLEXDIR/${SAMPLE}_R2.fastq.gz"

    if [ ! -f "$REMOVEPRIMERDIR/${SAMPLE}_R2_RemovePrimer.fastq.gz" ]
    then
    echo "Remove Primer: $SAMPLE"
    apptainer exec --bind /beegfs:/beegfs "$CUTADAPT_SIF" \
    cutadapt \
    -j 8 \
    -e 2 \
    -g "^$FORWARD_PRIMER" \
    -G "^$REVERSE_PRIMER" \
    --discard-untrimmed \
    -o "$REMOVEPRIMERDIR/${SAMPLE}_R1_RemovePrimer.fastq.gz" \
    -p "$REMOVEPRIMERDIR/${SAMPLE}_R2_RemovePrimer.fastq.gz" \
    "$R1" "$R2" \
    >> "$LOGDIR/RemovePrimer.log" 2>&1
    fi
done

SKIP


### 6. Loops RemovePrimer (no demultiplex) ####
echo "6. Loops RemovePrimer"

for R1 in "$INDIR"/*_R1_001.fastq.gz; do
  BN=$(basename "$R1")
  SAMPLE="${BN%_R1_001.fastq.gz}"
  R2="$INDIR/${SAMPLE}_R2_001.fastq.gz"

    if [ ! -f "$REMOVEPRIMERDIR/${SAMPLE}_R2_RemovePrimer.fastq.gz" ]
    then
    echo "Remove Primer: $SAMPLE"
    apptainer exec --bind /beegfs:/beegfs "$CUTADAPT_SIF" \
    cutadapt \
    -j 8 \
    -e 2 \
    -g "$FORWARD_PRIMER" \
    -G "$REVERSE_PRIMER" \
    --discard-untrimmed \
    -o "$REMOVEPRIMERDIR/${SAMPLE}_R1_RemovePrimer.fastq.gz" \
    -p "$REMOVEPRIMERDIR/${SAMPLE}_R2_RemovePrimer.fastq.gz" \
    "$R1" "$R2" \
    >> "$LOGDIR/RemovePrimer.log" 2>&1
    fi
done

####################################################################################
# INFO CUTADAPT : (https://cutadapt.readthedocs.io/en/stable/)
#
# N{X} : permet d'ajouter des nucléotides ambigue (N), {X} pour dire le nombre de N à ajouter 
# ^ :  permet de spécifié qu'on cherche uniquement au debut de la séquence
# "-a" ou "-g" pour donner l'amorce Forward
# "-A" ou "-G" pour donner l'amorce Reverse
#
# Pour Demultiplex on est tres stringeant, aucune erreur est accepté (-e 0)
# Pour RemovePrimer on est l'est moins, on accepte 2 erreurs / 19n = ~10% (-e 2)
####################################################################################

### 7. Number of reads ####
echo "7. Number of reads"

COUNTFILE="$COUNTDIR/NumberReads.tsv"
SUMMARYFILE="$COUNTDIR/Reads_Summary.tsv"

echo -e "Stage\tSample\tR1_reads\tR2_reads" > "$COUNTFILE"

# Raw
for R1 in "$INDIR"/*_R1_001.fastq.gz; do
  SAMPLE="$(basename "$R1")"
  SAMPLE="${SAMPLE%_R1_001.fastq.gz}"
  R2="$INDIR/${SAMPLE}_R2_001.fastq.gz"
  [ -f "$R2" ] || continue
  echo -e "Raw\t${SAMPLE}\t$(count_pairs_gz "$R1")\t$(count_pairs_gz "$R2")" >> "$COUNTFILE"
done

# A/B/C
for TAG in A B C; do
  for R1 in "$DEMULTIPLEXDIR"/*_"${TAG}"_R1.fastq.gz; do
    [ -e "$R1" ] || break
    SAMPLE="$(basename "$R1")"
    SAMPLE="${SAMPLE%_${TAG}_R1.fastq.gz}"
    R2="$DEMULTIPLEXDIR/${SAMPLE}_${TAG}_R2.fastq.gz"
    echo -e "Demultiplex_${TAG}\t${SAMPLE}\t$(count_pairs_gz "$R1")\t$(count_pairs_gz "$R2")" >> "$COUNTFILE"
  done
done

# UNASSIGNED
for R1 in "$REJECTDIR"/*_UNASSIGNED/*_UNASSIGNED_R1.fastq.gz; do
  [ -e "$R1" ] || break
  BASE="$(basename "$R1")"
  SAMPLE="${BASE%_UNASSIGNED_R1.fastq.gz}"
  R2="$(dirname "$R1")/${SAMPLE}_UNASSIGNED_R2.fastq.gz"
  echo -e "Unassigned\t${SAMPLE}\t$(count_pairs_gz "$R1")\t$(count_pairs_gz "$R2")" >> "$COUNTFILE"
done

# RemovePrimer
for R1 in "$REMOVEPRIMERDIR"/*_R1_RemovePrimer.fastq.gz; do
  [ -e "$R1" ] || break
  BASE="$(basename "$R1")"
  SAMPLE="${BASE%_R1_RemovePrimer.fastq.gz}"
  R2="$REMOVEPRIMERDIR/${SAMPLE}_R2_RemovePrimer.fastq.gz"
  echo -e "RemovePrimer\t${SAMPLE}\t$(count_pairs_gz "$R1")\t$(count_pairs_gz "$R2")" >> "$COUNTFILE"
done

# Global totals per stage
echo -e "Stage\tTotal_R1\tTotal_R2" > "$SUMMARYFILE"
for STAGE in Raw Demultiplex_A Demultiplex_B Demultiplex_C Unassigned RemovePrimer; do
  SUM_R1=$(awk -F'\t' -v s="$STAGE" '$1==s {sum+=$3} END{print sum+0}' "$COUNTFILE")
  SUM_R2=$(awk -F'\t' -v s="$STAGE" '$1==s {sum+=$4} END{print sum+0}' "$COUNTFILE")
  echo -e "${STAGE}\t${SUM_R1}\t${SUM_R2}" >> "$SUMMARYFILE"
done

### 8. FastQC ####
echo "8. FastQC"

if [ ! -f "$LOGDIR/FastQC.log" ]
  then
  apptainer exec --bind /beegfs:/beegfs "$FASTQC_SIF" \
  fastqc \
    -t 8 \
    -o "$FASTQCDIR" \
    "$REMOVEPRIMERDIR"/*_RemovePrimer.fastq.gz \
    > "$LOGDIR/FastQC.log" 2>&1
  fi

### 9. MultiQC ####
echo "9. MultiQC"

if [ ! -f "$MULTIQCDIR/multiqc_report.html" ]
  then
  apptainer exec --bind /beegfs:/beegfs "$MULTIQC_SIF" \
  multiqc \
    "$FASTQCDIR" \
    -o "$MULTIQCDIR" \
  > "$LOGDIR/MultiQC.log" 2>&1
  fi

  