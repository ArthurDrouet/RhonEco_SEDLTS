#!/bin/bash
#SBATCH --job-name=VSEARCH_CLUSTER_90_99
#SBATCH --partition=normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=10:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=arthur.drouet@etu.univ-lyon1.fr

set -euo pipefail

#### VSEARCH clustering ####
# Date : 09/02/2026
# Lieu : Laboratoire LEHNA
# Projet : RHONECO-SEDLTS
# Cadre : Stage_M2
# Auteur : Arthur DROUET
# Titre : VSEARCH clustering 90-99% + OTU table + LULU match list (NO PLOT)

# Steps of Clustering :
# 1. Paths and checks
# 2. Loop clustering thresholds (90 -> 99)
#    2.1 Clustering (cluster_fast) -> centroids + .uc
#    2.2 Mapping ASV -> OTU (OTU = centroid ASV ID)
#    2.3 OTU table (samples x OTU) built with awk (sum within clusters)
#    2.4 LULU match list built on OTU centroids (query target id)
# 3. Summary table for plotting outside the cluster

# Inputs (DADA2 outputs) :
# - ASV.fasta
# - SeqTable_NoChim_ASVID.tsv

# Outputs (per threshold) :
# - .../Vsearch_Cluster/VsearchCluster_ID90/...
# - .../Vsearch_Cluster/VsearchCluster_ID91/...
# - ...
# - .../Vsearch_Cluster/VsearchCluster_ID99/...

# Summary for plotting :
# - .../Vsearch_Cluster/summary_clustering.tsv


######################################
######  VSEARCH : apptainer SIF  #####
######  Table collapse : awk     #####
######################################

### 1. Paths and environment ####
echo "1. Paths and environment"

ROOT="/beegfs/data/adrouet/Stage_Lehna/MicroLones_Git"

WORKDIR="$ROOT/Results/ASV"
PROCESS_DIR="$WORKDIR/No_Demultiplex"

INPUT="$PROCESS_DIR/2_ProcessingASV/Dada2/Output"

CLUSTER_ROOT="$PROCESS_DIR/4_Clustering/Vsearch"
LOGDIR="$CLUSTER_ROOT/Log"
mkdir -p "$CLUSTER_ROOT" "$LOGDIR"


FASTA_ASV="$INPUT/ASV.fasta"
SEQTAB_ASV="$INPUT/SeqTable_NoChim_ASVID.tsv"


VSEARCH_SIF="$ROOT/Env/vsearch_latest.sif"

# Match list for LULU (built on OTU centroids)
MATCH_ID="0.84"
QCOV="0.90"
MAXHITS="10"

# Clustering thresholds
CLUSTER_LIST=(90 91 92 93 94 95 96 97 98 99)

SUMMARY="$CLUSTER_ROOT/summary_clustering.tsv"
echo -e "ID\tNb_centroids(OTU)\tNb_map_lines\tMatch_lines" > "$SUMMARY"

echo "PROCESS_DIR  : $PROCESS_DIR"
echo "INPUT        : $INPUT"
echo "CLUSTER_ROOT : $CLUSTER_ROOT"
echo "FASTA_ASV    : $FASTA_ASV"
echo "SEQTAB_ASV   : $SEQTAB_ASV"
echo "VSEARCH_SIF  : $VSEARCH_SIF"
echo "SUMMARY      : $SUMMARY"
echo
echo "CLUSTER_LIST : ${CLUSTER_LIST[*]}"
echo "MATCH_ID     : $MATCH_ID"
echo "QCOV         : $QCOV"
echo "MAXHITS      : $MAXHITS"
echo
 
### 2. Loop clustering thresholds ####
echo "2. Loop clustering thresholds"

for TAG in "${CLUSTER_LIST[@]}"; do

  CID="0.$TAG"   # ex: 90 -> 0.90

  OUTDIR="$CLUSTER_ROOT/VsearchCluster_ID${TAG}"
  mkdir -p "$OUTDIR"

  UC="$OUTDIR/clusters.uc"
  CENTROIDS="$OUTDIR/OTU_centroids.fasta"
  MAP="$OUTDIR/asv_to_otu.tsv"
  OTU_TABLE="$OUTDIR/OTU_table.tsv"
  MATCH="$OUTDIR/match_list.tsv"

  RUNLOG="$LOGDIR/run_ID${TAG}.log"

  echo
  echo "########################################" | tee -a "$RUNLOG"
  echo "### CLUSTER_ID = $CID (ID${TAG})"        | tee -a "$RUNLOG"
  echo "### OUTDIR = $OUTDIR"                   | tee -a "$RUNLOG"
  echo "########################################" | tee -a "$RUNLOG"

  # 2.1) Clustering (ASV -> OTU centroids)
  # OTU ID = centroid label = ASV ID

  echo "[2.1] VSEARCH clustering" | tee -a "$RUNLOG"

  apptainer exec --bind /beegfs:/beegfs "$VSEARCH_SIF" \
    vsearch \
    --cluster_fast "$FASTA_ASV" \
    --id "$CID" \
    --iddef 1 \
    --strand plus \
    --centroids "$CENTROIDS" \
    --uc "$UC" \
    --threads 8 2>&1 | tee -a "$RUNLOG"

  [[ -s "$UC" ]]        || { echo "ERROR: UC missing/empty: $UC" >&2; exit 1; }
  [[ -s "$CENTROIDS" ]] || { echo "ERROR: CENTROIDS missing/empty: $CENTROIDS" >&2; exit 1; }

  NB_CENTROIDS=$(grep -c '^>' "$CENTROIDS" || true)
  echo "Centroids (OTU): $NB_CENTROIDS" | tee -a "$RUNLOG"

  # 2.2) Mapping ASV -> OTU
  # from clusters.uc (UCLUST-like)
  # field9=query label ; field10=target label ; target="*" for centroids

  echo "[2.2] Build ASV->OTU mapping" | tee -a "$RUNLOG"

  awk -F'\t' 'BEGIN{OFS="\t"}
    ($1=="S" || $1=="H"){
      q=$9; t=$10;
      if(t=="*" || t=="") t=q;  # centroid => OTU = ASV
      print q,t                 # ASV -> centroid ASV (OTU)
    }' "$UC" | sort -u > "$MAP"

  [[ -s "$MAP" ]] || { echo "ERROR: MAP missing/empty: $MAP" >&2; exit 1; }
  NB_MAP=$(wc -l < "$MAP")
  echo "Map lines: $NB_MAP" | tee -a "$RUNLOG"

  # ----------------------------
  # 2.3) OTU table (awk collapse)
  # Input : SeqTable_NoChim_ASVID.tsv (samples x ASV ; col1=SampleID)
  # Output: OTU_table.tsv            (samples x OTU ; col1=SampleID)
  # ----------------------------
  echo "[2.3] Build OTU table (awk collapse)" | tee -a "$RUNLOG"

  awk -v MAPFILE="$MAP" '
  BEGIN{
    FS=OFS="\t"
    while((getline < MAPFILE)>0){
      map[$1]=$2
      if(!seen[$2]){
        otu[++n]=$2
        seen[$2]=1
      }
    }
    close(MAPFILE)
  }
  NR==1{
    for(i=2;i<=NF;i++){
      if($i in map) col[i]=map[$i]
    }
    printf "%s",$1
    for(i=1;i<=n;i++) printf "%s%s",OFS,otu[i]
    printf "\n"
    next
  }
  {
    delete sum
    for(i=2;i<=NF;i++){
      o=col[i]
      if(o!="") sum[o]+=$i
    }
    printf "%s",$1
    for(i=1;i<=n;i++){
      o=otu[i]
      printf "%s%d",OFS,(o in sum?sum[o]:0)
    }
    printf "\n"
  }' "$SEQTAB_ASV" > "$OTU_TABLE"

  [[ -s "$OTU_TABLE" ]] || { echo "ERROR: OTU_TABLE missing/empty: $OTU_TABLE" >&2; exit 1; }

  # 2.4) LULU match list (on OTU centroids)
  # format: query  target  id

  echo "[2.4] Build LULU match list" | tee -a "$RUNLOG"

  apptainer exec --bind /beegfs:/beegfs "$VSEARCH_SIF" vsearch \
    --usearch_global "$CENTROIDS" \
    --db "$CENTROIDS" \
    --self \
    --id "$MATCH_ID" \
    --iddef 1 \
    --strand plus \
    --userout "$MATCH" \
    --userfields query+target+id \
    --maxaccepts 0 \
    --query_cov "$QCOV" \
    --maxhits "$MAXHITS" \
    --threads 8 2>&1 | tee -a "$RUNLOG"

  [[ -s "$MATCH" ]] || { echo "ERROR: MATCH missing/empty: $MATCH" >&2; exit 1; }
  NB_MATCH=$(wc -l < "$MATCH")
  echo "Match lines: $NB_MATCH" | tee -a "$RUNLOG"

  # 2.5) Summary line for plotting
  # ID = CID (0.xx), y = Nb_centroids(OTU)

  echo -e "${CID}\t${NB_CENTROIDS}\t${NB_MAP}\t${NB_MATCH}" >> "$SUMMARY"

  echo "DONE ID${TAG} (CID=$CID)  OTU=$NB_CENTROIDS" | tee -a "$RUNLOG"

done

### 3. Summary ####
echo "3. Summary"
echo "File: $SUMMARY"
head -n 5 "$SUMMARY" || true
echo
echo "DONE."
