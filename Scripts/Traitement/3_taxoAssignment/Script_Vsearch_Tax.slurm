#!/bin/bash
#SBATCH --job-name=No_VSEARCH_LCA_95
#SBATCH --partition=normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=10:00:00
#SBATCH --output=/beegfs/data/adrouet/Stage_Lehna/MicroLones_Git/Results/ASV/No_Demultiplex/3_TaxoAssignment/Vsearch_SILVA138_2/VSEARCH_LCA_95.out
#SBATCH --error=/beegfs/data/adrouet/Stage_Lehna/MicroLones_Git/Results/ASV/No_Demultiplex/3_TaxoAssignment/Vsearch_SILVA138_2/VSEARCH_LCA_95.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=arthur.drouet@etu.univ-lyon1.fr

set -euo pipefail

#### Assignement Vsearch with Silva ####
# Date :   26/01/2026
# Lieu :   Laboratoire LEHNA
# Projet : RHONECO
# Cadre :  Stage_M2
# Auteur : Arthur DROUET
# Titre :  Assignement Vsearch with Silva (LCA)
#
# Steps :
# 1. Paths & checks
# 2. VSEARCH --usearch_global (LCA)
# 3. Rank stats from LCA output
# 4. Simple DB stats (Kingdom/Phylum)

echo "=== 1) Paths & conda environment ==="

ROOT="/beegfs/data/adrouet/Stage_Lehna/MicroLones_Git"

VSEARCH_SIF="$ROOT/Env/vsearch_2.30.0.sif" #attention à la version pour l'option lcacutoff

# ---- Inputs ----
WORKDIR="$ROOT/Results/ASV/No_Demultiplex/2_ProcessingASV"
INPUT="$WORKDIR/Dada2/Output"

ASV="$INPUT/ASV.fasta"
DB_ref="$ROOT/Data/DB_Ref/SILVA_138.2_SSURef_NR99_tax_silva_trunc_vsearch.fasta.gz"

# ---- Outputs ----
OUTDIR="$ROOT/Results/ASV/No_Demultiplex/3_TaxoAssignment/Vsearch_SILVA138_2"
mkdir -p "$OUTDIR"

# params
THREADS="${SLURM_CPUS_PER_TASK:-8}"
ID="0.95"
LCA_CUTOFF="0.95"

# outputs
LCA="$OUTDIR/ASV_lca_${ID}.tsv"
UC="$OUTDIR/ASV_${ID}.uc"
VLOG="$OUTDIR/vsearch_${ID}.log"
REPORT="$OUTDIR/assignment_rank_stats_${ID}.txt"
DBREPORT="$OUTDIR/db_simple_stats.txt"

echo "ROOT        : $ROOT"
echo "DB_ref      : $DB_ref"
echo "ASV         : $ASV"
echo "OUTDIR      : $OUTDIR"
echo "THREADS     : $THREADS"
echo

echo "=== 2) VSEARCH LCA assignment ==="

# On log tout stdout/stderr dans VLOG comme avant
apptainer exec --bind /beegfs:/beegfs "$VSEARCH_SIF" \
  vsearch \
  --usearch_global "$ASV" \
  --db "$DB_ref" \
  --id "$ID" \
  --strand both \
  --lca_cutoff "$LCA_CUTOFF" \
  --lcaout "$LCA" \
  --uc "$UC" \
  --threads "$THREADS" \
  > "$VLOG" 2>&1

echo "VSEARCH done."
echo "Log : $VLOG"
echo "LCA : $LCA"
echo "UC  : $UC"
echo

echo "=== 3) Simple rank stats (k:/p:/c:/o:/f:/g:/s:) ==="

awk -F'\t' '
BEGIN{total=0; none=0; k=0;p=0;c=0;o=0;f=0;g=0;s=0}
{
  total++
  tax=$2
  gsub(/^[ \t]+|[ \t]+$/, "", tax)

  if(tax=="" || tax=="NA" || tax=="unassigned"){
    none++
    next
  }

  if(tax ~ /(^|,)k:/) k++
  if(tax ~ /(^|,)p:/) p++
  if(tax ~ /(^|,)c:/) c++
  if(tax ~ /(^|,)o:/) o++
  if(tax ~ /(^|,)f:/) f++
  if(tax ~ /(^|,)g:/) g++
  if(tax ~ /(^|,)s:/) s++
}
END{
  printf("VSEARCH LCA assignment statistics\n") > "'"$REPORT"'"
  printf("=================================\n\n") >> "'"$REPORT"'"
  printf("Total ASVs: %d\n", total) >> "'"$REPORT"'"
  printf("Non-assigned: %d (%.2f%%)\n\n", none, (total>0?100*none/total:0)) >> "'"$REPORT"'"

  printf("Kingdom: %d (%.2f%%)\n", k, (total>0?100*k/total:0)) >> "'"$REPORT"'"
  printf("Phylum : %d (%.2f%%)\n", p, (total>0?100*p/total:0)) >> "'"$REPORT"'"
  printf("Class  : %d (%.2f%%)\n", c, (total>0?100*c/total:0)) >> "'"$REPORT"'"
  printf("Order  : %d (%.2f%%)\n", o, (total>0?100*o/total:0)) >> "'"$REPORT"'"
  printf("Family : %d (%.2f%%)\n", f, (total>0?100*f/total:0)) >> "'"$REPORT"'"
  printf("Genus  : %d (%.2f%%)\n", g, (total>0?100*g/total:0)) >> "'"$REPORT"'"
  printf("Species: %d (%.2f%%)\n", s, (total>0?100*s/total:0)) >> "'"$REPORT"'"
}
' "$LCA"

echo "Report saved to: $REPORT"
cat "$REPORT"
echo

echo "=== 4) Simple DB stats (Kingdom / Phylum) ==="

zcat "$DB_ref" | awk '
BEGIN{ total=0 }
# headers only
/^>/{
  total++

  if (match($0, /k:([^,]+)/, a)) k[a[1]]++
  if (match($0, /p:([^,]+)/, b)) p[b[1]]++
}
END{
  print "SILVA database simple statistics" > "'"$DBREPORT"'"
  print "===============================" >> "'"$DBREPORT"'"
  print "Total sequences: " total "\n" >> "'"$DBREPORT"'"

  print "Kingdom proportions:" >> "'"$DBREPORT"'"
  for (x in k) printf("  %s: %d (%.2f%%)\n", x, k[x], (total>0?100*k[x]/total:0)) >> "'"$DBREPORT"'"

  print "\nPhylum proportions:" >> "'"$DBREPORT"'"
  for (x in p) printf("  %s: %d (%.2f%%)\n", x, p[x], (total>0?100*p[x]/total:0)) >> "'"$DBREPORT"'"
}
'

echo "DB stats saved to: $DBREPORT"
cat "$DBREPORT"

echo "=== 5) Build phyloseq-ready taxonomy table (ASV x ranks) — bash only ==="

TAX_PHYLO="$OUTDIR/tax_table_phyloseq_${ID}.tsv"

# En-tête
printf "ASV\tKingdom\tPhylum\tClass\tOrder\tFamily\tGenus\tSpecies\n" > "$TAX_PHYLO"

# Parse LCA (2 colonnes : ASV \t taxstring)
# taxstring contient des rangs style: k:...,p:...,c:...,o:...,f:...,g:...,s:...
awk -F'\t' -v OFS='\t' '
function trim(s){ gsub(/^[ \t]+|[ \t]+$/, "", s); return s }

{
  asv = $1
  tax = $2

  # init NA
  k=p=c=o=f=g=s=""

  # split par virgule
  n = split(tax, a, ",")

  for(i=1; i<=n; i++){
    x = trim(a[i])

    # chaque champ commence par "k:" etc
    if (index(x, "k:") == 1) { k = substr(x, 3) }
    else if (index(x, "p:") == 1) { p = substr(x, 3) }
    else if (index(x, "c:") == 1) { c = substr(x, 3) }
    else if (index(x, "o:") == 1) { o = substr(x, 3) }
    else if (index(x, "f:") == 1) { f = substr(x, 3) }
    else if (index(x, "g:") == 1) { g = substr(x, 3) }
    else if (index(x, "s:") == 1) { s = substr(x, 3) }
  }

  # Normalise unassigned / NA
  if (tax=="" || tax=="NA" || tax=="unassigned") { k=p=c=o=f=g=s="" }

  print asv, k, p, c, o, f, g, s
}
' "$LCA" >> "$TAX_PHYLO"

echo "Phyloseq taxonomy table written: $TAX_PHYLO"
echo

echo
echo "DONE."
