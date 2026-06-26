#!/usr/bin/env bash
set -euo pipefail

# ---------------------------------------------------------
# Activer QIIME2
# Adapte le nom de l'environnement si besoin
# ---------------------------------------------------------
source ~/miniconda3/etc/profile.d/conda.sh
conda activate qiime2-amplicon-2025.4

# ---------------------------------------------------------
# Chemins
# ---------------------------------------------------------
OUTDIR="/mnt/d/RhonEco_MicroBiome/Results/9_Phylogeny/Dada2_Cluster97"
FASTA="${OUTDIR}/rep-seqs.fasta"

mkdir -p "${OUTDIR}"

# ---------------------------------------------------------
# Vérification
# ---------------------------------------------------------
if [ ! -f "${FASTA}" ]; then
  echo "Fichier introuvable : ${FASTA}"
  exit 1
fi

# ---------------------------------------------------------
# Import fasta -> qza
# ---------------------------------------------------------
qiime tools import \
  --input-path "${FASTA}" \
  --output-path "${OUTDIR}/rep-seqs.qza" \
  --type 'FeatureData[Sequence]'

# ---------------------------------------------------------
# Alignement + arbre
# ---------------------------------------------------------
qiime phylogeny align-to-tree-mafft-fasttree \
  --i-sequences "${OUTDIR}/rep-seqs.qza" \
  --p-n-threads auto \
  --o-alignment "${OUTDIR}/aligned-rep-seqs.qza" \
  --o-masked-alignment "${OUTDIR}/masked-aligned-rep-seqs.qza" \
  --o-tree "${OUTDIR}/unrooted-tree.qza" \
  --o-rooted-tree "${OUTDIR}/rooted-tree.qza" \
  --verbose

# ---------------------------------------------------------
# Export de l'arbre enraciné
# ---------------------------------------------------------
mkdir -p "${OUTDIR}/exported-rooted-tree"

qiime tools export \
  --input-path "${OUTDIR}/rooted-tree.qza" \
  --output-path "${OUTDIR}/exported-rooted-tree"

echo "Terminé."
echo "Arbre exporté ici : ${OUTDIR}/exported-rooted-tree/tree.nwk"
