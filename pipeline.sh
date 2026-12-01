#!/bin/bash

set -euo pipefail

# --------- Configuration ------

if [ "$#" -ne 7 ]; then
    echo "Usage: $0 <species> <genome_dir> <query_dir> <synteny_dir> <r_script> <output_base> <info_csv>"
    exit 1
fi

SPECIES="$1"
GENOME_DIR="$2"
QUERY_DIR="$3"
SYNTENY_DIR="$4"
R_SCRIPT="$5"
OUTPUT_BASE="$6"
INFO_CSV="$7"

# --------- Input Argument ---------
if [ -z "${1:-}" ]; then
    echo "Usage: $0 <species_name> (e.g. micMur2)"
    exit 1
fi

GENOME_GZ="$GENOME_DIR/${SPECIES}.fasta.gz"

# --------- Check file exists ---------
if [ ! -f "$GENOME_GZ" ]; then
    echo "Error: Genome file $GENOME_GZ not found."
    exit 1
fi

# --------- Create output directory ---------
SPECIES_DIR="$OUTPUT_BASE/$SPECIES"
mkdir -p "$SPECIES_DIR"

# --------- Log everything to a per-species log file ---------
exec > >(tee -i "$SPECIES_DIR/${SPECIES}.log") 2>&1

echo "Starting ${SPECIES} on host $(hostname) at $(date)"

# --------- Use node-local scratch for big temporary genome files ---------
# SLURM_TMPDIR is preferred; TMPDIR is a common fallback; /tmp as last resort.
SCRATCH_DIR="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}"
GENOME_FA="$SCRATCH_DIR/${SPECIES}.fa"

echo "Unzipping $GENOME_GZ -> $GENOME_FA"
# Stream-decompress to scratch so we don't hit home/project disk quotas.
gunzip -c "$GENOME_GZ" > "$GENOME_FA"

# Sanity check
if [ ! -s "$GENOME_FA" ]; then
    echo "ERROR: Failed to create genome fasta at $GENOME_FA (empty or missing)."
    exit 1
fi

# --------- Index genome (in scratch) ---------
echo "Indexing genome in scratch..."
samtools faidx "$GENOME_FA"

# --------- Run exonerate and R extractor ---------

for SPLIT_DIR in ${QUERY_DIR}/*.split; do
    for QUERY_SPLIT in ${SPLIT_DIR}/*.fa*; do
        QUERY_SPLIT_BASE=$(basename "$QUERY_SPLIT")
        EXO_OUT="${SPECIES_DIR}/${SPECIES}.${QUERY_SPLIT_BASE}.exonerate.out"
        echo "Running exonerate for ${QUERY_SPLIT_BASE}..."
        exonerate --model est2genome \
              --query "$QUERY_SPLIT" \
              --target "$GENOME_FA" \
              --bestn 10 \
              --showvulgar no \
              --showalignment no \
              --showtargetgff yes \
              > "$EXO_OUT"
    done
done

if compgen -G "${SYNTENY_DIR}/*.fa*" > /dev/null; then
    for SYNTENY_FA in ${SYNTENY_DIR}/*.fa*; do
        SYNTENY_BASE=$(basename "${SYNTENY_FA}")
        EXO_OUT="$SPECIES_DIR/${SPECIES}.${SYNTENY_BASE}.exonerate.out"
        echo "Running exonerate for $SYNTENY_BASE..."
        exonerate --model est2genome \
              --query "$SYNTENY_FA" \
              --target "$GENOME_FA" \
              --bestn 10 \
              --showvulgar no \
              --showalignment no \
              --showtargetgff yes \
              > "$EXO_OUT"
    done
fi

Rscript "$R_SCRIPT" "$INFO_CSV" "$GENOME_FA" "$OUTPUT_BASE" "$SPECIES" "5"

# --------- Cleanup scratch genome ---------
echo "Cleaning up scratch files..."
rm -f "$GENOME_FA" "$GENOME_FA.fai"

echo "Finished $SPECIES at $(date)"
exit 0