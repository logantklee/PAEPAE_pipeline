#!/bin/bash
#SBATCH --partition=day
#SBATCH --job-name=piecewise_MSA
#SBATCH -c 8
#SBATCH --mem-per-cpu=8000
#SBATCH --time 06:00:00
#SBATCH --mail-type=ALL --mail-user=logan.lee.ltl34@yale.edu

set -euo pipefail

QUERY_DIR=$1
OUTPUT_BASE=$2
GENE_NAME=$3
# enter exon file names from QUERY_DIR in the order they should be concatenated together to re-form the sequence
EXON_FILES=("${@:4}")

SCRIPT_DIR=$(pwd)
OUTPUT_DIRECTORY="$SCRIPT_DIR/msa_results"

# --------- Activate conda environment ---------
module load miniconda
conda activate PAEPAE_pipeline_env

# --------- Aggregate fasta files in species folders ---------
COLLATED_FASTA="species_collated.fasta"
> $COLLATED_FASTA

shopt -s nullglob
for SPECIES_PATH in ${OUTPUT_BASE}/*; do
    
    [[ -d "$SPECIES_PATH" ]] || continue
    
    SPECIES_EXONS=()
    SPECIES=$(basename "$SPECIES_PATH")
    SPECIES_FASTA="${OUTPUT_BASE}/${SPECIES}/${SPECIES}_collated.fasta"
    > $SPECIES_FASTA
    
    # re-orders exons according to name.
    for QUERY_EXON in "${EXON_FILES[@]}"; do
        EXON_BASE=$(basename "$QUERY_EXON")
        EXON_PATH="${SPECIES_PATH}/${SPECIES}.${EXON_BASE}"
        
        if [[ ! -s ${EXON_PATH} ]]; then
            echo "Error: Exon file ${EXON_BASE} does not exist for ${SPECIES}"
            continue 2
        fi 
        
        SPECIES_EXONS+=("$EXON_PATH")
    done
    
    if [ "${#SPECIES_EXONS[@]}" -gt 1 ]; then
        seqkit concat ${SPECIES_EXONS[@]} > $SPECIES_FASTA
    else
        cat ${SPECIES_EXONS[0]} > $SPECIES_FASTA
    fi

    cat $SPECIES_FASTA >> $COLLATED_FASTA
done
 
# --------- Add original gene to file ---------
# re-orders exons according to name.
QUERY_EXONS_TEMP=()

if [ "${#EXON_FILES[@]}" -eq 0 ]; then
    echo "Error: No query exon files passed into msa script."
    exit 1
fi

for QUERY_EXON in "${EXON_FILES[@]}"; do

    # tests if exon file exists
    EXON_BASE=$(basename "$QUERY_EXON")
    QUERY_EXON_PATH="${QUERY_DIR}/${QUERY_EXON}"
    if [ ! -f ${QUERY_EXON_PATH} ]; then
        echo "Error: Exon file ${QUERY_EXON} does not exist in query directory"
        exit 1
    fi

    EXON_BASE=$(basename "$QUERY_EXON")
    QUERY_PATH="${QUERY_DIR}/${EXON_BASE}"
    TEMP_FILE="temp_query_exons_${EXON_BASE}"

    sed '1s/^>.*/>'"${GENE_NAME}"'/' "$QUERY_PATH" > "$TEMP_FILE"

    QUERY_EXONS_TEMP+=("$TEMP_FILE")
done

> query_reconstructed.fasta
SPECIES_EXONS=()
if [ "${#QUERY_EXONS_TEMP[@]}" -gt 1 ]; then
    seqkit concat "${QUERY_EXONS_TEMP[@]}" > query_reconstructed.fasta
else
    cat "${QUERY_EXONS_TEMP[0]}" > query_reconstructed.fasta
fi

seqkit seq --dna2rna query_reconstructed.fasta > temp_rna.txt
mv temp_rna.txt query_reconstructed.fasta
cat query_reconstructed.fasta "$COLLATED_FASTA" > temp_collated.txt
mv temp_collated.txt "$COLLATED_FASTA"
rm query_reconstructed.fasta
rm "${QUERY_EXONS_TEMP[@]}"

# --------- Run multiple sequence alignment ---------
OUTPUT_ALN="${GENE_NAME}.MSA.aln"
mafft --auto --reorder --clustalout $COLLATED_FASTA > $OUTPUT_ALN
sed -i '1c\CLUSTAL W 2.0 multiple sequence alignment' $OUTPUT_ALN

# --------- Move output files ---------
if [ ! -d $OUTPUT_DIRECTORY ]; then
    mkdir $OUTPUT_DIRECTORY
fi
mv "$COLLATED_FASTA" "$OUTPUT_DIRECTORY"
mv "$OUTPUT_ALN" "$OUTPUT_DIRECTORY"
OUTPUT_ALN="${OUTPUT_DIRECTORY}/${GENE_NAME}.MSA.aln"
COLLATED_FASTA="${OUTPUT_DIRECTORY}/species_collated.fasta"

# --------- Column filtering with msa package in R ---------
OUTPUT_NAME=$(basename "$OUTPUT_ALN" .aln)
QC_FASTA="${OUTPUT_DIRECTORY}/${OUTPUT_NAME}.QC.fasta"
Rscript -e "library(Biostrings)
    rawMSA <- readRNAMultipleAlignment('${OUTPUT_ALN}', format = 'clustal')
    matrixMSA <- as.matrix(rawMSA)
    filteredMSA <- matrixMSA[, matrixMSA['${GENE_NAME}', ] != '-']
    collapsedMSA <- apply(filteredMSA, 1, paste0, collapse = '')
    qcMSA <- RNAStringSet(collapsedMSA)
    writeXStringSet(qcMSA, filepath ='${QC_FASTA}')"

# --------- Conversion to .aln ---------
QC_ALN="${OUTPUT_DIRECTORY}/${OUTPUT_NAME}.QC.aln"
python3 << EOF
from Bio import SeqIO
try:
    records = list(SeqIO.parse("$QC_FASTA", "fasta"))
    count = SeqIO.write(records, "$QC_ALN", "clustal")
    print(f"Successfully converted {count} records to $QC_ALN")
except Exception as e:
    print(f"Error during conversion: {e}")
    raise
EOF
sed -i '1c\CLUSTAL W 2.0 multiple sequence alignment' $QC_ALN

# --------- Output gap statistics with esl-alistat ---------
OUTPUT_ALISTAT="${OUTPUT_DIRECTORY}/${OUTPUT_NAME}.freq.txt"
esl-alistat --rna --icinfo $OUTPUT_ALISTAT $QC_ALN

# --------- Clustering with CD-HIT-EST ---------
sed -i 's/-//g' $QC_FASTA
OUTPUT_CDHIT="${OUTPUT_DIRECTORY}/clustered.fasta"
cd-hit-est -i $QC_FASTA -o $OUTPUT_CDHIT -c 0.95

# --------- Conversion to .aln ---------
CLUSTERED_ALN="${OUTPUT_DIRECTORY}/final.${OUTPUT_NAME}.clustered.aln"
mafft --auto --reorder --clustalout $OUTPUT_CDHIT > $CLUSTERED_ALN
sed -i '1c\CLUSTAL W 2.0 multiple sequence alignment' $CLUSTERED_ALN

# --------- Generate phylogenetic tree ---------
CLUSTERED_PHY="${OUTPUT_DIRECTORY}/${OUTPUT_NAME}.clustered.phy"
msaconverter -i "$CLUSTERED_ALN" -o "$CLUSTERED_PHY" -p clustal -q phylip -t RNA
phyml -i $CLUSTERED_PHY -d nt -m HKY85 -f m -c 4 -a e

TREE_DIRECTORY="${OUTPUT_DIRECTORY}/trees"
if [ ! -d $TREE_DIRECTORY ]; then
    mkdir $TREE_DIRECTORY
fi
mv ${OUTPUT_DIRECTORY}/${OUTPUT_NAME}.clustered.phy_phyml_tree.txt ${OUTPUT_DIRECTORY}/${OUTPUT_NAME}.phytree.nwk
mv ${OUTPUT_DIRECTORY}/*phy* $TREE_DIRECTORY
echo "Phylogenetic tree with bootstrap values printed in ${OUTPUT_NAME}.phytree.nwk"

# Uncomment to delete intermediate files:
    rm $OUTPUT_ALN
    # rm $COLLATED_FASTA
    rm $QC_FASTA
    # rm $QC_ALN
    rm $OUTPUT_CDHIT
    # rm ${OUTPUT_DIRECTORY}/*.clstr
    # rm ${TREE_DIRECTORY}/${OUTPUT_NAME}.clustered.phy
