#!/bin/bash
#SBATCH --partition=week
#SBATCH --job-name=PAEPAE_pipeline
#SBATCH -c 1
#SBATCH --mem-per-cpu=8000
#SBATCH --time 168:00:00
#SBATCH --mail-type=ALL --mail-user=logan.lee.ltl34@yale.edu

##### INFORMATION TO BE ENTERED #####
    
    # pathway to directory containing zipped kuderna genomes
    GENOME_DIR="/nfs/roberts/project/pi_ap364/ltl34/kuderna_genome_downloads"
    
    # pathways to info csv and directories containing gene files
    INFO_CSV="/home/ltl34/project_pi_ap364/ltl34/piecewise_pipeline_testing/example_TUG1_piecewise_unification_testing/TUG1_info.csv"
    QUERY_DIR="/home/ltl34/project_pi_ap364/ltl34/piecewise_pipeline_testing/example_TUG1_piecewise_unification_testing/query_fastas"
    SYNTENY_DIR="/home/ltl34/project_pi_ap364/ltl34/piecewise_pipeline_testing/example_TUG1_piecewise_unification_testing/synteny_fastas"
    
    # general information
    EMAIL="logan.lee.ltl34@yale.edu"
    GENE_NAME="TUG1"
        # enter exon file names from QUERY_DIR in the order they should be concatenated together to re-form the sequence
    EXON_FILES=("TUG1_exon1.fa" "TUG1_exon2.fa" "TUG1_exon3.fa")
    declare -i SPLITSIZE=500


##### PIPELINE BELOW #####

set -euo pipefail
module load miniconda

# --------- Analyzes conda pipeline setup ---------

# checks if conda environment exists, creates if not
CONDA_ENV_NAME="PAEPAE_pipeline_env"
if ! conda env list | grep -qE "^${CONDA_ENV_NAME}[[:space:]]"; then
    conda create -y -n ${CONDA_ENV_NAME} -c conda-forge r-base
fi

# activates and installs packages
conda activate ${CONDA_ENV_NAME}
conda install -y -n "${CONDA_ENV_NAME}" \
    -c conda-forge -c bioconda \
    exonerate \
    samtools \
    rscape \
    seqkit \
    emboss \
    clipkit \
    hmmer \
    mafft \
    easel \
    cd-hit \
    msaconverter \
    phyml \
    python \
    biopython \
    zlib \
    r-base \
    r-ape \
    r-dplyr \
    r-tidyr \
    r-stringr \
    r-tibble \
    r-seqinr \
    bioconductor-biostrings
    
# --------- Initializing ---------

# establishes file paths for current directory and test results directory
SCRIPT_DIR=$(pwd)
OUTPUT_BASE="${SCRIPT_DIR}/test_results"
mkdir -p $OUTPUT_BASE

# pathways to provided scripts
PIPELINE_SCRIPT="${SCRIPT_DIR}/pipeline.sh"
if [ ! -f $PIPELINE_SCRIPT ]; then
    echo "Error: Missing pipeline script (\"pipeline.sh\") from directory"
    exit 1
fi

MSA_SCRIPT="${SCRIPT_DIR}/aggregation_msa.sh"
if [ ! -f $MSA_SCRIPT ]; then
    echo "Error: Missing MSA (\"aggregation_msa.sh\") script from directory"
    exit 1
fi

R_SCRIPT="${SCRIPT_DIR}/synteny_extraction.R"
if [ ! -f $R_SCRIPT ]; then
    echo "Error: Missing R script (\"synteny_extraction.R\") from directory"
    exit 1
fi

SPECIES_LIST="${SCRIPT_DIR}/species.txt"
if [ ! -f $SPECIES_LIST ]; then
    echo "Error: Missing species list (\"species.txt\") from directory"
    exit 1
fi


# checks for correct formatting of csv
Rscript - "$INFO_CSV" "$QUERY_DIR" "$SYNTENY_DIR" << 'RSCRIPT'
library(dplyr)
args <- commandArgs(trailingOnly = TRUE)
info_csv <- read.csv(args[1])
query_dir <- args[2]
synteny_dir <- args[3]
gene <- as.vector(info_csv |> filter(gene_of_interest))
print(paste("Running synteny analysis for gene", gene$gene_name))
if(!(gene$borders_on == "")){
  print(paste("The following sections of", gene$gene_name, "gene will be run without synteny checks:", gene$borders_on))
}
print("Bordering information for files according to info_csv:")
for(i in 1:nrow(info_csv)) {
  if(!info_csv[i, "gene_of_interest"]){
    syntenygene_name <- info_csv[i, "gene_name"]
    syntenygene_file <- info_csv[i, "file_name"]
    syntenygene_borderingfile <- info_csv[i, "borders_on"]
    print(paste("Section of", gene$gene_name, "gene", syntenygene_borderingfile, "will be compared to bordering gene", syntenygene_name, "in file", syntenygene_file))
    if (!file.exists(file.path(query_dir, syntenygene_borderingfile))) {
      print(paste("ERROR:", syntenygene_borderingfile, "is not found in query directory"))
      stop()
    }
    if (!file.exists(file.path(synteny_dir, syntenygene_file))) {
      print(paste("ERROR:", syntenygene_file, "is not found in synteny directory"))
      stop()
    }
  }
}

RSCRIPT
    
# --------- Create new pipeline joblist ---------

# creates file for joblist
JOBLIST=$SCRIPT_DIR/updated_pipeline_joblist.txt
> "$JOBLIST"

# creates joblist using list of species
while IFS= read -r line || [[ -n "$line" ]]; do
    [[ -z "${line//[[:space:]]/}" ]] && continue

    printf '%s %q %s %q %q %q %q %q %q\n' \
        "module load miniconda; conda activate ${CONDA_ENV_NAME};" \
        "$PIPELINE_SCRIPT" \
        "$line" \
        "$GENOME_DIR" \
        "$QUERY_DIR" \
        "$SYNTENY_DIR" \
        "$R_SCRIPT" \
        "$OUTPUT_BASE" \
        "$INFO_CSV" >> "$JOBLIST"
done < "$SPECIES_LIST"

# determines if correct number of jobs was generated
NUM_SPECIES=$(awk 'NF' "$SPECIES_LIST" | wc -l)
NUM_JOBS=$(awk 'NF' "$JOBLIST" | wc -l)
if [ "$NUM_JOBS" -ne "$NUM_SPECIES" ]; then
    echo "ERROR: Expected $NUM_SPECIES jobs but generated $NUM_JOBS."
    exit 1
else
    echo "Successfully generated $NUM_JOBS for pipeline running."
fi

# --------- Split exon files ---------

# cycles through each query exon
for QUERY_FA in ${QUERY_DIR}/*.fa; do

    QUERY_BASE=$(basename "${QUERY_FA}" .fa)
    QUERY_BASE_FA=$(basename "${QUERY_FA}")

    # determines what size to split exon into, then does so
    QUERY_SIZE=$(seqkit stats $QUERY_FA --tabular | awk 'NR==2 {print $5}')
    
    if [ ${QUERY_SIZE} -lt ${SPLITSIZE} ]; then
    
        # if query size is < SPLITSIZE bp, leaves as is    
        SPLIT_DIR="${QUERY_DIR}/${QUERY_BASE}.split.fa.split"
        mkdir -p ${SPLIT_DIR}
        cp $QUERY_FA ${SPLIT_DIR}/part1.${QUERY_BASE_FA}
        
    else
    
        # else, determines number of parts to split exon into such that each piece is of about equal length and about SPLITSIZE bp
        
        QUERY_PARTS=$(( ${QUERY_SIZE} / ${SPLITSIZE} ))
        QUERY_SPLITSIZE=$(( ${QUERY_SIZE} / ${QUERY_PARTS} ))
        QUERY_LEFTOVER=$(( ${QUERY_SIZE} % ${QUERY_SPLITSIZE} ))
        if [ ${QUERY_LEFTOVER} != 0 ] ; then
            ((QUERY_SPLITSIZE++))
        fi
        
        # empties split directory if full
        SPLIT_DIR="${QUERY_DIR}/${QUERY_BASE}.split.fa.split"
        if [[ -d ${SPLIT_DIR} ]]; then
            rm -rf -- "$SPLIT_DIR"
        fi
        
        # splits sequence into previously determined numnber of sections
        SPLIT_OUT="${QUERY_DIR}/${QUERY_BASE}.split.fa"
        seqkit sliding --greedy -W $QUERY_SPLITSIZE -s $QUERY_SPLITSIZE $QUERY_FA > $SPLIT_OUT
        
        # replaces sequence title with part #, then splits into separate files
        awk '/^>/ { ++count; $0 = ">" count } 1' $SPLIT_OUT > temp.txt
        > $SPLIT_OUT
        cp temp.txt $SPLIT_OUT
        rm temp.txt
        seqkit split -i $SPLIT_OUT
        rm ${QUERY_DIR}/*.split.fa
        
        # renames files
        QUERY_SPLIT_FILES=(${SPLIT_DIR}/*)
        for i in ${!QUERY_SPLIT_FILES[@]}; do
            mv ${SPLIT_DIR}/${QUERY_BASE}.split.part_$((i + 1)).fa* ${SPLIT_DIR}/part$((i + 1)).${QUERY_BASE_FA}
        done
    
    fi
    
done

# --------- Creating, running pipeline ---------

# initializes pipeline script and dSQ array
chmod +x $PIPELINE_SCRIPT
module load dSQ
BATCH_FILE="$SCRIPT_DIR/dsq-pipeline-run.sh"

# Generate and submit Slurm batch script
dsq --job-file "$JOBLIST" --batch-file "$BATCH_FILE" --partition week --mem 40g -t 168:00:00 -c 1 --max-jobs 40 --mail-type ALL --mail-user=$EMAIL 
ARRAY_ID=$(sbatch --parsable "$BATCH_FILE")
ARRAY_ID="${ARRAY_ID%%;*}"

echo "Submitted $NUM_JOBS as dSQ slurm array (ID: ${ARRAY_ID})"

# --------- Running aggregation and MSA script ---------

MSA_ID=$(sbatch --parsable --dependency="afterok:$ARRAY_ID" "$MSA_SCRIPT" "$QUERY_DIR" "$OUTPUT_BASE" "$GENE_NAME" "${EXON_FILES[@]}")
echo "Submitted MSA job to run after dSQ array completes (ID: ${MSA_ID})"

isJobCompleted="false"
isArrayCompleted="false"

while [ "${isArrayCompleted}" != "true" ]; do

    sleep 1m

    # access status of jobs in dSQ array, determine number completed
    ARRAY_STATUS=$(sacct -j "$ARRAY_ID" --array -X -n -P --format=JobID,State,ExitCode)

    ARRAY_COMPLETED=$(awk -F'|' -v id="$ARRAY_ID" '
        $1 ~ ("^" id "_[0-9]+$") && $2 == "COMPLETED" && $3 == "0:0" { n++ }
        END { print n+0 }' <<< "$ARRAY_STATUS")

    if (( ARRAY_COMPLETED == NUM_JOBS )); then
        echo "Completed sequence-finding and extraction for all ${NUM_JOBS}."
        rm ${BATCH_FILE}
        isArrayCompleted="true";
        rm -f dsq-updated_pipeline_joblist-${ARRAY_ID}*.out
        rm -f job_${ARRAY_ID}_status.tsv
        rm -f ${JOBLIST}
        rm -r ${QUERY_DIR}/*.split.fa.split
    fi

done

while [ "${isJobCompleted}" != "true" ]; do

    sleep 1m

    # access status of MSA job
    MSA_STATE=$(sacct -j "$MSA_ID" -X -n -P --format=State,ExitCode | sed -n '1p')

    if [[ "$MSA_STATE" =~ ^(COMPLETED)$ ]]; then
        echo "Completed aggregation, MSA, and phylogenetic analysis."
        isJobCompleted="true"
    elif [[ "$MSA_STATE" =~ ^(FAILED|CANCELLED|TIMEOUT|OUT_OF_MEMORY|NODE_FAIL|PREEMPTED|BOOT_FAIL|DEADLINE)\| ]]; then
        echo "ERROR: MSA job $MSA_ID failed"
        exit 1
    fi

done

echo "Pipeline completed!"