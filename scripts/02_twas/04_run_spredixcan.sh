#!/usr/bin/env bash
# =============================================================================
# 02 TWAS | Run S-PrediXcan across 38 GWAS x 49 GTEx tissues
# -----------------------------------------------------------------------------
# Purpose : Batch runner for SPrediXcan.py with covariance files.
# Inputs  : imputed GWAS; GTEx v8 MASHR models + covariances
# Outputs : 1862 tissue-trait association CSVs
# Paper   : Methods 2.1; Results 3.1
# Origin  : author's original analysis script (output/spxcan.sh)
# =============================================================================
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "$ROOT/config/paths.sh"

# ============================================
# SPrediXcan batch-processing script
# Process 38 GWAS files x 49 tissues
# Adapted from the tutorial template; includes the covariance file and the additional_output parameter
# ============================================

# Set paths
METAXCAN=$METAXCAN_DIR/software
OUTPUT=$DERIVED

# Input and output directories
GWAS_DIR=$OUTPUT/processed_summary_imputation
MODELS_DIR=$MODEL_DIR
COVARIANCE_DIR=$MODEL_DIR  # Covariance files reside in the same directory as the model files
SPREDIXCAN_OUTPUT=$OUTPUT/spredixcan/eqtl

# Log directory
LOGS_DIR=$OUTPUT/logs/spredixcan
mkdir -p $SPREDIXCAN_OUTPUT
mkdir -p $LOGS_DIR

# Parallel settings (adjust according to the number of CPU cores)
MAX_PARALLEL_JOBS=8  # Number of tasks processed concurrently
MAX_MODEL_JOBS=4     # Number of tissues processed concurrently per GWAS

echo "============================================"
echo "SPrediXcan batch processing (with covariance files)"
echo "Number of GWAS files: $(ls $GWAS_DIR/imputed_*.txt.gz 2>/dev/null | wc -l)"
echo "Number of tissue models: $(ls $MODELS_DIR/mashr_*.db 2>/dev/null | wc -l)"
echo "Parallel settings: $MAX_PARALLEL_JOBS GWAS in parallel, $MAX_MODEL_JOBS tissues in parallel per GWAS"
echo "============================================"

# Retrieve all GWAS files
GWAS_FILES=($(ls $GWAS_DIR/imputed_*.txt.gz 2>/dev/null | sort))

if [ ${#GWAS_FILES[@]} -eq 0 ]; then
    echo "Error: no GWAS files found"
    exit 1
fi

# Retrieve all tissue models
MODEL_FILES=($(ls $MODELS_DIR/mashr_*.db 2>/dev/null | sort))

if [ ${#MODEL_FILES[@]} -eq 0 ]; then
    echo "Error: no model files found"
    exit 1
fi

echo "Found ${#GWAS_FILES[@]} GWAS files"
echo "Found ${#MODEL_FILES[@]} tissue models"
echo "Expected runs: $(( ${#GWAS_FILES[@]} * ${#MODEL_FILES[@]} )) SPrediXcan runs"
echo "============================================"

# Function: check whether the covariance file exists
check_covariance_file() {
    local model_db=$1
    local covariance_file="${model_db%.db}.txt.gz"
    
    if [ -f "$covariance_file" ]; then
        echo "$covariance_file"
    else
        echo "Warning: covariance file not found: $covariance_file" >&2
        echo ""
    fi
}

# Function: process all tissues for a single GWAS file
process_gwas() {
    local gwas_file=$1
    local gwas_name=$(basename "$gwas_file" .txt.gz | sed 's/^imputed_//')
    local log_file="$LOGS_DIR/${gwas_name}.log"
    
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] Processing started: $gwas_name" | tee -a "$log_file"
    
    # Process each tissue model
    for model_db in "${MODEL_FILES[@]}"; do
        local tissue=$(basename "$model_db" .db | sed 's/^mashr_//')
        local output_file="$SPREDIXCAN_OUTPUT/${gwas_name}__PM__${tissue}.csv"
        
        # Check the covariance file
        local covariance_file=$(check_covariance_file "$model_db")
        
        # Skip if the output file already exists and is non-empty
        if [ -f "$output_file" ] && [ -s "$output_file" ]; then
            echo "  Skipping existing tissue: $tissue" >> "$log_file"
            continue
        fi
        
        # Skip this tissue if the covariance file does not exist
        if [ -z "$covariance_file" ]; then
            echo "  Skipping tissue (no covariance file): $tissue" >> "$log_file"
            continue
        fi
        
        # Run SPrediXcan (following the tutorial template)
        echo "  Processing tissue: $tissue" >> "$log_file"
        echo "  Covariance file: $(basename "$covariance_file")" >> "$log_file"
        
        python $METAXCAN/SPrediXcan.py \
            --gwas_file "$gwas_file" \
            --snp_column panel_variant_id \
            --effect_allele_column effect_allele \
            --non_effect_allele_column non_effect_allele \
            --zscore_column zscore \
            --model_db_path "$model_db" \
            --covariance "$covariance_file" \
            --keep_non_rsid \
            --additional_output \
            --model_db_snp_key varID \
            --throw \
            --output_file "$output_file" 2>&1 | tee -a "$log_file"
        
        local exit_code=${PIPESTATUS[0]}
        
        if [ $exit_code -eq 0 ]; then
            echo "    ✓ Success: $tissue" >> "$log_file"
        else
            echo "    ✗ Failed: $tissue (exit code: $exit_code)" >> "$log_file"
        fi
        
        # Simple throttling: tissues are also processed in parallel within each GWAS file
        # Wait for background tasks to finish, but keep concurrency at or below MAX_MODEL_JOBS
        while [ $(jobs -r | wc -l) -ge $MAX_MODEL_JOBS ]; do
            sleep 1
        done
    done
    
    # Wait for all background tasks to finish
    wait
    
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] Processing finished: $gwas_name" | tee -a "$log_file"
    echo "============================================" >> "$log_file"
}

# Export functions and variables
export -f process_gwas
export -f check_covariance_file
export DATA METAXCAN OUTPUT GWAS_DIR MODELS_DIR COVARIANCE_DIR SPREDIXCAN_OUTPUT LOGS_DIR MAX_MODEL_JOBS

# Main loop: process all GWAS files
TOTAL_GWAS=${#GWAS_FILES[@]}
PROCESSED=0

echo "Starting batch processing..."
echo "============================================"

for gwas_file in "${GWAS_FILES[@]}"; do
    PROCESSED=$((PROCESSED + 1))
    GWAS_NAME=$(basename "$gwas_file" .txt.gz | sed 's/^imputed_//')
    
    echo "[$PROCESSED/$TOTAL_GWAS] Submitting task: $GWAS_NAME"
    
    # Launch a background task to process the current GWAS
    process_gwas "$gwas_file" &
    
    # Control the concurrency level
    while [ $(jobs -r | wc -l) -ge $MAX_PARALLEL_JOBS ]; do
        echo "Current concurrency: $(jobs -r | wc -l), waiting..."
        sleep 5
    done
done

# Wait for all background tasks to finish
echo "Waiting for all tasks to finish..."
wait

echo "============================================"
echo "All SPrediXcan tasks completed!"
echo "Output directory: $SPREDIXCAN_OUTPUT"
echo "Log directory: $LOGS_DIR"
echo "============================================"

# Summarise completion status
echo "Completion summary:"
for gwas_file in "${GWAS_FILES[@]}"; do
    GWAS_NAME=$(basename "$gwas_file" .txt.gz | sed 's/^imputed_//')
    OUTPUT_FILES=$(ls $SPREDIXCAN_OUTPUT/${GWAS_NAME}__PM__*.csv 2>/dev/null | wc -l)
    echo "  $GWAS_NAME: $OUTPUT_FILES/${#MODEL_FILES[@]} tissues"
done
