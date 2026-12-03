#!/usr/bin/env bash
# =============================================================================
# 01 GWAS | Impute summary statistics to the GTEx reference panel
# -----------------------------------------------------------------------------
# Purpose : Run the summary-gwas-imputation pipeline on harmonised GWAS files.
# Inputs  : harmonised GWAS (output of 02_convert_and_harmonize.sh)
# Outputs : processed summary statistics for MetaXcan
# Paper   : Methods 2.1
# Origin  : author's original analysis script (output/impute/imput.sh)
# =============================================================================
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "$ROOT/config/paths.sh"

# Set paths
GWAS_TOOLS=$GWAS_TOOLS
DATA=$DATA
OUTPUT=$DERIVED
HARMONIZED_DIR="$OUTPUT/harmonized_gwas"

# === Fix: thoroughly clean up the environment ===
echo "=== Environment cleanup ==="
pkill -f gwas_summary_imputation 2>/dev/null
pkill -f parallel 2>/dev/null
pkill -f "timeout 1800" 2>/dev/null
sleep 5

# Clear the system cache
sync
echo 3 | sudo tee /proc/sys/vm/drop_caches > /dev/null 2>&1

# Safe parallelism
SAFE_PARALLEL=2

# Automatically collect all files in the harmonized_gwas directory
echo "Scanning the harmonized_gwas directory..."
GWAS_FILES=()
for file in "$HARMONIZED_DIR"/*_hg38.txt.gz; do
    if [ -f "$file" ]; then
        filename=$(basename "$file")
        # Strip the _hg38.txt.gz suffix to obtain the base filename
        gwas_name="${filename%_hg38.txt.gz}"
        GWAS_FILES+=("$gwas_name")
        echo "Found file: $gwas_name"
    fi
done

# Check whether any files were found
if [ ${#GWAS_FILES[@]} -eq 0 ]; then
    echo "Error: no _hg38.txt.gz files were found in $HARMONIZED_DIR"
    exit 1
fi

echo "Found ${#GWAS_FILES[@]} GWAS files to process"

# Create the necessary output directories
mkdir -p $OUTPUT/summary_imputation
mkdir -p $OUTPUT/processed_summary_imputation

echo "=== Resuming imputation tasks ==="
echo "Start time: $(date)"
echo "System memory: $(free -h | awk 'NR==2{print $2}')"
echo "Available memory: $(free -h | awk 'NR==2{print $7}')"
echo "Parallel jobs: $SAFE_PARALLEL"

# Track progress based on actual files
COMPLETED_TASKS=$(find $OUTPUT/summary_imputation -name "*.gz" -type f 2>/dev/null | wc -l)
TOTAL_TASKS=$(( ${#GWAS_FILES[@]} * 22 * 10 ))
REMAINING_TASKS=$((TOTAL_TASKS - COMPLETED_TASKS))

echo "Files actually completed: $COMPLETED_TASKS"
echo "Total tasks: $TOTAL_TASKS"
echo "Remaining tasks: $REMAINING_TASKS"
if [ $TOTAL_TASKS -gt 0 ]; then
    echo "Progress: $((COMPLETED_TASKS * 100 / TOTAL_TASKS))%"
fi

# Simplified memory monitoring
monitor_memory() {
    while true; do
        AVAILABLE_MB=$(free -m | awk 'NR==2{print $7}')
        if [ $AVAILABLE_MB -lt 300 ]; then
            echo "⚠️  Low memory: ${AVAILABLE_MB}MB"
            sleep 30
        else
            sleep 15
        fi
    done
}

# Start memory monitoring
monitor_memory &
MONITOR_PID=$!

# Function to process a single task
process_gwas() {
    local gwas_file=$1
    local chromosome=$2
    local sub_batch=$3
    
    # Build the output filename
    output_file="${gwas_file}_chr${chromosome}_sb${sub_batch}_reg0.1_ff0.01_by_region.txt.gz"
    output_path="$OUTPUT/summary_imputation/$output_file"
    
    # Check whether the output file already exists
    if [ -f "$output_path" ] && [ -s "$output_path" ]; then
        echo "Skipping: $gwas_file - chr$chromosome,sb$sub_batch"
        return 0
    fi
    
    echo "[$(date +%H:%M:%S)] Starting: $gwas_file - chr$chromosome,sb$sub_batch"
    
    # Run imputation with a timeout
    timeout 3600 python $GWAS_TOOLS/gwas_summary_imputation.py \
        -by_region_file $DATA/eur_ld.bed.gz \
        -gwas_file $HARMONIZED_DIR/${gwas_file}_hg38.txt.gz \
        -parquet_genotype $DATA/reference_panel_1000G/chr${chromosome}.variants.parquet \
        -parquet_genotype_metadata $DATA/reference_panel_1000G/variant_metadata.parquet \
        -window 100000 \
        -parsimony 7 \
        -chromosome $chromosome \
        -regularization 0.1 \
        -frequency_filter 0.01 \
        -sub_batches 10 \
        -sub_batch $sub_batch \
        --standardise_dosages \
        -output $output_path
    
    local exit_code=$?
    
    if [ $exit_code -eq 0 ]; then
        echo "✅ Done: $gwas_file - chr$chromosome,sb$sub_batch"
    elif [ $exit_code -eq 124 ]; then
        echo "⏰ Timeout: $gwas_file - chr$chromosome,sb$sub_batch"
        [ -f "$output_path" ] && rm "$output_path"
    else
        echo "❌ Failed: $gwas_file - chr$chromosome,sb$sub_batch (exit code: $exit_code)"
        [ -f "$output_path" ] && rm "$output_path"
    fi
    
    return $exit_code
}

export -f process_gwas
export GWAS_TOOLS DATA OUTPUT HARMONIZED_DIR

echo "=== Starting imputation resume ==="

# Use GNU Parallel and create a new joblog
for gwas in "${GWAS_FILES[@]}"; do
    for chromosome in {1..22}; do
        for sub_batch in {0..9}; do
            echo "$gwas $chromosome $sub_batch"
        done
    done
done | parallel -j $SAFE_PARALLEL --colsep ' ' --joblog new_imputation_joblog.txt \
    --progress --eta \
    "process_gwas {1} {2} {3}"

# Stop memory monitoring
kill $MONITOR_PID 2>/dev/null

echo "First-stage imputation complete!"
echo "Completion time: $(date)"

# Merge results
echo "=== Starting to merge imputation results ==="
for gwas in "${GWAS_FILES[@]}"; do
    echo "Merging: $gwas"
    python $GWAS_TOOLS/gwas_summary_imputation_postprocess.py \
        -gwas_file $HARMONIZED_DIR/${gwas}_hg38.txt.gz \
        -folder $OUTPUT/summary_imputation \
        -pattern "${gwas}.*" \
        -parsimony 7 \
        -output $OUTPUT/processed_summary_imputation/imputed_${gwas}.txt.gz && \
    echo "✅ Merge complete: $gwas" || \
    echo "❌ Merge failed: $gwas"
done

echo "=== All tasks complete ==="
echo "End time: $(date)"
