#!/usr/bin/env bash
# =============================================================================
# 02 TWAS | Run S-MultiXcan (multi-tissue joint association)
# -----------------------------------------------------------------------------
# Purpose : Batch runner for SMutiXcan.py with GNU parallel.
# Inputs  : S-PrediXcan outputs per tissue
# Outputs : cross-tissue joint association results
# Paper   : Methods 2.1
# Origin  : author's original analysis script (output/mulxcan.sh)
# =============================================================================
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "$ROOT/config/paths.sh"

# ============================================
# Parallel SMultiXcan batch-processing script
# Use GNU Parallel to process multiple GWAS files concurrently
# ============================================

# Set paths
METAXCAN=$METAXCAN_DIR/software
OUTPUT=$DERIVED

# Directory settings
GWAS_DIR=$OUTPUT/processed_summary_imputation
SPREDIXCAN_DIR=$OUTPUT/spredixcan/eqtl
SMULTIXCAN_OUTPUT=$OUTPUT/smultixcan/eqtl

# Log directory
LOGS_DIR=$OUTPUT/logs/smultixcan_parallel
mkdir -p $SMULTIXCAN_OUTPUT
mkdir -p $LOGS_DIR

# Covariance file
SNP_COVARIANCE_FILE=$DATA/models/gtex_v8_expression_mashr_snp_smultixcan_covariance.txt.gz

# Check whether GNU Parallel is installed
if ! command -v parallel &> /dev/null; then
    echo "Error: GNU Parallel is required"
    echo "Install command: sudo apt-get install parallel"
    exit 1
fi

echo "Checking required files..."
echo "============================================"

# Check the covariance file
if [ ! -f "$SNP_COVARIANCE_FILE" ]; then
    echo "Error: covariance file not found: $SNP_COVARIANCE_FILE"
    exit 1
fi

# Check directories
if [ ! -d "$SPREDIXCAN_DIR" ]; then
    echo "Error: SPrediXcan results directory not found"
    exit 1
fi

if [ ! -d "$GWAS_DIR" ]; then
    echo "Error: GWAS file directory not found"
    exit 1
fi

# Create the task list file
TASK_FILE="$LOGS_DIR/tasks.txt"
> "$TASK_FILE"

echo "Generating task list..."
echo "============================================"

# Generate all tasks
for gwas_file in $GWAS_DIR/imputed_*.txt.gz; do
    [ ! -f "$gwas_file" ] && continue
    GWAS_NAME=$(basename "$gwas_file" .txt.gz | sed 's/^imputed_//')
    
    # Check whether corresponding SPrediXcan results exist
    SPREDIXCAN_FILES_COUNT=$(ls $SPREDIXCAN_DIR/${GWAS_NAME}__PM__*.csv 2>/dev/null | wc -l)
    
    if [ $SPREDIXCAN_FILES_COUNT -eq 0 ]; then
        echo "Skipping $GWAS_NAME (no SPrediXcan results)" >> "$LOGS_DIR/skipped.log"
        continue
    fi
    
    # Output file path
    OUTPUT_FILE="$SMULTIXCAN_OUTPUT/${GWAS_NAME}_smultixcan.txt"
    
    # Write to the task file
    echo "$gwas_file $GWAS_NAME $OUTPUT_FILE" >> "$TASK_FILE"
done

TOTAL_TASKS=$(wc -l < "$TASK_FILE" 2>/dev/null || echo 0)

if [ $TOTAL_TASKS -eq 0 ]; then
    echo "No tasks to process"
    exit 0
fi

echo "Total tasks: $TOTAL_TASKS"
echo "Task file: $TASK_FILE"

# Function to process a single task
process_smultixcan() {
    local gwas_file=$1
    local gwas_name=$2
    local output_file=$3
    
    local log_file="$LOGS_DIR/${gwas_name}.log"
    
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] Processing started: $gwas_name" > "$log_file"
    echo "GWAS file: $(basename "$gwas_file")" >> "$log_file"
    echo "Output file: $(basename "$output_file")" >> "$log_file"
    
    # Count the SPrediXcan files
    local spredixcan_files=$(ls $SPREDIXCAN_DIR/${gwas_name}__PM__*.csv 2>/dev/null | wc -l)
    echo "Number of SPrediXcan result files: $spredixcan_files" >> "$log_file"
    
    START_TIME=$(date +%s)
    
    # Run SMultiXcan
    python $METAXCAN/SMulTiXcan.py \
        --models_folder $DATA/models/eqtl/mashr \
        --models_name_pattern "mashr_(.*).db" \
        --snp_covariance "$SNP_COVARIANCE_FILE" \
        --metaxcan_folder "$SPREDIXCAN_DIR" \
        --metaxcan_filter "${gwas_name}__PM__(.*).csv" \
        --metaxcan_file_name_parse_pattern "(.*)__PM__(.*).csv" \
        --gwas_file "$gwas_file" \
        --snp_column panel_variant_id \
        --effect_allele_column effect_allele \
        --non_effect_allele_column non_effect_allele \
        --zscore_column zscore \
        --keep_non_rsid \
        --model_db_snp_key varID \
        --cutoff_condition_number 30 \
        --verbosity 3 \
        --throw \
        --output "$output_file" >> "$log_file" 2>&1
    
    EXIT_CODE=$?
    
    END_TIME=$(date +%s)
    ELAPSED_TIME=$((END_TIME - START_TIME))
    
    if [ $EXIT_CODE -eq 0 ] && [ -f "$output_file" ] && [ -s "$output_file" ]; then
        local output_lines=$(tail -n +2 "$output_file" | wc -l 2>/dev/null || echo 0)
        echo "[$(date '+%Y-%m-%d %H:%M:%S')] ✓ Success: $gwas_name" >> "$log_file"
        echo "Elapsed time: ${ELAPSED_TIME} s" >> "$log_file"
        echo "Number of output genes: $output_lines" >> "$log_file"
        echo "SUCCESS:$gwas_name:$ELAPSED_TIME:$output_lines"
    else
        echo "[$(date '+%Y-%m-%d %H:%M:%S')] ✗ Failed: $gwas_name" >> "$log_file"
        echo "Exit code: $EXIT_CODE" >> "$log_file"
        echo "Elapsed time: ${ELAPSED_TIME} s" >> "$log_file"
        echo "FAILED:$gwas_name:$ELAPSED_TIME:$EXIT_CODE"
    fi
}

# Export functions and variables
export -f process_smultixcan
export DATA METAXCAN OUTPUT SPREDIXCAN_DIR SMULTIXCAN_OUTPUT LOGS_DIR SNP_COVARIANCE_FILE

# Process in parallel with GNU Parallel
echo ""
echo "Starting parallel processing..."
echo "============================================"

# Set the parallelism according to the number of CPU cores
CPU_CORES=4
PARALLEL_JOBS=$CPU_CORES  # Each SMultiXcan task uses multiple cores, so do not set this too high

echo "CPU cores: $CPU_CORES"
echo "Parallel jobs: $PARALLEL_JOBS"

# Run parallel processing
cat "$TASK_FILE" | parallel --colsep ' ' \
    --joblog "$LOGS_DIR/joblog.txt" \
    --progress \
    --bar \
    --eta \
    -j $PARALLEL_JOBS \
    "process_smultixcan {1} {2} {3}"

echo "============================================"
echo "Parallel processing complete!"

# Summarise results
echo ""
echo "Processing summary:"
echo "============================================"

SUCCESS_COUNT=$(grep -c "^SUCCESS:" "$LOGS_DIR/joblog.txt" 2>/dev/null || echo 0)
FAILED_COUNT=$(grep -c "^FAILED:" "$LOGS_DIR/joblog.txt" 2>/dev/null || echo 0)

echo "Succeeded: $SUCCESS_COUNT"
echo "Failed: $FAILED_COUNT"
echo "Total tasks: $TOTAL_TASKS"
echo ""

# Display statistics for successful tasks
if [ $SUCCESS_COUNT -gt 0 ]; then
    echo "Successful task statistics:"
    echo "----------------------------------------"
    grep "^SUCCESS:" "$LOGS_DIR/joblog.txt" | while read line; do
        IFS=':' read -r tag gwas_name elapsed_time gene_count <<< "$line"
        echo "  $gwas_name: ${elapsed_time} s, ${gene_count} genes"
    done
fi

# Display failed tasks
if [ $FAILED_COUNT -gt 0 ]; then
    echo ""
    echo "Failed tasks (first 10):"
    echo "----------------------------------------"
    grep "^FAILED:" "$LOGS_DIR/joblog.txt" | head -10 | while read line; do
        IFS=':' read -r tag gwas_name elapsed_time exit_code <<< "$line"
        echo "  $gwas_name: ${elapsed_time} s, exit code: $exit_code"
    done
    
    # Create a failed-task list for reruns
    FAILED_LIST="$LOGS_DIR/failed_tasks.txt"
    > "$FAILED_LIST"
    grep "^FAILED:" "$LOGS_DIR/joblog.txt" | cut -d':' -f2 > "$FAILED_LIST"
    echo ""
    echo "Failed-task list: $FAILED_LIST"
fi

echo "============================================"
echo "Output directory: $SMULTIXCAN_OUTPUT"
echo "Log directory: $LOGS_DIR"
