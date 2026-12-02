#!/usr/bin/env bash
# ==============================================================================
# Comparative Benchmarking Commands (Single-Threaded, /usr/bin/time -v)
# ==============================================================================
# 1. Bowtie2 (v2.5.1) Host-Depletion Baseline (Sample FR-723, GRCh38 index):
#    /usr/bin/time -v bowtie2 -p 1 -x /path/to/GRCh38_index \
#      -1 FR-723_R1.fastq.gz -2 FR-723_R2.fastq.gz \
#      --un-conc-gz FR-723_host_depleted_R%.fastq.gz -S /dev/null \
#      2> bowtie_FR723_stats.txt
#
# 2. Mash Screen (v2.3) Cohort Benchmark (below):
# ==============================================================================

set -euo pipefail
export PATH="$HOME/tools/mash-Linux64-v2.3:$PATH"

REF_SKETCH="fnucleatum_ref.msh"
COHORT_DIR="cohort_data"
OUT_DIR="mash_benchmark_results"
THREADS=1

mkdir -p "$OUT_DIR/logs" "$OUT_DIR/raw"
SUMMARY_FILE="$OUT_DIR/mash_cohort_summary.tsv"

echo -e "Patient_ID\tIdentity\tShared_Hashes\tMedian_Multiplicity\tP_Value\tPeak_RAM_MB\tWall_Clock_Time" > "$SUMMARY_FILE"

for PATIENT_DIR in "$COHORT_DIR"/FR-*; do
    [[ -d "$PATIENT_DIR" ]] || continue
    PATIENT_ID=$(basename "$PATIENT_DIR")
    STOOL_FASTQ=$(find "$PATIENT_DIR" -maxdepth 1 -name "*combined_stool.fastq*" | head -n 1)

    if [[ -z "$STOOL_FASTQ" ]]; then
        echo "[$PATIENT_ID] Skipped: Missing combined_stool.fastq"
        continue
    fi

    echo "[$PATIENT_ID] Screening $(basename "$STOOL_FASTQ")..."
    /usr/bin/time -v mash screen -p "$THREADS" "$REF_SKETCH" "$STOOL_FASTQ" \
        > "$OUT_DIR/raw/${PATIENT_ID}.tsv" \
        2> "$OUT_DIR/logs/${PATIENT_ID}.time.log"

    RAM_KB=$(grep "Maximum resident set size" "$OUT_DIR/logs/${PATIENT_ID}.time.log" | awk '{print $NF}')
    RAM_MB=$(awk "BEGIN {printf \"%.2f\", $RAM_KB / 1024}")
    ELAPSED=$(grep "Elapsed (wall clock)" "$OUT_DIR/logs/${PATIENT_ID}.time.log" | awk '{print $NF}')

    if [[ -s "$OUT_DIR/raw/${PATIENT_ID}.tsv" ]]; then
        read -r IDENT HASHES MULT PVAL _ < "$OUT_DIR/raw/${PATIENT_ID}.tsv"
    else
        IDENT="0.0"; HASHES="0/1000"; MULT="0"; PVAL="1.0"
    fi

    echo -e "${PATIENT_ID}\t${IDENT}\t${HASHES}\t${MULT}\t${PVAL}\t${RAM_MB}\t${ELAPSED}" >> "$SUMMARY_FILE"
done

echo "Done! Results saved to $SUMMARY_FILE"
