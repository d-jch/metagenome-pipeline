#!/usr/bin/env bash
# pipeline.sh — Metagenome analysis pipeline
# Usage: bash pipeline.sh -1 R1.fastq.gz -2 R2.fastq.gz -s SAMPLE_ID [-o OUTDIR]
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/config.sh"

# ── Argument parsing ──────────────────────────────────────────────────────────
usage() {
    echo "Usage: $0 -1 READ1.fastq.gz -2 READ2.fastq.gz -s SAMPLE_ID [-o OUTDIR]"
    exit 1
}

READ1=""; READ2=""; SAMPLE_ID=""

while getopts "1:2:s:o:h" opt; do
    case $opt in
        1) READ1="$OPTARG" ;;
        2) READ2="$OPTARG" ;;
        s) SAMPLE_ID="$OPTARG" ;;
        o) OUTDIR="$OPTARG" ;;
        h) usage ;;
        *) usage ;;
    esac
done

[[ -z "$READ1" || -z "$READ2" || -z "$SAMPLE_ID" ]] && usage
[[ -f "$READ1" ]] || { echo "ERROR: READ1 not found: $READ1"; exit 1; }
[[ -f "$READ2" ]] || { echo "ERROR: READ2 not found: $READ2"; exit 1; }

# ── Directory setup ───────────────────────────────────────────────────────────
SAMPLE_DIR="${OUTDIR}/${SAMPLE_ID}"
QC_DIR="${SAMPLE_DIR}/01_qc"
KRAKEN_DIR="${SAMPLE_DIR}/02_kraken2"
BRACKEN_DIR="${SAMPLE_DIR}/03_bracken"
KRONA_DIR="${SAMPLE_DIR}/04_krona"
REPORT_DIR="${SAMPLE_DIR}/report"

mkdir -p "$QC_DIR" "$KRAKEN_DIR" "$BRACKEN_DIR" "$KRONA_DIR" "$REPORT_DIR"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
log "Starting pipeline for sample: $SAMPLE_ID"

# ── Step 1: QC ────────────────────────────────────────────────────────────────
log "Step 1/4: fastp QC + adapter trimming"
fastp \
    --in1  "$READ1" \
    --in2  "$READ2" \
    --out1 "${QC_DIR}/${SAMPLE_ID}_clean_R1.fastq.gz" \
    --out2 "${QC_DIR}/${SAMPLE_ID}_clean_R2.fastq.gz" \
    --json "${QC_DIR}/${SAMPLE_ID}_fastp.json" \
    --html "${QC_DIR}/${SAMPLE_ID}_fastp.html" \
    --thread "$THREADS" \
    --detect_adapter_for_pe \
    --qualified_quality_phred 20 \
    --length_required 50 \
    2>"${QC_DIR}/${SAMPLE_ID}_fastp.log"

# ── Step 2: Kraken2 ───────────────────────────────────────────────────────────
log "Step 2/4: Kraken2 classification"
kraken2 \
    --db "$KRAKEN2_DB" \
    --threads "$THREADS" \
    --paired \
    --gzip-compressed \
    --report "${KRAKEN_DIR}/${SAMPLE_ID}_kraken2.report" \
    --output "${KRAKEN_DIR}/${SAMPLE_ID}_kraken2.output" \
    "${QC_DIR}/${SAMPLE_ID}_clean_R1.fastq.gz" \
    "${QC_DIR}/${SAMPLE_ID}_clean_R2.fastq.gz" \
    2>"${KRAKEN_DIR}/${SAMPLE_ID}_kraken2.log"

# ── Step 3: Bracken ───────────────────────────────────────────────────────────
log "Step 3/4: Bracken abundance estimation"
for LEVEL in S G; do
    bracken \
        -d "$BRACKEN_DB" \
        -i "${KRAKEN_DIR}/${SAMPLE_ID}_kraken2.report" \
        -o "${BRACKEN_DIR}/${SAMPLE_ID}_bracken_${LEVEL}.tsv" \
        -w "${BRACKEN_DIR}/${SAMPLE_ID}_bracken_${LEVEL}.report" \
        -r "$READ_LEN" \
        -l "$LEVEL" \
        -t "$MIN_BRACKEN_READS" \
        2>"${BRACKEN_DIR}/${SAMPLE_ID}_bracken_${LEVEL}.log" || true
done

# ── Step 4: Krona ─────────────────────────────────────────────────────────────
log "Step 4/4: Krona taxonomy chart"
python3 "${SCRIPT_DIR}/report/kraken2_to_krona.py" \
    "${KRAKEN_DIR}/${SAMPLE_ID}_kraken2.report" \
    "${KRONA_DIR}/${SAMPLE_ID}_krona_input.tsv"

ktImportText \
    -o "${KRONA_DIR}/${SAMPLE_ID}_krona.html" \
    "${KRONA_DIR}/${SAMPLE_ID}_krona_input.tsv" \
    2>"${KRONA_DIR}/${SAMPLE_ID}_krona.log"

# ── Generate HTML report ──────────────────────────────────────────────────────
log "Generating HTML report"
python3 "${SCRIPT_DIR}/report/generate_report.py" \
    --sample       "$SAMPLE_ID" \
    --fastp-json   "${QC_DIR}/${SAMPLE_ID}_fastp.json" \
    --bracken-s    "${BRACKEN_DIR}/${SAMPLE_ID}_bracken_S.tsv" \
    --bracken-g    "${BRACKEN_DIR}/${SAMPLE_ID}_bracken_G.tsv" \
    --krona-html   "${KRONA_DIR}/${SAMPLE_ID}_krona.html" \
    --kraken-report "${KRAKEN_DIR}/${SAMPLE_ID}_kraken2.report" \
    --output       "${REPORT_DIR}/${SAMPLE_ID}_report.html"

log "Done! Report: ${REPORT_DIR}/${SAMPLE_ID}_report.html"
