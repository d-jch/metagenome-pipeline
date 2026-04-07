#!/usr/bin/env bash
# config.sh — Edit these paths before running the pipeline

# ── Database paths ────────────────────────────────────────────────────────────
# Kraken2 standard database directory
# Build: kraken2-build --standard --db $KRAKEN2_DB
# Or download prebuilt: https://benlangmead.github.io/aws-indexes/k2
# Note: standard DB already includes the human genome.
KRAKEN2_DB="/data/databases/kraken2/standard"

# Bracken database (built from Kraken2 DB)
# Build: bracken-build -d $KRAKEN2_DB -t $THREADS -l $READ_LEN
BRACKEN_DB="$KRAKEN2_DB"

# ── Tool parameters ───────────────────────────────────────────────────────────
THREADS=16
READ_LEN=150          # sequencing read length (for Bracken -r)
MIN_BRACKEN_READS=10  # minimum reads to report a taxon

# ── Output ────────────────────────────────────────────────────────────────────
OUTDIR="./results"
