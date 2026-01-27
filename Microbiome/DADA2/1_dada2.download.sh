#!/bin/bash
# DADA2 16S Microbiome Analysis Workflow
# This script downloads all samples and runs DADA2 analysis on them together

# sudo mount -t tmpfs -o size=110000m tmpfs ramdisk/

set -e  # Exit on error

# ============================================================================
# Configuration
# ============================================================================
SAMPLES_TSV="samples.tsv"
FASTQ_DIR="fastq"
DOWNLOAD_DIR="ramdisk"
OUTPUT_DIR="dada2_output"
FASTQC_DIR="fastqc"
THREADS=70

# Create directories
mkdir -p "$DOWNLOAD_DIR"
mkdir -p "$FASTQ_DIR"
mkdir -p "$OUTPUT_DIR"
mkdir -p "$FASTQC_DIR"


# Step 1: Generate sample list from samples.tsv
if [ ! -f "$SAMPLES_TSV" ]; then
    echo "ERROR: $SAMPLES_TSV not found!" >&2
    exit 1
fi
# Extract the first column minus the header for sample names
SAMPLE_LIST=$(tail -n +2 "$SAMPLES_TSV" | cut -f1)
TOTAL_SAMPLES=$(echo "$SAMPLE_LIST" | wc -l)
echo "Found $TOTAL_SAMPLES samples to process."

CURRENT=0
echo "$SAMPLE_LIST" | while read -r SAMPLE; do
    CURRENT=$((CURRENT + 1))
    echo "[$CURRENT/$TOTAL_SAMPLES] Processing $SAMPLE..."
    FQ1_GZ="$FASTQ_DIR/${SAMPLE}_1.fastq.gz"
    FQ2_GZ="$FASTQ_DIR/${SAMPLE}_2.fastq.gz"
    if [ -f "$FQ1_GZ" ] && [ -f "$FQ2_GZ" ]; then
        echo "  -> Compressed fastq files found in $FASTQ_DIR, skipping download."
        continue
    fi
    # Download if the gzipped fastqs are not present
    echo "  -> Running fasterq-dump into $DOWNLOAD_DIR..."
    fasterq-dump --temp ramdisk/ $SAMPLE --threads $THREADS -O ramdisk/
    
    # Gzip and process fastq files according to end type
    if [ -f "$DOWNLOAD_DIR/${SAMPLE}_1.fastq" ] && [ -f "$DOWNLOAD_DIR/${SAMPLE}_2.fastq" ]; then
        # Paired-end
        pigz --keep "$DOWNLOAD_DIR/${SAMPLE}_1.fastq"
        pigz --keep "$DOWNLOAD_DIR/${SAMPLE}_2.fastq"
        mv "$DOWNLOAD_DIR/${SAMPLE}_1.fastq.gz" "$FASTQ_DIR/"
        mv "$DOWNLOAD_DIR/${SAMPLE}_2.fastq.gz" "$FASTQ_DIR/"
        fastqc -t $THREADS -o $FASTQC_DIR "$DOWNLOAD_DIR/${SAMPLE}_1.fastq" "$DOWNLOAD_DIR/${SAMPLE}_2.fastq"
        rm -rf "$DOWNLOAD_DIR/${SAMPLE}_1.fastq" "$DOWNLOAD_DIR/${SAMPLE}_2.fastq"
    elif [ -f "$DOWNLOAD_DIR/${SAMPLE}.fastq" ]; then
        # Single-end only if plain file exists
        pigz --keep "$DOWNLOAD_DIR/${SAMPLE}.fastq"
        mv "$DOWNLOAD_DIR/${SAMPLE}.fastq.gz" "$FASTQ_DIR/"
        fastqc -t $THREADS -o $FASTQC_DIR "$DOWNLOAD_DIR/${SAMPLE}.fastq"
        rm -rf "$DOWNLOAD_DIR/${SAMPLE}.fastq"
    fi
    echo "  -> Download and compression complete for $SAMPLE."

done

multiqc -o $FASTQC_DIR $FASTQC_DIR -n fastqc_multiqc

echo ""
echo "All samples downloaded successfully!"
echo "FastQC reports generated in $FASTQC_DIR"
echo "MultiQC report generated in $FASTQC_DIR/fastqc_multiqc.html"