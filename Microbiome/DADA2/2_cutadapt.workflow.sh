#!/bin/bash
# Run cutadapt on all paired fastq files in fastq/, saving trimmed files to fastq_cutadapt/
# Assumes cutadapt is in your PATH
# Uses V3-V4 primers from your protocol

FORWARD_PRIMER="GTGYCAGCMGCCGCGGTAA"
REVERSE_PRIMER="GGACTACNVGGGTWTCTAAT"
#-g CAGCMGCCGCGGTAAT 
IN_DIR="fastq_rc"
OUT_DIR="fastq_cutadapt"
mkdir -p "$OUT_DIR"

# Paired-end processing
run_all=true  # Set to false to process only the first pair

first=true
for fq1 in "$IN_DIR"/*_1.fastq.gz; do
    fq2="${fq1/_1.fastq.gz/_2.fastq.gz}"
    sample=$(basename "$fq1" | sed 's/_1.fastq.gz//')
    out1="$OUT_DIR/${sample}_1.fastq.gz"
    out2="$OUT_DIR/${sample}_2.fastq.gz"
    log="$OUT_DIR/${sample}.cutadapt.log"
    echo "Processing paired-end $sample..."
    cutadapt -j 64 --discard-untrimmed \
      -g "$FORWARD_PRIMER" -G "$REVERSE_PRIMER" \
      -o "$out1" -p "$out2" \
      "$fq1" "$fq2" > "$log" 2>&1
    if ! "$run_all" && "$first"; then
      break
    fi
    first=false
  done

# Single-end processing
for fq in "$IN_DIR"/*.fastq.gz; do
    fq_base=$(basename "$fq")
    # Skip files already handled as paired (_1/_2)
    if [[ "$fq_base" == *_1.fastq.gz ]] || [[ "$fq_base" == *_2.fastq.gz ]]; then
        continue
    fi
    sample=$(basename "$fq" | sed 's/.fastq.gz//')
    out="$OUT_DIR/${sample}.fastq.gz"
    log="$OUT_DIR/${sample}.cutadapt.log"
    echo "Processing single-end $sample..."
    cutadapt -j 64 --discard-untrimmed \
      -g "$FORWARD_PRIMER" \
      -o "$out" \
      "$fq" > "$log" 2>&1
  done

 echo "All files processed. Trimmed files and logs in $OUT_DIR/"

