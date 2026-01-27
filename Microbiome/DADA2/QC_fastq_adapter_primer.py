#!/usr/bin/env python3
"""
QC_fastq_adapter_primer.py - scan paired FASTQ files for given primers in first 10000 reads

- Scans all fastq/*_1.fastq.gz and *_2.fastq.gz in current dir
- Checks for both FORWARD (338F) and REVERSE (806R) primers in both mates, within the first 50 bases.
- Reports: hits/avg index for both primers on every file, rounded to 1 decimal.
"""
import gzip
import glob
import os
import re
import sys

# Primer sequences
def non_atgc_to_N(seq):
    return ''.join([base if base in 'ATGC' else 'N' for base in seq])

primer_F = non_atgc_to_N(sys.argv[1])  # 341F CCTACGGGDGGCWGCAG 
primer_R = non_atgc_to_N(sys.argv[2]) # 799F "AACMGGATTAGATA") # 1115R # GGACTACHVGGGTWTCTAAT
sample_size = 1000

# Reverse complement helper
def revcomp(seq):
    comp = str.maketrans('ACGTN', 'TGCAN')
    return seq.translate(comp)[::-1]

def primer_to_regex(primer):
    return primer.replace('N', '.')

def find_primer_positions(seq, primer_regex):
    return [m.start() for m in re.finditer(primer_regex, seq)]

def count_primers_in_fastq(fq_path, primerA, primerB):

    check_len = 1000
    # Check both primerA and primerB (and their revcomp) in each read
    primerA_re = primer_to_regex(primerA)
    rc_primerA_re = primer_to_regex(revcomp(primerA))
    primerB_re = primer_to_regex(primerB)
    rc_primerB_re = primer_to_regex(revcomp(primerB))
    countA = countB = 0
    positionsA = []
    positionsB = []
    with gzip.open(fq_path, 'rt') as fq:
        
        
        line_idx = 0
        for line in fq:
            line_idx += 1
            if line_idx % 4 == 2:  # sequence line
                seq = line.strip().upper()
                

                #if "_1" in fq_path and seq[28:31]=="GTG":
                #    print(seq[28:50] + " - GTGYCAGCMGCCGCGGTAA")
                

                posA = [m.start() for m in re.finditer(primerA_re, seq[:check_len])] + \
                       [m.start() for m in re.finditer(rc_primerA_re, seq[:check_len])]
                posB = [m.start() for m in re.finditer(primerB_re, seq[:check_len])] + \
                       [m.start() for m in re.finditer(rc_primerB_re, seq[:check_len])]
                if posA:
                    countA += 1
                    positionsA.append(min(posA) + 1)  # 1-based
                if posB:
                    countB += 1
                    positionsB.append(min(posB) + 1)
                if (line_idx // 4) >= sample_size:
                    break
    avgA = round(sum(positionsA)/len(positionsA), 1) if positionsA else None
    avgB = round(sum(positionsB)/len(positionsB), 1) if positionsB else None
    return countA, avgA, countB, avgB

if __name__ == "__main__":
    fq_files = sorted(glob.glob("fastq_rc/*.fastq.gz"))
    #print(f"Checking {len(fq_files)} fastq files; forward and reverse primers in all files.")

    results = []
    for fq in fq_files:
        hitsF, avgF, hitsR, avgR = count_primers_in_fastq(fq, primer_F, primer_R)
        #print(f"{os.path.basename(fq)}: FWD hits {hitsF} (avg idx: {avgF}), REV hits {hitsR} (avg idx: {avgR}) in first {sample_size} reads")
        fqtype = ('F' if '_1' in fq else 'R')  # for easy reference
        results.append((os.path.basename(fq), fqtype, hitsF, avgF, hitsR, avgR))
        

    print("\nSummary (file, F/R, hitsF, avgF, hitsR, avgR):")
    # Print all _1 first, then _2, sorted alphabetically within each group
    results_sorted = sorted(results, key=lambda x: (0 if '_1' in x[0] else 1, x[0]))
    for rec in results_sorted:
        print('\t'.join([str(x) for x in rec]))
