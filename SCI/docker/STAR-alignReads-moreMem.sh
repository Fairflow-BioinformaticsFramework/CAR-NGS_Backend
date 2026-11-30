#!/bin/bash
# Align the trimmed reads of every sample with STAR.
# The genome is loaded by each STAR run (no shared memory: inside a container with a memory limit the shared-memory
# loading never completes and STAR waits forever). It needs about 60 GB of RAM for the human+mouse index.
# Threads: $THREADS if set, otherwise all the CPUs of the container. Any failure stops the pipeline.
INPUT=$1
INDEX=$2
OUTPUT=$3
THREADS=${THREADS:-$(nproc)}
STAR=/home/STAR-2.5.1b/source/STAR

n=0
for FILE in $(ls "$INPUT" | grep "[.]fq[.]gz$"); do
    SAMPLE=$(basename "$FILE" _trimmed.fq.gz)
    "$STAR" \
        --runThreadN "$THREADS" \
        --genomeDir "$INDEX" \
        --genomeLoad NoSharedMemory \
        --readFilesIn "$INPUT/$FILE" \
        --readFilesCommand zcat \
        --outFileNamePrefix "$OUTPUT/$SAMPLE." \
        --outSAMtype BAM Unsorted \
        --outSAMstrandField intronMotif \
      || { echo "ERROR: STAR failed on $SAMPLE (it needs about 60 GB of RAM)" >&2; exit 1; }
    n=$((n + 1))
done
[ "$n" -gt 0 ] || { echo "ERROR: no trimmed reads (*.fq.gz) in $INPUT" >&2; exit 1; }
