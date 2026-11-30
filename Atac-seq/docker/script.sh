#!/bin/bash
# ATAC-seq: quality control, alignment, removal of organelle reads, peak calling, bigWig tracks.
# Single-end files or R1/R2 pairs (…_R1_… / …_R2_… or …_R1.fastq.gz / …_R2.fastq.gz).
# Any failing step stops the analysis with a non-zero exit code.
set -o pipefail

# Parametri
DATA_DIR="/scratch" # Directory contenente i file FASTQ
GENOME_DIR="/genomes" # Directory contenente il file FASTA del genoma
OUTPUT_DIR="/scratch/results" # Directory di output fissa
THREADS=${1:-8} # Numero di thread da utilizzare

fail() { echo "Errore: $*" >&2; exit 1; }

# Trova il file FASTA del genoma nella directory /genomes
GENOME_FASTA=$(find $GENOME_DIR -maxdepth 1 \( -name "*.fa" -o -name "*.fasta" \) | head -n 1)
[ -n "$GENOME_FASTA" ] || fail "File FASTA del genoma non trovato nella directory /genomes."

# Creare directory per output
mkdir -p "$OUTPUT_DIR"
QUALITY_DIR="$OUTPUT_DIR/Quality_ATAC"
mkdir -p "$QUALITY_DIR"
PEAK_OUTPUT_DIR="$OUTPUT_DIR/peaks"
mkdir -p "$PEAK_OUTPUT_DIR"

# Step 1: Controllo della presenza dell'indice del genoma
GENOME_INDEX_DIR="$GENOME_DIR/index"
if [ ! -f "$GENOME_INDEX_DIR/genome_index.1.bt2" ]; then
    echo "Indice del genoma non trovato. Creazione in corso..."
    mkdir -p "$GENOME_INDEX_DIR"
    bowtie2-build --threads "$THREADS" "$GENOME_FASTA" "$GENOME_INDEX_DIR/genome_index" || fail "bowtie2-build"
    echo "Indice del genoma creato."
else
    echo "Indice del genoma trovato. Procedo con l'analisi."
fi

# Step 2: Rileva file FASTQ nella cartella /scratch (un elemento per campione: R1 o single-end)
mate2() { echo "$1" | sed -E 's/_R1(_|\.)/_R2\1/'; }
ALL_FASTQ=($(ls "$DATA_DIR"/*.fastq.gz 2>/dev/null))
[ ${#ALL_FASTQ[@]} -gt 0 ] || fail "Nessun file FASTQ trovato."
FASTQ_FILES=()
for F in "${ALL_FASTQ[@]}"; do
    [[ "$(basename "$F")" =~ _R2(_|\.) ]] && continue
    FASTQ_FILES+=("$F")
done
PAIR_COUNT=${#FASTQ_FILES[@]}
paired() { local m; m=$(mate2 "$1"); [ "$m" != "$1" ] && [ -f "$m" ]; }

# Step 3: Controllo di qualità (tutti i file, R1 e R2)
for FILE in "${ALL_FASTQ[@]}"; do
    gzip -t "$FILE" 2>/dev/null || fail "file compresso danneggiato o troncato: $(basename "$FILE")"
    fastqc --threads "$THREADS" -o "$QUALITY_DIR" "$FILE" || fail "FastQC non riesce a leggere $(basename "$FILE")"
done

# Step 4: Allineamento e generazione BAM file con soft clipping
for ((i=0; i<PAIR_COUNT; i++)); do
    FASTQ_FILE="${FASTQ_FILES[i]}"
    SAMPLE_NAME=$(basename "$FASTQ_FILE" | cut -d'_' -f1)
    BAM_FILE="$OUTPUT_DIR/${SAMPLE_NAME}.sorted.bam"
    NOORG_BAM_FILE="$OUTPUT_DIR/${SAMPLE_NAME}.sorted.noorg.bam"

    if paired "$FASTQ_FILE"; then
        echo "Campione $SAMPLE_NAME: paired-end"
        bowtie2 --local --threads "$THREADS" -x "$GENOME_INDEX_DIR/genome_index" \
            -1 "$FASTQ_FILE" -2 "$(mate2 "$FASTQ_FILE")" | \
        samtools view --threads "$THREADS" -bS - | \
        samtools sort --threads "$THREADS" -o "$BAM_FILE" || fail "allineamento di $SAMPLE_NAME"
    else
        echo "Campione $SAMPLE_NAME: single-end"
        bowtie2 --local --threads "$THREADS" -x "$GENOME_INDEX_DIR/genome_index" \
            -U "$FASTQ_FILE" | \
        samtools view --threads "$THREADS" -bS - | \
        samtools sort --threads "$THREADS" -o "$BAM_FILE" || fail "allineamento di $SAMPLE_NAME"
    fi

    samtools index "$BAM_FILE" || fail "samtools index $SAMPLE_NAME"

    # Rimuovi letture mitocondriali e cloroplastidiche
    samtools idxstats "$BAM_FILE" | cut -f1 | grep -v -E '^(Mt|Pt|MT|chrM|\*)$' | \
        xargs samtools view --threads "$THREADS" -b "$BAM_FILE" > "$NOORG_BAM_FILE" || fail "filtro organelli $SAMPLE_NAME"
    samtools index "$NOORG_BAM_FILE" || fail "samtools index $SAMPLE_NAME"
done

# Step 5: Chiamata dei picchi
for ((i=0; i<PAIR_COUNT; i++)); do
    FASTQ_FILE="${FASTQ_FILES[i]}"
    SAMPLE_NAME=$(basename "$FASTQ_FILE" | cut -d'_' -f1)
    NOORG_BAM_FILE="$OUTPUT_DIR/${SAMPLE_NAME}.sorted.noorg.bam"
    if paired "$FASTQ_FILE"; then FORMAT=BAMPE; else FORMAT=BAM; fi
    macs2 callpeak -t "$NOORG_BAM_FILE" -q 0.05 --broad -f "$FORMAT" -n "$SAMPLE_NAME" -B --trackline \
        --outdir "$PEAK_OUTPUT_DIR" || fail "MACS2 su $SAMPLE_NAME"
done

# Step 6: Conversione dei file bedgraph in bigwig
CHR_SIZES_FILE="$OUTPUT_DIR/chr.sizes"
bioawk -c fastx '{print $name, length($seq)}' "$GENOME_FASTA" > "$CHR_SIZES_FILE" || fail "dimensioni dei cromosomi"
for ((i=0; i<PAIR_COUNT; i++)); do
    SAMPLE_NAME=$(basename "${FASTQ_FILES[i]}" | cut -d'_' -f1)
    BEDGRAPH_FILE="$PEAK_OUTPUT_DIR/${SAMPLE_NAME}_treat_pileup.bdg"
    CLIPPED_BEDGRAPH_FILE="$PEAK_OUTPUT_DIR/${SAMPLE_NAME}_treat_pileup.clipped.sorted.bdg"
    BIGWIG_FILE="$PEAK_OUTPUT_DIR/${SAMPLE_NAME}_treat_pileup.clipped.sorted.bw"
    bedtools slop -i "$BEDGRAPH_FILE" -g "$CHR_SIZES_FILE" -b 0 | bedClip stdin "$CHR_SIZES_FILE" "$CLIPPED_BEDGRAPH_FILE" || fail "bedClip $SAMPLE_NAME"
    sort -k1,1 -k2,2n "$CLIPPED_BEDGRAPH_FILE" > "$CLIPPED_BEDGRAPH_FILE.sorted"
    bedGraphToBigWig "$CLIPPED_BEDGRAPH_FILE.sorted" "$CHR_SIZES_FILE" "$BIGWIG_FILE" || fail "bedGraphToBigWig $SAMPLE_NAME"
done

echo "Analisi ATAC-seq completata!"
