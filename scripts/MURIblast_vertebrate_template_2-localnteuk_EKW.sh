#!/bin/bash

# Change to the directory containing the BLAST database
cd /Users/Eldridge/Desktop/z.Scripps_Postdoc_work/MURI_pipeline/vert_mito_blastdb

# Update PATH to include BLAST+ binaries
PATH=$PATH:/Users/Eldridge/opt/anaconda3/envs/MURI/bin/

# DB and I/O paths (rewritten at stage time by R)
BLAST_DB='/Users/Eldridge/Desktop/z.Scripps_Postdoc_work/MURI_pipeline/vert_mito_blastdb/vertebrate_mito_blast'
QUERY_FASTA='/Users/Eldridge/Desktop/z.Scripps_Postdoc_work/MURI_pipeline/21Winter25_results/output/seqs_to_annotate.fasta'
BLAST_OUTPUT='/Users/Eldridge/Desktop/z.Scripps_Postdoc_work/MURI_pipeline/21Winter25_results/output/new_annotations.txt'

# BLAST PARAMETERS
PERCENT_IDENTITY="90"
WORD_SIZE="20"
EVALUE="1e-30"
MAXIMUM_MATCHES="50"
CULLING="100"

# Negative taxid list (rewritten at stage time by R)
NEGATIVE_TAXIDLIST='/Users/Eldridge/Desktop/z.Scripps_Postdoc_work/MURI_pipeline/MURI_taxids_to_exclude.txt'

# Build a clean taxid list file for BLAST.
# BLAST's -negative_taxidlist expects a file with one taxid per line.
# We strip comments, blank lines, and whitespace so the user's source file
# can be more flexibly formatted.
# Why not use -negative_taxids (inline)? With ~130+ taxids the inline form
# can exceed BLAST's argument-length limit and silently produce no output.
# The file form has no such limit.
NEGATIVE_TAXIDS_OPTION=""
if [ -n "$NEGATIVE_TAXIDLIST" ] && [ -f "$NEGATIVE_TAXIDLIST" ]; then
    CLEAN_TAXIDS_FILE=$(mktemp -t cleanedtaxids.XXXXXX)
    # Keep only digits per line; drop empties; one taxid per line
    grep -o '^[^#]*' "$NEGATIVE_TAXIDLIST" \
      | tr ',' '\n' \
      | sed 's/[[:space:]]//g' \
      | grep -E '^[0-9]+$' \
      > "$CLEAN_TAXIDS_FILE"
    if [ -s "$CLEAN_TAXIDS_FILE" ]; then
        NEGATIVE_TAXIDS_OPTION="-negative_taxidlist $CLEAN_TAXIDS_FILE"
        echo "Using $(wc -l < $CLEAN_TAXIDS_FILE) negative taxids from $CLEAN_TAXIDS_FILE"
    else
        echo "Warning: NEGATIVE_TAXIDLIST is empty after cleaning; not applying filter."
    fi
fi

OUTFMT='6 sscinames scomnames qseqid sseqid pident length mismatch gapopen qcovus qstart qend sstart send evalue bitscore staxids qlen qcovs'

# Run BLAST. Don't use eval -- it makes shell quoting fragile and was the
# proximate cause of the silent failure with the giant -negative_taxids arg.
echo "Running BLAST..."
echo "  Query:  $QUERY_FASTA"
echo "  DB:     $BLAST_DB"
echo "  Output: $BLAST_OUTPUT"
START=$(date +%s)

blastn \
    -query "$QUERY_FASTA" \
    -db "$BLAST_DB" \
    -num_threads 16 \
    -perc_identity "$PERCENT_IDENTITY" \
    -word_size "$WORD_SIZE" \
    -evalue "$EVALUE" \
    -max_target_seqs "$MAXIMUM_MATCHES" \
    -culling_limit "$CULLING" \
    $NEGATIVE_TAXIDS_OPTION \
    -outfmt "$OUTFMT" \
    -out "$BLAST_OUTPUT"
BLAST_RC=$?

ELAPSED=$(( $(date +%s) - START ))
echo "BLAST finished in ${ELAPSED}s with exit status $BLAST_RC"

# Cleanup
[ -n "$CLEAN_TAXIDS_FILE" ] && rm -f "$CLEAN_TAXIDS_FILE"

# Verify output exists and has content
if [ -f "$BLAST_OUTPUT" ]; then
    HIT_COUNT=$(wc -l < "$BLAST_OUTPUT")
    echo "BLAST output: $HIT_COUNT hit lines"
else
    echo "ERROR: BLAST output file does not exist"
fi

exit $BLAST_RC
