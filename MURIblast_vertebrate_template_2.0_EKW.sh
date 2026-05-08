#!/bin/bash

# Change to the directory containing the BLAST database
cd /Users/Eldridge/Desktop/z.Scripps_Postdoc_work/MURI_pipeline/vert_mito_blastdb

# Update the PATH environment variable to include the BLAST+ binaries
#PATH=$PATH:/mnt/nfs/home/KellyCEG/ncbi-blast-2.15.0+/bin
#export PATH=${PATH}:${HOME}/edirect

#or just activate the MURI conda environment containing blast
conda activate MURI

export BLASTDB=/Users/Eldridge/Desktop/z.Scripps_Postdoc_work/MURI_pipeline/vert_mito_blastdb
# Define BLAST database and query FASTA file
BLAST_DB='/Users/Eldridge/Desktop/z.Scripps_Postdoc_work/MURI_pipeline/vert_mito_blastdb/vertebrate_mito_blast'  # The BLAST database
QUERY_FASTA='/Users/Eldridge/Desktop/z.Scripps_Postdoc_work/MURI_pipeline/21Winter25_results/outputs/seqs_to_annotate.fasta'  # The FASTA file to BLAST

# BLAST PARAMETERS
PERCENT_IDENTITY="97"
WORD_SIZE="30"
EVALUE="1e-30"
MAXIMUM_MATCHES="50"
CULLING="50"
BLAST_OUTPUT="/Users/Eldridge/Desktop/z.Scripps_Postdoc_work/MURI_pipeline/21Winter25_results/outputs/new_annotations.txt"

# Initialize NEGATIVE_TAXIDLIST
NEGATIVE_TAXIDLIST=""

# Taxid list for limiting to vertebrates
#TAXIDLIST='/mnt/nfs/home/KellyCEG/ncbi-blast-2.15.0+/7742.txids'

# removed this from the command below: -taxidlist \"${TAXIDLIST}\" \

# BLAST command
BLAST_CMD="/mnt/nfs/home/KellyCEG/ncbi-blast-2.15.0+/bin/blastn \
    -query \"${QUERY_FASTA}\" \
    -db \"${BLAST_DB}\" \
    -num_threads 16 \
    -perc_identity \"${PERCENT_IDENTITY}\" \
    -word_size \"${WORD_SIZE}\" \
    -evalue \"${EVALUE}\" \
    -max_target_seqs \"${MAXIMUM_MATCHES}\" \
    -culling_limit \"${CULLING}\" \
    -outfmt \"6 sscinames scomnames qseqid sseqid pident length mismatch gapopen \
qcovus qstart qend sstart send evalue bitscore staxids qlen qcovs\" \
    -out \"${BLAST_OUTPUT}\""

# Execute the BLAST command
eval $BLAST_CMD

