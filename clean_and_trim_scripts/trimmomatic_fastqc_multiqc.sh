#!/bin/bash

#run from scripts folder
cd /Users/Eldridge/Desktop/z.Scripps_Postdoc_work/MURI_pipeline/21Winter25_data/RL2501/01.CUTADAPT/#Cutadapt directory

mkdir trimmomatic
mkdir trimmomatic_discards


for i in *_L001_R1-cleaned.fastq.gz; do
    SAMPLE=$(echo ${i} | sed "s/_L001_R1-cleaned\.fastq\.gz//") &&
    trimmomatic PE -trimlog trimmomatic.log "${SAMPLE}_L001_R1-cleaned.fastq.gz" "${SAMPLE}_L001_R2-cleaned.fastq.gz" \
    "trimmomatic/${SAMPLE}_R1_001-trimmed.fastq.gz" "trimmomatic_discards/${SAMPLE}_R1_trimmomatic-discards.fastq.gz" \
    "trimmomatic/${SAMPLE}_R2_001-trimmed.fastq.gz" "trimmomatic_discards/${SAMPLE}_R2_trimmomatic-discards.fastq.gz" \
    -validatePairs ILLUMINACLIP:../../../NexteraPE-PE.fa:2:30:10:2:true SLIDINGWINDOW:10:25 \
    > trimmomatic/trimmomatic-report.txt
done

mkdir ../../fastqc
fastqc trimmomatic/*-trimmed.fastq.gz -o ../../fastqc
cd ../../fastqc
multiqc .
