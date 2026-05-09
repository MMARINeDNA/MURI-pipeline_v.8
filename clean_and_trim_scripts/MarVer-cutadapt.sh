#!/bin/bash

primerF="CGTGCCAGCCACCGCG"
primerR="GGGTATCTAATCCYAGTTTG"

revcomp_primerF=`echo $primerF | \
tr ACGTUWSMKRYBDHVNIacgtuwsmkrybdhvni \
TGCAAWSKMYRVHDBNNtgcaawskmyrvhdbnn | rev`
revcomp_primerR=`echo $primerR | \
tr ACGTUWSMKRYBDHVNIacgtuwsmkrybdhvni \
TGCAAWSKMYRVHDBNNtgcaawskmyrvhdbnn | rev`

#for i in *_R1_001.fastq.gz; do
#    SAMPLE=$(echo ${i} | sed "s/_R1_\001\.fastq\.gz//") &&
#    cutadapt -g "${primerF};required...${revcomp_primerR};optional" \
#    -G "${primerR};required...${revcomp_primerF};optional" --discard-untrimmed \
#    -m 50 -o 01.CUTADAPT/${SAMPLE}_R1-cleaned.fastq.gz \
#    -p 01.CUTADAPT/${SAMPLE}_R2-cleaned.fastq.gz \
#    ${SAMPLE}_R1_001.fastq.gz ${SAMPLE}_R2_001.fastq.gz 1> cutadapt-report.txt
#done

#optional and required were deprecated in version 1.15 and I'm running version 1.18

# -a rc of revprimer -G revprimer -A fwdprimer

for i in *_R1_001.fastq.gz; do
    SAMPLE=$(echo ${i} | sed "s/_R1_\001\.fastq\.gz//") &&
    cutadapt -q 20 --trim-n --minimum-length 50 -a ${revcomp_primerR} -G ${primerR} -A ${primerF} -a TGNTTNTTNGGNCANCCNGANGTNTA -G TANACYTCNGGRTGNCCRAARAAYCA -A GGWACWRGWTGRACWNTNTAYCCYCC -g AGATGTGTATAAGAGACAG -G AGATGTGTATAAGAGACAG -a CTGTCTCTTATACACATCTCCGAGCCCACGAGAC -a CCGAGCCCACGAGAC -a ATCTCGTATGCCGTCTTCTGCTTG -A CTGTCTCTTATACACATCTGACGCTGCCGACGA -A GACGCTGCCGACGA -A GTGTAGATCTCGGTGGTCGCCGTATCATT -e .1 -o 01.CUTADAPT/${SAMPLE}_R1-cleaned.fastq.gz -p 01.CUTADAPT/${SAMPLE}_R2-cleaned.fastq.gz  ${SAMPLE}_R1_001.fastq.gz ${SAMPLE}_R2_001.fastq.gz 1> cutadapt-report.txt
    done
