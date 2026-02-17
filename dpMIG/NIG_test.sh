#!/bin/bash

#######################################
#テスト用ファイルの指定
#######################################

test_fastq_f="${HOME}/nothing/AROM_2403_DKDL240002380-1A_22KTM7LT3_L7_1.fq.gz"
test_fastq_r="${HOME}/nothing/AROM_2403_DKDL240002380-1A_22KTM7LT3_L7_2.fq.gz"
test_f17_fastq_f="${HOME}/nothing/AROM_2403_f17_1.fq.gz"
test_f17_fastq_r="${HOME}/nothing/AROM_2403_f17_2.fq.gz"
test_trimmed_fastq_f="${HOME}/nothing/AROM_2403_1_trimmed.fq.gz"
test_trimmed_fastq_r="${HOME}/nothing/AROM_2403_2_trimmed.fq.gz"
test_unpaired_fastq_f="${HOME}/nothing/AROM_2403_1_unpaired.fq.gz"
test_unpaired_fastq_r="${HOME}/nothing/AROM_2403_2_unpaired.fq.gz"
test_fastp_html="${HOME}/nothing/AROM_2403_fastp_report.html"
test_fastp_json="${HOME}/nothing/AROM_2403_fastp_report.json"
test_sorted_bam="${HOME}/nothing/AROM_2403_sorted.bam"
test_fixmate_bam="${HOME}/nothing/AROM_2403_sorted_fixmate.bam"
test_mkdup_bam="${HOME}/nothing/AROM_2403_sorted_fixmate_mkdup.bam"
test_mkdup_matrix="${HOME}/nothing/AROM_2403_mkdup_metrics.txt"
test_mapresult_samtools="${HOME}/nothing/AROM_2403_map_result_samtools.txt"
test_mapresult_qualimap="${HOME}/nothing/AROM_2403_map_result_qualimap.html"

#######################################
#fastqc
#######################################
singularity exec /usr/local/biotools/f/fastqc:0.12.1--hdfd78af_0 fastqc \
--nogroup -q \
-o ${HOME}/nothing \
${test_fastq_f} ${test_fastq_r}

#######################################
#fastp(f17)
#######################################
fastp-1.1.0 \
-i "${test_fastq_f}" \
-I "${test_fastq_r}" \
-o "${test_f17_fastq_f}" \
-O "${test_f17_fastq_r}" \
--html /dev/null \
--json /dev/null \
-Q \
-A \
-G \
-f 17

#######################################
#fastp(main)
#######################################
fastp-1.1.0 \
-i "${test_f17_fastq_f}" \
-I "${test_f17_fastq_r}" \
-o "${test_trimmed_fastq_f}" \
-O "${test_trimmed_fastq_r}" \
--unpaired1 "${test_unpaired_fastq_f}" \
--unpaired2 "${test_unpaired_fastq_r}" \
--html "${test_fastp_html}" \
--json "${test_fastp_json}" \
--allow_gap_overlap_trimming \
--adapter_fasta "${HOME}/adapters/dpMIG_fastp.fa" \
-l 50 \
-g \
-3 \
--cut_tail_mean_quality 30 \
-c

#######################################
#after trim fastqc
#######################################
singularity exec /usr/local/biotools/f/fastqc:0.12.1--hdfd78af_0 fastqc \
--nogroup -q \
-o ${HOME}/nothing \
${test_trimmed_fastq_f} ${test_trimmed_fastq_r}

#######################################
#bwamem
#######################################
singularity exec /usr/local/biotools/b/bwa-mem2:2.3--he70b90d_0 \
bwa-mem2 mem \
-R "@RG\tID:AROM_2403\tLB:dpMIG\tPL:ILLUMINA\tPU:NovaseqX\tSM:AROM_2403" \
${HOME}/reference/Lmacu_1.1_genome_nscaffold.fna \
${test_trimmed_fastq_f} \
${test_trimmed_fastq_r} \
| singularity exec /usr/local/biotools/s/samtools:1.9--h91753b0_8 samtools \
sort > ${test_sorted_bam}

#ソート後bamファイルのインデックス作成
singularity exec /usr/local/biotools/s/samtools:1.9--h91753b0_8 samtools index \
${test_sorted_bam}

#######################################
#fixmateinformationとmarkduplicate
#######################################
singularity exec /usr/local/biotools/p/picard:3.4.0--hdfd78af_0 picard \
FixMateInformation \
-I ${test_sorted_bam} \
-O ${test_fixmate_bam} \
--SORT_ORDER coordinate \
--ADD_MATE_CIGAR true \
--CREATE_INDEX true \
--VALIDATION_STRINGENCY LENIENT

singularity exec /usr/local/biotools/p/picard:3.4.0--hdfd78af_0 picard \
MarkDuplicates \
-I ${test_fixmate_bam} \
-O ${test_mkdup_bam} \
-M ${test_mkdup_matrix} \
--REMOVE_SEQUENCING_DUPLICATES true \
--OPTICAL_DUPLICATE_PIXEL_DISTANCE 2500 \
--CREATE_INDEX true \
--VALIDATION_STRINGENCY LENIENT

#######################################
#samtoolsとqualimap
#######################################
singularity exec /usr/local/biotools/s/samtools:1.19--h50ea8bc_0 \
samtools stats ${test_mkdup_bam} > ${test_mapresult_samtools}

singularity exec /usr/local/biotools/q/qualimap:2.3--hdfd78af_0 \
qualimap bamqc \
-bam ${test_mkdup_bam}

#######################################
#Haplotypecaller
#######################################

#######################################
#multiqc
#######################################
singularity exec /usr/local/biotools/m/multiqc:1.31--pyhdfd78af_0 \
multiqc -d ${HOME}/nothing

#######################################
#genomicsdbimport
#######################################