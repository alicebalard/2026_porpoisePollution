# 2026_porpoisePollution
Collaboration with Rosie Williams ZSL on impact of pollution on DNA methylation (EM-seq)

## Load reference genome:
./00_DownloadRef.sh 

## Load raw data by batch (only 4 can be processed at a time on my 10T Scratch)
./01_download_batch.sh 2 3 4 5

## Auto-generate the nf-core/methylseq samplesheet from rtable.tsv sample names and the raw FASTQ directory tree. One row per lane per sample — the pipeline concatenates rows sharing the same `sample` value automatically.
./02_makeSampleSheet4nextflow.sh

## Methylseq full pipeline for methylation extraction
source 03_methylseq_nextflow_24C.sh
