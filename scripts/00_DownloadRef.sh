#!/bin/bash

REFDIR=/myriadfs/home/ucbt021/Scratch/porpoise_data/reference

mkdir -p $REFDIR

cd $REFDIR

BASE=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/963/924/675/GCF_963924675.1_mPhoPho1.1

wget ${BASE}/GCF_963924675.1_mPhoPho1.1_genomic.fna.gz          # genome sequence (731M) — needed for Bismark index
wget ${BASE}/GCF_963924675.1_mPhoPho1.1_genomic.gff.gz          # gene annotation (10M) — for DMR-to-gene mapping
wget ${BASE}/GCF_963924675.1-RS_2024_06_gene_ontology.gaf.gz    # precomputed GO annotation (1.2M)
wget ${BASE}/GCF_963924675.1_mPhoPho1.1_assembly_report.txt     # chromosome name/accession mapping (44K)
wget ${BASE}/md5checksums.txt                                   # for verifying the downloads

## Check the md5
grep -E "GCF_963924675.1_mPhoPho1.1_genomic.fna.gz|GCF_963924675.1_mPhoPho1.1_genomic.gff.gz|GCF_963924675.1-RS_2024_06_gene_ontology.gaf.gz" md5checksums.txt | md5sum -c -

## all OK

## rename for bismark
mv GCF_963924675.1_mPhoPho1.1_genomic.fna.gz GCF_963924675.1_mPhoPho1.1_genomic.fa.gz

## unzip for Nextflow
gunzip -k /myriadfs/home/ucbt021/Scratch/porpoise_data/reference/GCF_963924675.1_mPhoPho1.1_genomic.fa.gz
