#!/bin/bash

# Author: A.L.Hanson
# Purpose: Generate variant annotation file for all variants (SNPs and indels) with pQTL associations from Dhindsa et al.

source ~/config.sh

ANNOT_DIR="${DATA_cisMR}/sumstats/proteomics"

echo "Correcting position for insertions and deletions..."
# Correct position for insertion and deletions
Rscript update_indelpositions.R ${ANNOT_DIR}/proteins_dhindsa_pQTL_annotations_forVEP.txt

echo "Running VEP with check for reference mismatch..."
echo "Start:" `date`

${VEP}/vep -i ${ANNOT_DIR}/proteins_dhindsa_pQTL_annotations_forVEP_posupdate.txt \
--cache \
--dir_cache ${CACHE} \
--assembly GRCh38 \
--af_1kg \
--sift b \
--polyphen b \
--regulatory \
--show_ref_allele \
--symbol \
--protein \
--canonical \
--mane \
--biotype \
--check_ref \
--skipped_variants_file ${ANNOT_DIR}/vep_skipped.txt \
--pick \
--no_stats \
--force_overwrite \
-v \
-o ${ANNOT_DIR}/proteins_dhindsa_pQTL_VEPannotations.txt

echo "End:" `date`
