#!/bin/bash
BFILE=$1
NAME=$2
SCRIPT_DIR=$( cd -- "$( dirname -- "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )

mkdir ${BFILE%/*}/agds
mkdir ${BFILE%/*}/agds/chr{1..22}
parallel -j22 \
    "plink2 \
    --bfile $BFILE \
    --chr {} \
    --make-bed \
    --out ${BFILE%/*}/agds/chr{}/${NAME}_chr{}; \
    Rscript ${SCRIPT_DIR}/PLINK2GDS_MJ.R {} \
    ${BFILE%/*}/agds \
    $NAME; \
    Rscript ${SCRIPT_DIR}/Varinfo_gds_MJ.R {} \
    ${BFILE%/*}/agds/ \
    $NAME; \
    Rscript ${SCRIPT_DIR}/Annotate_MJ.R {} \
    ${BFILE%/*}/agds/ \
    ${SCRIPT_DIR}; \
    Rscript ${SCRIPT_DIR}/Add_QC_label_chr_MJ.R {} \
    ${BFILE%/*}/agds/ \
    $NAME; \
    Rscript ${SCRIPT_DIR}/gds2agds_MJ.R {} \
    ${BFILE%/*}/agds/ \
    $NAME" \
    ::: {1..22}