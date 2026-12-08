#!/bin/bash
# This script removes monomorphic variants from a vcf file.

INPUT_VCF=$1
bcftools view \
    -e ' INFO/AF = 0 || INFO/AF = 1' \
    -Oz -o ${INPUT_VCF%.*.*}.nomono.vcf.gz \
    $INPUT_VCF
