python /FLAMES/FLAMES.py annotate \
    -o /path/to/FLAMES/ \
    -a /path/to/FLAMES/Annotation_data \
    -p /path/to/FLAMES/multi_popsoutput.preds \
    -b GRCh38 \
    -m /path/to/magma.genes.out \
    -mt /path/to/magma_exp_gtex_v8_ts_avg_log2TPM.gsa.out \
    -id /path/to/indexfile.txt

#scoring
python /FLAMES/FLAMES.py FLAMES \
    -id /path/to/indexfile.txt \
    -o /path/to/FLAMES/outputs/