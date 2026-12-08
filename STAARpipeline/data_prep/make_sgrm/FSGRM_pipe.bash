prefix=$1

/FastSparseGRM/extdata/king \
    -b ${prefix}.bed \
    --ibdseg \
    --degree 4 \
    --cpus 16 \
    --prefix ${prefix}.king

R CMD BATCH --vanilla \
    "--args \
    --prefix.in ${prefix} \
    --file.seg ${prefix}.king.seg \
    --num_threads 16 \
    --degree 4 \
    --divThresh -0.02209709 \
    --nRandomSNPs 0 \
    --prefix.out ${prefix}.king.div" \
    /FastSparseGRM/extdata/getDivergence_wrapper.R \
    ${prefix}.getDivergence.Rout

R CMD BATCH --vanilla \
    "--args \
    --prefix.in ${prefix} \
    --file.seg ${prefix}.king.seg \
    --degree 4 \
    --file.div ${prefix}.king.div.div \
    --prefix.out ${prefix}.king.div.unrel" \
    /FastSparseGRM/extdata/extractUnrelated_wrapper.R \
    ${prefix}.extractUnrelated.Rout

R CMD BATCH --vanilla \
    "--args \
    --prefix.in ${prefix} \
    --file.unrels ${prefix}.king.div.unrel.unrels \
    --prefix.out ${prefix}.king.div.unrel.pca \
    --no_pcs 20 \
    --num_threads 16 \
    --no_iter 10" \
    /FastSparseGRM/extdata/runPCA_wrapper.R \
    ${prefix}.runPCA.Rout

R CMD BATCH --vanilla \
    "--args \
    --prefix.in ${prefix} \
    --prefix.out ${prefix}_sGRM \
    --file.train ${prefix}.king.div.unrel.unrels \
    --file.score ${prefix}.king.div.unrel.pca.score \
    --file.seg ${prefix}.king.seg \
    --num_threads 16 \
    --no_pcs 20 \
    --block.size 5000 \
    --max.related.block 5000 \
    --KINGformat.out FALSE \
    --degree 4" \
    /FastSparseGRM/extdata/calcSparseGRM_wrapper.R \
    ${prefix}.calcSparseGRM.Rout
