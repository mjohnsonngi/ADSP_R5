#!/bin/Rscript
library(SeqArray)
print("PLINK2GDS")

chr <- as.numeric(commandArgs(TRUE)[1])
plink.path <- commandArgs(TRUE)[2]
name <- commandArgs(TRUE)[3]

chr.path <- paste0(plink.path,"/chr",chr)

seqBED2GDS(bed.fn = paste0(chr.path,"/",name,"_chr",chr,".bed"), bim.fn = paste0(chr.path,"/",name,"_chr",chr,".bim"), fam.fn = paste0(chr.path,"/",name,"_chr",chr,".fam"), out.gdsfn = paste0(chr.path,"/",name,"_chr",chr,".gds"))
