##########################################################
# Adds QC_label with all "PASS" to a post-QC GDS file
# Authors: Xihao Li, Zilin Li
##########################################################
print("AddQCLabel")
library(gdsfmt)
library(SeqArray)

### Targeted GDS
dir_geno <- commandArgs(TRUE)[2]
name <- commandArgs(TRUE)[3]

gds_file_name_1 <- paste0(name,"_chr")
gds_file_name_2 <- ".gds"

chr <- as.numeric(commandArgs(TRUE)[1])
  print(paste("Chromosome:",chr))
  gds.path <- paste0(dir_geno,"chr",chr,"/",gds_file_name_1,chr,gds_file_name_2)
  genofile<-seqOpen(gds.path, readonly = FALSE)
  #genofile
  
  position <- as.integer(seqGetData(genofile, "position"))
  length(position)
  Anno.folder <- index.gdsn(genofile, "annotation/info")
  add.gdsn(Anno.folder, "QC_label", val=factor(rep("PASS", length(position))), compress="LZMA_ra", closezip=TRUE)
  #genofile
  
  seqClose(genofile)


