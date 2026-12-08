rm(list=ls())
gc()

print("Varinfo")
##########################################################################
#           Input
##########################################################################
chr <- as.numeric(commandArgs(TRUE)[1])
dir_geno <- commandArgs(TRUE)[2]
name <- commandArgs(TRUE)[3]
### DB split information 
file_DBsplit <- "/path/to/FAVOR/FAVORdatabase_chrsplit.csv"
### Targeted GDS
gds_file_name_1 <- paste0("chr",chr,"/",name,"_chr")
gds_file_name_2 <- ".gds"
### output
output_path <- dir_geno
### input array id from batch file

###########################################################################
#           Main Function 
###########################################################################

### R package
library(gdsfmt)
library(SeqArray)
library(SeqVarTools)

### chromosome number
## read info
DB_info <- read.csv(file_DBsplit,header=TRUE)
DB_info$Chr <- as.numeric(DB_info$Chr)
DB_info <- DB_info[DB_info$Chr==chr,]

## open GDS
gds.path <- paste0(dir_geno,gds_file_name_1,chr,gds_file_name_2)
print(gds.path)
genofile <- seqOpen(gds.path)

CHR <- as.numeric(seqGetData(genofile, "chromosome"))
position <- as.integer(seqGetData(genofile, "position"))
REF <- as.character(seqGetData(genofile, "$ref"))
ALT <- as.character(seqGetData(genofile, "$alt"))

VarInfo_genome <- paste0(CHR,"-",position,"-",REF,"-",ALT)

seqClose(genofile)

## Generate VarInfo
for(kk in 1:dim(DB_info)[1])
{
	print(kk)

	VarInfo <- VarInfo_genome[(position>=DB_info$Start_Pos[kk])&(position<=DB_info$End_Pos[kk])]
	VarInfo <- data.frame(VarInfo)
	
	write.csv(VarInfo,paste0(output_path,"chr",chr,"/VarInfo_chr",chr,"_",kk,".csv"),quote=FALSE,row.names = FALSE)
}

