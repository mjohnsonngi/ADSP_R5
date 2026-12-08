rm(list=ls())
gc()
print("Annotate")
##########################################################################
#           Input
##########################################################################
### input array id from batch file
chr <- as.numeric(commandArgs(TRUE)[1])
dir_geno <- commandArgs(TRUE)[2]
script_dir <- commandArgs(TRUE)[3]
### DB split information 
file_DBsplit <- "/path/to/FAVOR/FAVORdatabase_chrsplit.csv"

### xsv directory
xsv <- paste0(script_dir,"/xsv")

### output
output_path <- dir_geno

### DB file
DB_path <- "/path/to/FAVOR/"

### anno channel (subset)
anno_colnum <- c(1,8:12,15,16,19,23,25:36)

###########################################################################
#           Main Function 
###########################################################################

### chromosome number
## annotate (seperate)
DB_info <- read.csv(file_DBsplit,header=TRUE)
DB_info$Chr <- as.numeric(DB_info$Chr)
DB_info <- DB_info[DB_info$Chr==chr,]
#chr_splitnum <- sum(DB_info$Chr==chr)

for(kk in 1:dim(DB_info)[1])
{
	print(kk)

	system(paste0(xsv," join --left VarInfo ",output_path,"chr",chr,"/VarInfo_chr",chr,"_",kk,".csv variant_vcf ",DB_path,"/chr",chr,"_",kk,".csv > ",output_path,"chr",chr,"/Anno_chr",chr,"_",kk,".csv"))
}

## merge info
Anno <- paste0(output_path,"chr",chr,"/Anno_chr",chr,"_",seq(1:dim(DB_info)[1]),".csv ")
merge_command <- paste0(xsv," cat rows ",Anno[1])

for(kk in 2:dim(DB_info)[1])
{
	merge_command <- paste0(merge_command,Anno[kk])
}

merge_command <- paste0(merge_command,"> ",output_path,"chr",chr,"/Anno_chr",chr,".csv")

system(merge_command)

## subset
anno_colnum_xsv <- c()
for(kk in 1:(length(anno_colnum)-1))
{
	anno_colnum_xsv <- paste0(anno_colnum_xsv,anno_colnum[kk],",")
}
anno_colnum_xsv <- paste0(anno_colnum_xsv,anno_colnum[length(anno_colnum)])

system(paste0(xsv," select ",anno_colnum_xsv," ",output_path,"chr",chr,"/Anno_chr",chr,".csv > ",output_path,"chr",chr,"/Anno_chr",chr,"_STAARpipeline.csv"))

