library(coloc)
library(readxl)
library(stringr)
library(data.table)
options(stringsAsFactors = FALSE)
library(Rfast)

setwd("/path/to/FLAMES")

##my data
summ_stats_file <- commandArgs(TRUE)[1]
ad_summ_stats <- fread(summ_stats_file)

chr <- as.numeric(commandArgs(TRUE)[2])
pos <- as.numeric(commandArgs(TRUE)[3])
prefix <- commandArgs(TRUE)[4]
nsample <- as.numeric(commandArgs(TRUE)[5])
ncase <- as.numeric(commandArgs(TRUE)[6])

##trim AD summary statistics to corresponding chromosome is located
ad_subset <- ad_summ_stats[ad_summ_stats$CHR == chr,]

##pull all variants within 1MB of index variant
ad_subset <- ad_subset[abs(as.numeric(ad_subset$BP) - pos) <=1e6,]

##report standard error, I need variance. squaring SE to get variance
ad_subset$var <- ad_subset$BETA_se^2 

##store SNPs to use for LD matrix calculation
write.table(ad_subset$SNP, paste0("ld_variants.txt",pos), quote = F, row.names = F, col.names = F)

##generate LD matrix - use in-sample individual-level data if decent sample size, otherwise use population-matched reference like 1000 Genomes
plink_command <- paste0("plink1.9 --bfile /path/to/plink_file --keep-allele-order --extract ld_variants.txt",pos," --r square --out ld_matrix",pos)
system(plink_command)

##import LD matrix and generate datasets
ld <- fread(paste0("ld_matrix",pos,".ld"), header = F)

colnames(ld) <- ad_subset$SNP
row.names(ld) <- ad_subset$SNP

##because the LD matrix may have missing values in it, I need to filter it, but I need to figure out which rows have the NAs first
dataset1_ld <- list(beta=ad_subset$BETA, varbeta = ad_subset$var, snp = ad_subset$SNP, position = ad_subset$BP, LD = ld)

dataset1 <- list(beta=ad_subset$BETA, varbeta = ad_subset$var, snp = ad_subset$SNP, position = ad_subset$BP)

dataframe1 <- as.data.frame(dataset1_ld)
##isolate any SNP that has an NA value in the LD matrix
dataframe1 <- dataframe1[rowSums(is.na(dataframe1)) > 0,]
dataset1 <- as.data.frame(dataset1)
## variants have NAs, removing those rows from dataset1 and dataset2
dataset1 <- dataset1[!dataset1$snp %in% dataframe1$snp,]
row.names(ld) <- ad_subset$SNP
ld <- ld[!row.names(ld) %in% dataframe1$snp,]
ld <- t(ld)
colnames(ld) <- dataset1$snp
ld <- ld[!row.names(ld) %in% dataframe1$snp,]
ld <- as.matrix(ld)
##summary statistics have unclear sample size, so I will just use the full number - 3448 cases or proxy cases and 22138 healthy controls
ad_dataset <- list(beta=dataset1$beta, varbeta = dataset1$varbeta, snp = dataset1$snp, position = dataset1$position, type = "cc", N = nsample, s = ncase/nsample, LD = ld)
##note that if excluding LD information, check_dataset will fail because of req="LD". remove it if only running coloc.abf
check_dataset(ad_dataset, req="LD")
plot_dataset(ad_dataset)

##only run coloc_susie if you have LD information in the dataset1 list
ad_susie=runsusie(ad_dataset, maxit = 10000, repeat_until_convergence = F)

all_outputs <- data.frame()

i=1
for (set in ad_susie$sets$cs){
  df <- data.frame(set)
  df$group <- i
  df$snp <- names(set)
  df$pip <- ad_susie$pip[df$snp]
  
  all_outputs <- rbind(all_outputs,df)
  
  setfile <- df[, c("snp","pip")]
  colnames(setfile) <- c("cred1","prob1")
  setfile$cred1 <- sub("chr","",df$snp)
  write.table(setfile, paste0("credsets/",prefix,"_susie_",chr,"_",pos,"_",i,".txt"), quote = F, row.names = F, col.names = T)

  i=i+1
}

write.table(all_outputs, paste0(prefix,"_susie_",chr,"_",pos,".txt"), quote = F, row.names = F, col.names = T)
            
