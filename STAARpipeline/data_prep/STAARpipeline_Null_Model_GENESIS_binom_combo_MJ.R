###########################################################
# fit STAAR null model for single-trait analysis
# (using GENESIS package)
# Xihao Li, Zilin Li
# Initiate date: 11/04/2021
# Current date: 06/13/2024
###########################################################
rm(list=ls())
gc()

library(GENESIS)
library(STAAR)
library(STAARpipeline)

###########################################################
#           User Input
###########################################################
## Phenotype file
phenotype <- read.csv("/path/to/phenotype.csv")
## (sparse) GRM file
sgrm <- get(load("/path/to/sGRM.RData"))
## file directory for the output file 
output_path <- "/path/to/"
## output file name
output_name <- "Null_Model.Rdata"

###########################################################
#           Main Function 
###########################################################
## fit null model using GENESIS 
data_GENESIS <- as(phenotype,"AnnotatedDataFrame") # Make AnnotatedDataFrame (specifically required by GENESIS)
obj_nullmodel_GENESIS <- fitNullModel(data_GENESIS,outcome="Age_bin",
                                      covars=c("Sex","PC1","PC2","PC3","PC4","PC5","PC6","PC7","PC8","PC9","PC10"),
                                      cov.mat=sgrm,AIREML.tol=1e-4,verbose=TRUE,family="binomial")

## convert GENESIS null model to STAAR null model
obj_nullmodel <- genesis2staar_nullmodel(obj_nullmodel_GENESIS)
save(obj_nullmodel,file=paste0(output_path,output_name))

# out -> USUHS_ADC and MGI_MYHAT