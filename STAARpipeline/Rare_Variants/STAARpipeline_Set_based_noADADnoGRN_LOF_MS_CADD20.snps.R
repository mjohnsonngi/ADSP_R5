rm(list = ls())
gc()

## Load required packages
library(gdsfmt)
library(SeqArray)
library(SeqVarTools)
library(STAAR)
library(STAARpipeline)
library(STAARpipelineSummary)
library(data.table)
library(argparse)

###########################################################
#           User Input
###########################################################
## Create parser object
parser <- ArgumentParser()
parser$add_argument("gene", type = "character", help = "Gene to filter variants")
args <- parser$parse_args()

## Retrieve the mask number
gene <- args$gene

## Load variant list
variant_list <- fread("/path/to/LOF_MS_CADD20.snps.txt")

## Filter the variant list based on the given mask number
filtered_variant_list <- variant_list[GENE == gene]

## Determine the chromosome number for the mask
chromosome <- unique(filtered_variant_list$CHR)
if (length(chromosome) != 1) stop("Filtered variant list contains multiple chromosomes.")

## Load the GDS file path for the determined chromosome
gds_paths <- get(load("/path/to/agds_dir_rare.Rdata"))
chr_num <- as.numeric(sub("chr", "", chromosome))
gds_file_path <- gds_paths[[chr_num]]
if (!file.exists(gds_file_path)) {
  stop("GDS file does not exist at the path provided.")
}
genofile <- seqOpen(gds_file_path)

## Load other required data
obj_nullmodel <- get(load("/path/to/Null_Model.Rdata"))
Annotation_name_catalog <- get(load("/path/to/Annotation_name_catalog.Rdata"))

###########################################################
#           Main Function 
###########################################################
Set_Based_Analysis_Variant_List <- function(genofile, variant_list, obj_nullmodel, rare_maf_cutoff = 0.01, rv_num_cutoff = 2,
                                            QC_label = "annotation/filter", variant_type = "variant", geno_missing_imputation = "mean",
                                            Annotation_dir = "annotation/info/FunctionalAnnotation", Annotation_name_catalog,
                                            Use_annotation_weights = FALSE, Annotation_name = NULL, mask_name = "self_defined_variant_list", silent = FALSE) {
  
  ## Evaluate choices
  variant_type <- match.arg(variant_type)
  geno_missing_imputation <- match.arg(geno_missing_imputation)

  phenotype.id <- as.character(obj_nullmodel$id_include)

  ## Get SNV id
  filter <- seqGetData(genofile, QC_label)
  if (variant_type == "variant") {
    SNVlist <- filter == "PASS"
  } else if (variant_type == "SNV") {
    SNVlist <- (filter == "PASS") & isSNV(genofile)
  } else if (variant_type == "Indel") {
    SNVlist <- (filter == "PASS") & (!isSNV(genofile))
  }

  variant.id <- seqGetData(genofile, "variant.id")

  ## Position, REF, ALT
  position <- as.numeric(seqGetData(genofile, "position"))
  REF <- as.character(seqGetData(genofile, "$ref"))
  ALT <- as.character(seqGetData(genofile, "$alt"))
  chr <- unique(seqGetData(genofile, "chromosome"))
  if (length(chr) != 1) stop("Something wrong!")

  chr_basic_info <- data.frame(POS = position, REF = REF, ALT = ALT, variant_id = variant.id, SNVlist = SNVlist)

  ## Get variant id in data
  variant_list_id <- dplyr::left_join(variant_list, chr_basic_info, by = c("POS", "REF", "ALT"))
  variant.id.is.in <- variant_list_id$variant_id[(!is.na(variant_list_id$variant_id)) & (variant_list_id$SNVlist)]

  seqSetFilter(genofile, variant.id = variant.id.is.in, sample.id = phenotype.id)

  ## Genotype id
  id.genotype <- as.character(seqGetData(genofile, "sample.id"))
  id.genotype.merge <- data.frame(id.genotype, index = seq(1, length(id.genotype)))
  phenotype.id.merge <- data.frame(phenotype.id)
  phenotype.id.merge <- dplyr::left_join(phenotype.id.merge, id.genotype.merge, by = c("phenotype.id" = "id.genotype"))
  id.genotype.match <- phenotype.id.merge$index

  if (length(variant.id.is.in) >= 2) {
    ## Genotype
    Geno <- seqGetData(genofile, "$dosage")
    Geno <- Geno[id.genotype.match, , drop = FALSE]

    ## Impute missing
    if (!is.null(dim(Geno))) {
      if (dim(Geno)[2] > 0) {
        if (geno_missing_imputation == "mean") {
          Geno <- matrix_flip_mean(Geno)$Geno
        } else if (geno_missing_imputation == "minor") {
          Geno <- matrix_flip_minor(Geno)$Geno
        }
      }
    }

    ## Annotation
    Anno.Int.PHRED.sub <- NULL
    Anno.Int.PHRED.sub.name <- NULL

    if (variant_type == "SNV" && Use_annotation_weights) {
      for (k in 1:length(Annotation_name)) {
        if (Annotation_name[k] %in% Annotation_name_catalog$name) {
          Anno.Int.PHRED.sub.name <- c(Anno.Int.PHRED.sub.name, Annotation_name[k])
          Annotation.PHRED <- seqGetData(genofile, paste0(Annotation_dir, Annotation_name_catalog$dir[which(Annotation_name_catalog$name == Annotation_name[k])]))

          if (Annotation_name[k] == "CADD") {
            Annotation.PHRED[is.na(Annotation.PHRED)] <- 0
          } else if (Annotation_name[k] == "aPC.LocalDiversity") {
            Annotation.PHRED.2 <- -10 * log10(1 - 10^(-Annotation.PHRED / 10))
            Annotation.PHRED <- cbind(Annotation.PHRED, Annotation.PHRED.2)
            Anno.Int.PHRED.sub.name <- c(Anno.Int.PHRED.sub.name, paste0(Annotation_name[k], "(-)"))
          }
          Anno.Int.PHRED.sub <- cbind(Anno.Int.PHRED.sub, Annotation.PHRED)
        }
      }

      Anno.Int.PHRED.sub <- data.frame(Anno.Int.PHRED.sub)
      colnames(Anno.Int.PHRED.sub) <- Anno.Int.PHRED.sub.name
    }

    pvalues <- 0
    try(pvalues <- STAAR(Geno, obj_nullmodel, Anno.Int.PHRED.sub, rare_maf_cutoff = rare_maf_cutoff, rv_num_cutoff = rv_num_cutoff), silent = silent)

    results <- c()
    if (class(pvalues) == "list") {
      results_temp <- c(chr, gene)

      results_temp <- c(results_temp, pvalues$num_variant, pvalues$results_STAAR_S_1_25, pvalues$results_STAAR_S_1_1,
                        pvalues$results_STAAR_B_1_25, pvalues$results_STAAR_B_1_1, pvalues$results_STAAR_A_1_25,
                        pvalues$results_STAAR_A_1_1, pvalues$results_ACAT_O, pvalues$results_STAAR_O)

      results <- rbind(results, results_temp)
    } else {
      seqResetFilter(genofile)
	  print("1")
      stop("Number of rare variant in the set is less than 2!")
    }

    if (!is.null(results)) {
      colnames(results) <- colnames(results, do.NULL = FALSE, prefix = "col")
      colnames(results)[1:3] <- c("Chr", "Category", paste0("#", variant_type))
      colnames(results)[(dim(results)[2] - 1):dim(results)[2]] <- c("ACAT-O", "STAAR-O")
    } else {
      seqResetFilter(genofile)
	  print("2")
      stop("Number of rare variant in the set is less than 2!")
    }
    
    seqResetFilter(genofile)
    return(results)
  } else {
    seqResetFilter(genofile)
	print("3")
    stop(paste0("Number of rare variant in the set is less than 2!"))
  }
}

## Run the main function
results <- Set_Based_Analysis_Variant_List(genofile, filtered_variant_list, obj_nullmodel, 0.01, 2,
                                           "annotation/filter", "variant", "mean",
                                           "annotation/info/FunctionalAnnotation", Annotation_name_catalog,
                                           FALSE, NULL, mask_name, FALSE)

## Save results to single file
output_file <- "/path/to/Results_ALL_GENES_LOF_MS_CADD20.snps.txt"
write.table(results, file = output_file, sep = "\t", row.names = FALSE, col.names = !file.exists(output_file), append = TRUE)
