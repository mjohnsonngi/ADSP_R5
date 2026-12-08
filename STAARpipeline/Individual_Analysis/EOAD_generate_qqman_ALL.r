library(dplyr)
library(data.table)
library(qqman)

key <- commandArgs(TRUE)[1]
results_file <- paste0("/path/to/",key,"/",key,"_results_individual_analysis_genome.Rdata")
freq_file <- paste0("/path/to/",key,"/",key,".controls.afreq")
gwasFile <- paste0("EOAD_",key)
outdir <- paste0("/path/to/",key,"/")

# Prep data
results_individual_analysis_genome <- get(load(results_file))
results_individual_analysis_genome <- results_individual_analysis_genome[complete.cases(results_individual_analysis_genome),]
results_individual_analysis_genome$SNP <- paste0('chr',results_individual_analysis_genome$CHR,':',format(results_individual_analysis_genome$POS,scientific = FALSE,trim = TRUE),':',results_individual_analysis_genome$REF,':',results_individual_analysis_genome$ALT)
colnames(results_individual_analysis_genome) <- c('CHR','BP','REF','A1','ALT_AF','MAF','N','P','pvalue_log10','Score','Score_se','Est','Est_se','SNP')
#colnames(results_individual_analysis_genome) <- c('CHR','BP','REF','A1','ALT_AF','MAF','N','P','SNP')

gnomAD_AFs <- fread("/path/to/gnomAD_combined_AF.txt")
colnames(gnomAD_AFs) <- c("SNP","gnomAD_AF")
gnomAD_AFs$gnomAD_AF <- as.numeric(gnomAD_AFs$gnomAD_AF)

control_mafs <- fread(freq_file,header=TRUE)
colnames(control_mafs) <- c('CHR','SNP','REF','ALT','DUMMY','CTL_FREQ','CNT')

results_individual_analysis_genome_AF <- left_join(results_individual_analysis_genome, control_mafs[,c("SNP","CTL_FREQ")], by = "SNP")
results_individual_analysis_genome_AF <- left_join(results_individual_analysis_genome_AF, gnomAD_AFs, by = "SNP")

centromere_regions <- read.table("/path/to/hg38.centromere_big.bed",header = FALSE)
colnames(centromere_regions) <- c("CHR","START","END")
#results_to_plot_man <- results_individual_analysis_genome_AF[(results_individual_analysis_genome_AF$CTL_FREQ > 0.005) & (results_individual_analysis_genome_AF$CTL_FREQ < 0.995) & (nchar(as.character(results_individual_analysis_genome_AF$REF))==1) & (nchar(as.character(results_individual_analysis_genome_AF$A1))==1),]
#results_to_plot_man <- results_individual_analysis_genome_AF[(results_individual_analysis_genome_AF$CTL_FREQ > 0.005) & (results_individual_analysis_genome_AF$CTL_FREQ < 0.995) & (results_individual_analysis_genome_AF$CTL_FREQ > (0.9 * results_individual_analysis_genome_AF$gnomAD_AF)) & (results_individual_analysis_genome_AF$CTL_FREQ < (1.1 * results_individual_analysis_genome_AF$gnomAD_AF)) & (nchar(as.character(results_individual_analysis_genome_AF$REF))==1) & (nchar(as.character(results_individual_analysis_genome_AF$A1))==1),]
#results_to_plot_man <- results_individual_analysis_genome_AF[(results_individual_analysis_genome_AF$CTL_FREQ > 0.005) & (results_individual_analysis_genome_AF$CTL_FREQ < 0.995) & (results_individual_analysis_genome_AF$CTL_FREQ > (0.8 * results_individual_analysis_genome_AF$gnomAD_AF)) & (results_individual_analysis_genome_AF$CTL_FREQ < (1.2 * results_individual_analysis_genome_AF$gnomAD_AF)) & (nchar(as.character(results_individual_analysis_genome_AF$REF))==1) & (nchar(as.character(results_individual_analysis_genome_AF$A1))==1),]
results_to_plot_man <- results_individual_analysis_genome_AF[(results_individual_analysis_genome_AF$CTL_FREQ > 0.005) & (results_individual_analysis_genome_AF$CTL_FREQ < 0.995) & (results_individual_analysis_genome_AF$CTL_FREQ > (0.5 * results_individual_analysis_genome_AF$gnomAD_AF)) & (results_individual_analysis_genome_AF$CTL_FREQ < (1.5 * results_individual_analysis_genome_AF$gnomAD_AF)) & (nchar(as.character(results_individual_analysis_genome_AF$REF))==1) & (nchar(as.character(results_individual_analysis_genome_AF$A1))==1),]
#results_to_plot_man <- results_individual_analysis_genome[(results_individual_analysis_genome$ALT_AF > 0.005) & (results_individual_analysis_genome$ALT_AF < 0.995) & (nchar(as.character(results_individual_analysis_genome$REF))==1) & (nchar(as.character(results_individual_analysis_genome$A1))==1),]

results_to_plot_man <- results_to_plot_man[complete.cases(results_to_plot_man),]

for (chr in unique(results_to_plot_man$CHR)) {
  results_to_plot_man <- results_to_plot_man[!(results_to_plot_man$CHR==chr & ((results_to_plot_man$BP > centromere_regions$START[which(centromere_regions$CHR==chr)]) & (results_to_plot_man$CHR==chr & results_to_plot_man$BP < centromere_regions$END[which(centromere_regions$CHR==chr)]))),]
}                                                                                   

chi_squared_stats <- qchisq(1 - results_to_plot_man$P, df=1)
median_observed <- median(chi_squared_stats)
median_expected <- qchisq(0.5, df=1)
lambda <- median_observed / median_expected

results_for_meta <- results_to_plot_man[,c("CHR","BP","A1","P","Est","Est_se","N","SNP")]
colnames(results_for_meta) <- c("CHR","BP","A1","P","BETA","BETA_se","N","SNP")

write.table(results_for_meta,file=paste0(outdir,gwasFile,"_full_results_for_meta.txt"),quote=FALSE,row.names = FALSE)

#jpeg(paste(gwasFile,"_qq.jpeg", sep=""))
#pdf(paste0(gwasFile,"_qq_wo50.pdf"),useDingbats=TRUE)
png(filename = paste0(outdir,gwasFile,"_qq.png"),width = 20,height = 20,units = "cm" ,res = 1200)
qq(results_to_plot_man$P, main = paste("Q-Q plot   lambda =",round(lambda,3)),ylim = c(0, 8),xlim = c(0, 8))
dev.off()

results_to_plot_man$selec <- sample(1:20,nrow(results_to_plot_man),replace = TRUE)
results_to_plot_man <- results_to_plot_man[(results_to_plot_man$P < 5e-2 | results_to_plot_man$selec > 19),]

#tiff(paste(gwasFile,"_wo50.tiff", sep=""), units="mm", width=190, height=142, compression="lzw", res=1000)
pdf(paste0(outdir,gwasFile,".pdf"),useDingbats=TRUE)
manhattan(results_to_plot_man,main = paste("Manhattan Plot (lambda =", round(lambda, 3), ")"),cex=0.5, cex.axis=1, genomewideline = -log10(5e-8), suggestiveline = -log10(5e-6), col=c("aquamarine4", "darkgoldenrod4", "blue", "blueviolet", "chartreuse4", "firebrick2", "deepskyblue", "hotpink", "darkgoldenrod4", "darkolivegreen", "darkorange", "darkviolet"))
dev.off()

#tiff(paste(gwasFile,"_wo50_ylim20.tiff", sep=""), units="mm", width=190, height=142, compression="lzw", res=1000)
pdf(paste0(outdir,gwasFile,"_ylim20.pdf"),useDingbats=TRUE)
manhattan(results_to_plot_man,ylim = c(0,20),main = paste("Manhattan Plot (lambda =", round(lambda, 3), ")"),cex=0.5, cex.axis=1, genomewideline = -log10(5e-8), suggestiveline = -log10(5e-6), col=c("aquamarine4", "darkgoldenrod4", "blue", "blueviolet", "chartreuse4", "firebrick2", "deepskyblue", "hotpink", "darkgoldenrod4", "darkolivegreen", "darkorange", "darkviolet"))
dev.off()


