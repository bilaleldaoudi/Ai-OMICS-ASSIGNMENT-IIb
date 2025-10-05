# Ai-OMICS-ASSIGNMENT-IIb

setwd("H:/STUDYING/AI_Omics_Internship_2025")
dir.create("Microarray_Analysing")
setwd("H:/STUDYING/AI_Omics_Internship_2025/Microarray_Analysing")
dir.create("Processed_Data")
dir.create("R_Script")
dir.create("Raw_Data")
dir.create("Results")

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(c("GEOquery","affy","limma" ,"arrayQualityMetrics",
                       "AnnotationDbi", "hgu133plus2.db"))
#download the libraries
BiocManager::install(c("GEOquery","affy","limma","arrayQualityMetrics","AnnotationDbi","hgu133plus2.db"), ask = FALSE, force = TRUE)
library(GEOquery)
library(affy)
library(arrayQualityMetrics)
library(limma)
library(AnnotationDbi)
library(hgu133plus2.db)
library(hgu133plus2.db)
library(dplyr)

Bilal_data <- getGEO("GSE79973",GSEMatrix = TRUE)
expression_data <- exprs(Bilal_data$GSE79973_series_matrix.txt.gz)
feature_data <- fData(Bilal_data$GSE79973_series_matrix.txt.gz)
phenotype_data <- pData(Bilal_data$GSE79973_series_matrix.txt.gz)
sum(is.na(phenotype_data$source_name_ch1))
getGEOSuppFiles("GSE79973",baseDir = "Raw_Data", makeDirectory = TRUE)
file.exists("Raw_Data/GSE79973/GSE79973_RAW.tar")
untar("Raw_Data/GSE79973/GSE79973_RAW.tar", exdir = "Raw_Data/CEL_Files")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("affy", ask = FALSE)
library(affy)
cel_dir <-("Raw_Data/CEL_Files")
list.files("Raw_Data/GSE79973", recursive = TRUE)
raw_data <- ReadAffy(celfile.path = "Raw_Data/CEL_Files")
raw_data

#QC
arrayQualityMetrics(expressionset = raw_data,
                    outdir = "Results/QC_Raw_Data",
                    force = TRUE,
                    do.logtrasform = TRUE)
 normalized_data <- rma(raw_data)
 arrayQualityMetrics(expressionset = normalized_data[,c(1, 8 , 9, 11, 20)],
                     outdir = "Results/QC_Normalized_Data",
                     force = TRUE) 
 #NORMALIZATIOn
 
processed_data <- as.data.frame(exprs(normalized_data))
dim(processed_data)

# calculate the median intensity of probe 
row_median <- rowMedians(as.matrix(processed_data))
row_median

#plot the distribution of median intensities of probes
hist(row_median,
     breaks = 100,
     freq = FALSE,
     main = "Median Intensity Distribution")

threshold <- 3.5

abline(v = threshold, col = "black",lwd = 2)
indx<- row_median > threshold
indx

filtered_data <- processed_data[indx,]
colnames(filtered_data) <- rownames(phenotype_data)
processed_data <- filtered_data
class(phenotype_data$source_name_ch1)

groups <- factor(phenotype_data$source_name_ch1,
                 levels = c("gastric mucosa" , "gastric adenocarcinoma") ,
                 label = c("normal", "cancer"))
