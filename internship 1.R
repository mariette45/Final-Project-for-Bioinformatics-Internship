if (!requireNamespace("BiocManager", quietly = TRUE)) 
  install.packages("BiocManager")

# Install Bioconductor packages
BiocManager::install(c("GEOquery","affy","arrayQualityMetrics"),force = TRUE)
library(GEOquery)


data_file<- getGEO("GSE100054", GSEMatrix = TRUE)

expression_data <- exprs(data_file$GSE100054_series_matrix.txt)

feature_data <- fData(data_file$GSE100054_series_matrix.txt)

#nrow(feature_data)
#ncol(feature_data)
phenotype_data <- pData(data_file$GSE100054_series_matrix.txt)

sum(is.na(phenotype_data$GSE100054_series_matrix.txt))
untar("Raw_Data/GSE100054/GSE100054_RAW.tar", exdir = "Raw_Data/GSE100054")
unzip("Raw_Data/E-GEOD-100054.zip", exdir = "Raw_Data/E_GEOD100054")
setwd("C:/Users/Bavly/Documents/Raw_Data/GSE100054")


# 1. List the files in the current folder (GSE100054)
files_to_move <- list.files(pattern = "\\.CEL(\\.gz)?$", full.names = TRUE)

# 2. Set the destination path (../ means up one level)
destination <- "../CEL_Files"

# 3. Build the full new path for each file
new_paths <- file.path(destination, basename(files_to_move))

# 4. Move the files
file.rename(from = files_to_move, to = new_paths)

# Check the new location
list.files(destination)
library(affy)
raw_data <- ReadAffy(celfile.path = "C:/Users/Bavly/Documents/Raw_Data/CEL_Files")
raw_data
BiocManager::install("hgu133plus2cdf")
BiocManager::install("clariomdhumancdf")
BiocManager::install("oligo")
BiocManager::install("pd.clariom.d.human")
library(oligo)

cel_path <- "C:/Users/Bavly/Documents/Raw_Data/CEL_Files"
cel_filenames <- list.files(path = cel_path, pattern = "\\.CEL(\\.gz)?$", full.names = TRUE)
raw_data <- read.celfiles(cel_filenames)
raw_data

BiocManager::install("arrayQualityMetrics", force = TRUE)
library(arrayQualityMetrics)

arrayQualityMetrics(expressionset = raw_data,
                    outdir = "Results/QC_Raw_Data",
                    force = TRUE,
                    do.logtransform = TRUE)

normalized_data <- rma(raw_data)
warning()
arrayQualityMetrics(expressionset = normalized_data,
                    outdir = "Results/QC_Normalized_Data",
                    force = TRUE)
warning()
#before normalization there were 20 warnings 
#after normalization there were 19 warnings
exprs_matrix <- exprs(normalized_data)
dim(exprs_matrix)