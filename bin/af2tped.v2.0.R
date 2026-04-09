library(data.table)
library(stringr)

args <- commandArgs(trailingOnly=TRUE)
input_file <- args[1]
outDir <- args[2]
outPre <- args[3]

# Efficient sample name processing -----------------------------------------
header <- readLines(input_file, n=1)
col_names <- unlist(strsplit(header, "\t", fixed=TRUE))
samples <- col_names[-1]  # First column is SNP ID

# Clean sample names with single regex match (more efficient than multiple substitutions)
samples_clean <- str_extract(samples, "(?<=])[^:]+")

# Generate .tfam file ------------------------------------------------------
tfam <- data.frame(
  FID = samples_clean,
  IID = samples_clean,
  ID1 = NA,
  ID2 = NA,
  Sex = NA,
  Phenotype = NA,
  check.names = FALSE
)

if (!dir.exists(outDir)) dir.create(outDir, recursive=TRUE)
fwrite(tfam, paste0(outDir, "/", outPre, ".tfam"), sep="\t", col.names=F, quote=F)

# Streaming processing for .tped file --------------------------------------
con <- file(input_file, "r")
readLines(con, n=1)  # Skip header line

tped_con <- file(paste0(outDir, "/", outPre, ".tped"), "w")
on.exit({close(con); close(tped_con)}, add=TRUE)

while(length(line <- readLines(con, n=1)) > 0) {
  # Low-memory line splitting
  fields <- unlist(strsplit(line, "\t", fixed=TRUE))
  
  # Extract chromosome and position
  snp_info <- strsplit(fields[1], "_", fixed=TRUE)[[1]]
  chr <- snp_info[1]
  pos <- snp_info[2]
  
  # Handle missing values directly
  vals <- ifelse(fields[-1] == ".", NA, fields[-1])
  
  # Build output line
  output <- paste(c(chr, fields[1], ".", pos, vals), collapse="\t")
  
  writeLines(output, tped_con)
}
