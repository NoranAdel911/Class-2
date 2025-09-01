output_dir <- "Results"
if(!dir.exists(output_dir)){
  dir.create(output_dir)
}

files_to_process <- c("DEGs_data_1.csv", "DEGs_data_2.csv")

classify_gene <- function(logFC, padj) {
  if (logFC > 1 && padj < 0.05) {
    return("Upregulated")
  } else if (logFC < -1 && padj < 0.05) {
    return("Downregulated")
  } else {
    return("Not_Significant")  # Note the underscore
  }
}

for (file_names in files_to_process) {
  cat("\nProcessing:", file_names, "\n")
  
  data <- read.csv(file_names)
  
  # Replace missing padj values with 1
  data$padj[is.na(data$padj)] <- 1
  
  data$status <- mapply(classify_gene, data$logFC, data$padj)
  
  output_file_path <- file.path(output_dir, paste0("Processed_", file_names))
  write.csv(data, output_file_path, row.names = FALSE)
  
  cat("\nSummary for", file_names, ":\n")
  status_table <- table(data$status)
  print(status_table)
  
  cat("\nSignificant genes:", sum(data$status != "Not_Significant"), "\n")
  cat("Upregulated genes:", sum(data$status == "Upregulated"), "\n")
  cat("Downregulated genes:", sum(data$status == "Downregulated"), "\n")
}