## ---- summarize each setting using simple vectors ----
setwd("/home/remote/Connie/Results")
path = "/home/remote/Connie" ### With the datasets
path = "G:\\My Drive\\PhD UHasselt Connie.zip (Unzipped Files)\\Adaptive test\\ADATEST\\R code\\Data\\MIDASim\\Sim_datasets\\Dietswap2_list"
files <- list.files(path=path, pattern = "\\.RData$", full.names = TRUE) 
for(file in files) {load(file)} 
settings_list <- c( 
  ## DIETSWAP 
  "Setting1_n50_b1.5_rnt13", "Setting2_n200_b1.5_rnt13", 
  "Setting3_n50_b3_rnt13", "Setting4_n200_b3_rnt13", 
  "Setting5_n50_b5_rnt13", "Setting6_n200_b5_rnt13", 
  "Setting7_n50_b1.5_rnt26", "Setting8_n200_b1.5_rnt26", 
  "Setting9_n50_b3_rnt26", "Setting10_n200_b3_rnt26", 
  "Setting11_n50_b5_rnt26", "Setting12_n200_b5_rnt26"#,
  
  ## IBD 
 # "Setting1_n50_b1.5_rnt61", "Setting2_n200_b1.5_rnt61", 
 # "Setting3_n50_b3_rnt61", "Setting4_n200_b3_rnt61", 
 # "Setting5_n50_b5_rnt61", "Setting6_n200_b5_rnt61", 
 # "Setting7_n50_b1.5_rnt123", "Setting8_n200_b1.5_rnt123", 
 # "Setting9_n50_b3_rnt123", "Setting10_n200_b3_rnt123", 
 # "Setting11_n50_b5_rnt123", "Setting12_n200_b5_rnt123" 
) 

datasets_per_setting <- list( 
  ## DIETSWAP 
  Setting1_n50_b1.5_rnt13=Setting1_n50_b1.5_rnt13, 
  Setting2_n200_b1.5_rnt13=Setting2_n200_b1.5_rnt13, 
  Setting3_n50_b3_rnt13=Setting3_n50_b3_rnt13, 
  Setting4_n200_b3_rnt13=Setting4_n200_b3_rnt13, 
  Setting5_n50_b5_rnt13=Setting5_n50_b5_rnt13, 
  Setting6_n200_b5_rnt13=Setting6_n200_b5_rnt13, 
  Setting7_n50_b1.5_rnt26=Setting7_n50_b1.5_rnt26, 
  Setting8_n200_b1.5_rnt26=Setting8_n200_b1.5_rnt26, 
  Setting9_n50_b3_rnt26=Setting9_n50_b3_rnt26, 
  Setting10_n200_b3_rnt26=Setting10_n200_b3_rnt26, 
  Setting11_n50_b5_rnt26=Setting11_n50_b5_rnt26, 
  Setting12_n200_b5_rnt26=Setting12_n200_b5_rnt26#,
#  
#  ## IBD 
#  Setting1_n50_b1.5_rnt61=Setting1_n50_b1.5_rnt61, 
#  Setting2_n200_b1.5_rnt61 =Setting2_n200_b1.5_rnt61, 
#  Setting3_n50_b3_rnt61=Setting3_n50_b3_rnt61, 
#  Setting4_n200_b3_rnt61=Setting4_n200_b3_rnt61, 
#  Setting5_n50_b5_rnt61=Setting5_n50_b5_rnt61, 
#  Setting6_n200_b5_rnt61=Setting6_n200_b5_rnt61, 
#  Setting7_n50_b1.5_rnt123=Setting7_n50_b1.5_rnt123, 
#  Setting8_n200_b1.5_rnt123=Setting8_n200_b1.5_rnt123, 
#  Setting9_n50_b3_rnt123=Setting9_n50_b3_rnt123, 
#  Setting10_n200_b3_rnt123=Setting10_n200_b3_rnt123, 
#  Setting11_n50_b5_rnt123=Setting11_n50_b5_rnt123, 
#  Setting12_n200_b5_rnt123=Setting12_n200_b5_rnt123 
) 

# Function to extract setting info from the name 
extract_setting_info <- function(setting_name) { 
  parts <- strsplit(setting_name, "_")[[1]] 
  setting_number <- gsub("Setting", "", parts[1]) 
  sample_size <- as.numeric(gsub("n", "", parts[2])) 
  beta <- as.numeric(gsub("b", "", parts[3])) 
  causal_taxa <- as.numeric(gsub("rnt", "", parts[4])) 
  list(Setting = paste("Setting", setting_number), 
       SampleSize = sample_size, 
       Beta = beta, 
       CausalTaxa = causal_taxa) 
}

# Initialize list to store full simulation outputs (sim_res) for every dataset 
res_comp <- list() 
final_summary <- list() 
#set.seed(19)

system.time(
for (setting_name in settings_list) {
  datasets <- datasets_per_setting[[setting_name]]
  if (!is.null(names(datasets))) {
    datasets <- datasets[order(as.numeric(names(datasets)))]
  }
  n_sims <- length(datasets)
 
  eval_list <- list()
  comp_res<-list()
  # run and extract
  for (i in seq_along(datasets)) {
    res <- ADAM_main(datasets[[i]], B=100, seed=172)
    res_comp[[i]] <- res
    eval_df <- eval(alpha=0.05, pval= res$test_result$adjP, isDA=res$test_result$isDA)
    eval_list[[i]] <- eval_df    
    }
  comp_res[[setting_name]] <- res_comp
  
  combined_results <- do.call(rbind, eval_list)
  avg_metrics <- colMeans(combined_results[, c("Type_I_error","Sensitivity","FDR")], na.rm = TRUE)
  setting_info <- extract_setting_info(setting_name)
  
  # summary for this setting
  final_summary[[length(final_summary) + 1]] <- data.frame(
    SimMethod = "MIDASim",
    Method = "ADAM",
    FDR = avg_metrics["FDR"],
    Sensitivity = avg_metrics["Sensitivity"],
    Type_I_error = avg_metrics["Type_I_error"],
    SampleSize = setting_info$SampleSize,
    Beta       = setting_info$Beta,
    CausalTaxa = setting_info$CausalTaxa,
    Setting    = setting_info$Setting,
    stringsAsFactors = FALSE
  )
  
  message("Done: ", setting_name)
  ADAM_comp <- do.call(rbind, final_summary)
  write.csv(ADAM_comp, file = paste0("ADAM_Dietswap_IBD_comp2", setting_name, ".csv"),
            row.names = FALSE)
  save(comp_res, file = paste0("ADAM_Dietswap_IBD_compres2", setting_name,".RData"))
  print(setting_name)
})

final_summary_df <- do.call(rbind, final_summary)
View(final_summary_df)


combined_results <- do.call(rbind, eval_list)
combined_results <- as.data.frame(combined_results)
combined_results$FDR[is.na(combined_results$FDR)] <- 0

# Turn each list-column into a numeric vector
combined_results$Type_1_error <- unlist(combined_results$Type_1_error)
combined_results$Power <- unlist(combined_results$Sensitivity)
combined_results$Specificity <- unlist(combined_results$FDR)
combined_results$Sensitivity <- unlist(combined_results$Sensitivity)
combined_results$FDR <- unlist(combined_results$FDR)
colMeans(combined_results)
ADAM_Dietswap_comp1 = combined_results
write.csv(ADAM_Dietswap_comp1, file = "ADAM_Dietswap_comp1.csv", row.names = FALSE)
