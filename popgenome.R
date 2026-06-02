
library(PopGenome)
vcf_dir <- "Africa_30/0.30_missing_pfcox3/"
vcf_files <- list.files(vcf_dir, pattern = "\\.vcf\\.gz$", full.names = TRUE)

results_list <- list()

for (file in vcf_files) {
  pop_name <- sub("\\.vcf\\.gz$", "", basename(file))
  
  message("Processing: ", pop_name)
  
  # Wrap in tryCatch to skip bad files
  tryCatch({
    gen <- readVCF(file,
                   numcols = 100,
                   tid = "Pf3D7_MIT_v3",
                   frompos = 700,
                   topos = 1500,
                   include.unknown = TRUE)
    
    gen_stats <- neutrality.stats(gen)
    print(get.neutrality(gen_stats)[[1]])

    results_list[[pop_name]] <- data.frame(
    Population = pop_name,
    TajimaD = as.numeric(gen_stats@Tajima.D),
    N_SNPS = as.numeric(gen_stats@n.segregating.sites),
    Fu_li_f = as.numeric(gen_stats@Fu.Li.F),
    Fu_li_d = as.numeric(gen_stats@Fu.Li.D),
    stringsAsFactors = FALSE
    )

  }, error = function(e) {
    message("❌ Skipping ", pop_name, " due to error: ", e$message)
  })
}

results_table <- do.call(rbind, results_list)
write.csv(results_table, "Africa_30/results/0.30_pfcox3_tajimaD_results.csv", row.names = FALSE)
print(results_table)
















# individual with slidding window
# gen <- readVCF("Africa/0.50_missing_pfcob/pfcob_Tanzania_0.50.vcf.gz",
#                    numcols = 100,
#                    tid = "Pf3D7_MIT_v3",
#                    frompos = 1,
#                    topos = 20000,
#                    include.unknown = TRUE)

# gen_win <- sliding.window.transform(gen,
#                                          width = 100,
#                                          jump = 100,
#                                          type = 2)
# gen_stats<- neutrality.stats(gen_win)
# get.neutrality(gen_stats)[[1]]
# pfcox1 - 1900 - 3500
# pfcox3 - 700 - 1500
# pfcob - 3400 - 4700













# # sliding windows
# library(PopGenome)

# vcf_dir <- "Africa/0.50_missing_pfcob/"
# vcf_files <- list.files(vcf_dir, pattern = "\\.vcf\\.gz$", full.names = TRUE)

# window_size <- 300
# step_size <- 300

# results_list <- list()

# for (file in vcf_files) {
#   pop_name <- sub("\\.vcf\\.gz$", "", basename(file))
#   message("Processing: ", pop_name)

#   tryCatch({
#     # Read VCF
#     gen <- readVCF(file,
#                    numcols = 100,
#                    tid = "Pf3D7_MIT_v3",
#                    frompos = 3400,
#                    topos = 4700,
#                    include.unknown = TRUE)

#     # Split into sliding windows
#     gen_win <- sliding.window.transform(gen,
#                                          width = window_size,
#                                          jump = step_size,
#                                          type = 2)  # 2 = fixed number of sites per window

#     gen_win_stats <- neutrality.stats(gen_win)
      
#     neutrality_df <- as.data.frame(get.neutrality(gen_win_stats)[[1]])

#     tajima_vals <- neutrality_df$Tajima.D
#     fu_li_D_vals <- neutrality_df$Fu.Li.D
#     fu_li_F_vals <- neutrality_df$Fu.Li.F
#     n_snps <- neutrality_df$n.segregating.sites


#     # Create result table for this population
#     results_list[[pop_name]] <- data.frame(
#       Population = pop_name,
#       Window = seq_along(tajima_vals),
#       N_SNPS = n_snps,
#       TajimaD = tajima_vals,
#       Fu_Li_D = fu_li_D_vals,
#       Fu_Li_F = fu_li_F_vals,
#       stringsAsFactors = FALSE
#     )

#   }, error = function(e) {
#     message("❌ Skipping ", pop_name, " due to error: ", e$message)
#   })
# }

# # Combine all into one table
# results_table <- do.call(rbind, results_list)

# # Save
# write.csv(results_table,
#           "Africa/results/0.50_pfcob_tajimaD_300bp_windows.csv",
#           row.names = FALSE)

# print(results_table)
