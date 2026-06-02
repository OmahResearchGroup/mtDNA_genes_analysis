
setwd("Nigeria_filt-30")

library(data.table)
library(dplyr)
library(ggplot2)

# LD for CR,AD,LG
ld_dir <- "plink_ld_all3"
ld_files <- list.files(ld_dir, pattern = "\\.ld\\.gz$", full.names = TRUE)


ld_list <- lapply(ld_files, function(f) {
  if (file.size(f) == 0) return(NULL)  # skip empty files
  
  dat <- tryCatch({
    fread(f, header = TRUE, sep = " ", fill = TRUE,
          colClasses = list(
            character = c("CHR_A", "SNP_A", "CHR_B", "SNP_B"),
            numeric   = c("BP_A", "BP_B", "R2")
          ))
  }, error = function(e) {
    message("❌ Skipping ", f, " due to error: ", e$message)
    return(NULL)
  })
  
  if (!is.null(dat) && nrow(dat) > 0) {
    dat$Population <- sub("\\.ld\\.gz$", "", basename(f))
    return(dat)
  } else {
    return(NULL)
  }
})

ld_all <- bind_rows(ld_list)

# Add genomic distance
ld_all <- ld_all %>% mutate(Distance = abs(BP_B - BP_A))

ld_all <- ld_all %>% filter(R2 >= 0, !is.na(R2))  

# Extract gene and Country
ld_all <- ld_all %>%
  mutate(
    Gene = sub("_.*", "", Population),              
    Country = sub("^[^_]+_", "", Population)          
  )

# Compute dynamic bin sizes
ld_summary <- ld_all %>%
  filter(R2 >= 0, !is.na(R2)) %>%
  group_by(Gene) %>%
  mutate(
    gene_length = max(Distance),             # max pairwise distance in gene
    n_bins = pmax(5, pmin(10, ceiling(gene_length / 100)))  # 5–10 bins, ~100bp min
  ) %>%
  ungroup() %>%
  group_by(Gene, Country) %>%
  mutate(
    bin = cut(Distance,
              breaks = seq(0, max(Distance), length.out = unique(n_bins) + 1),
              labels = FALSE)
  ) %>%
  group_by(Gene, Country, bin) %>%
  summarise(mean_r2 = mean(R2, na.rm = TRUE), .groups = "drop")

# bin info
bin_info <- ld_all %>%
  group_by(Gene) %>%
  summarise(
    gene_length = max(Distance, na.rm = TRUE),
    n_bins = pmax(5, pmin(10, ceiling(gene_length / 100))),
    bin_size = round(gene_length / n_bins, 1),
    .groups = "drop"
  )

print(bin_info)

heatmap_data <- ld_summary %>%
  select(Country, bin, mean_r2) %>%
  pivot_wider(names_from = bin, values_from = mean_r2)

# Convert to matrix
mat <- as.matrix(heatmap_data[,-1])
rownames(mat) <- heatmap_data$Country

# Drop rows with no variation
#mat <- mat[rowSums(is.na(mat)) < ncol(mat), , drop = FALSE]
#mat <- mat[apply(mat, 1, function(x) length(unique(na.omit(x))) > 1), , drop = FALSE]

# Labels
labels <- ifelse(is.na(mat), "", sprintf("%.4f", mat))

# Get caption info for this gene
caption_text <- bin_info %>%
  mutate(txt = paste0("LD decay for ", Gene,
                      " (gene length ~", gene_length, " bp; ",
                      n_bins, " bins of ~", bin_size, " bp)")) %>% pull(txt)

# Plot
p <- pheatmap(mat,
              cluster_rows = FALSE,
              cluster_cols = FALSE,
              main = caption_text,
              color = colorRampPalette(c("white", "red"))(50),
              na_col = "grey",
              fontsize_row = 9, fontsize_col = 9,
              angle_col = 45,
              display_numbers = labels,
              fontsize_number = 7)




























# Pairwise SNP–SNP LD
ld_file <- "pfcob_CR.ld.gz"
dat <- fread(cmd = paste("gzcat", shQuote(ld_file)))

# Keep only needed cols
dat <- dat %>%
  select(BP_A, BP_B, R2) %>%
  mutate(BP_A = as.integer(BP_A),
         BP_B = as.integer(BP_B),
         R2   = as.numeric(R2)) %>%
  filter(!is.na(R2), R2 >= 0)

# Get unique SNP positions and assign indices
snps <- sort(unique(c(dat$BP_A, dat$BP_B)))
snp_idx <- setNames(seq_along(snps), snps)

dat <- dat %>%
  mutate(x = snp_idx[as.character(BP_A)],
         y = snp_idx[as.character(BP_B)]) %>%
  filter(y > x)  # upper triangle

# Create all SNP pairs in the upper triangle
all_pairs <- expand.grid(x = seq_along(snps), y = seq_along(snps)) %>%
  filter(y > x)  # keep only upper triangle

# Merge with your LD data
full_ld <- all_pairs %>%
  left_join(dat %>% select(x, y, R2), by = c("x", "y"))

# Now plot
ggplot(full_ld, aes(x = x, y = y, fill = R2)) +
  geom_tile(color = "white") +
  #geom_text(aes(label = round(R2, 2)), size = 1.9) +
  scale_fill_gradient(
    low = "white", high = "red",
    na.value = "grey",
    limits = c(0, 1)  # <- force scale from 0 to 1
  ) +
  scale_x_continuous(breaks = seq_along(snps), labels = snps) +
  scale_y_continuous(breaks = seq_along(snps), labels = snps) +
  coord_fixed() +
  labs(
    x = "SNP position (BP)",
    y = "SNP position (BP)",
    fill = expression(r^2),
    title = "Pairwise SNP–SNP LD (r²) heatmap for pfcob (Cross River)"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, size = 6),
    axis.text.y = element_text(size = 6)
  )



