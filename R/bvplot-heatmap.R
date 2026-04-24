# packages ---------------------------------------------------------------
library(rtracklayer)   # import BED
library(GenomicRanges)
library(dplyr)
library(tidyr)
library(ggplot2)
library(GenomicRanges)
library(dplyr)
library(tidyr)
library(ggplot2)

te <- "MMETn-int"
# 读取BED为GRanges（无header）
read_bed_to_granges <- function(bedfile) {
  bed_df <- read.table(bedfile, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  colnames(bed_df)[1:ncol(bed_df)] <- c("chr","start","end","name","strand")[1:ncol(bed_df)]
  if(!all(c("chr","start","end") %in% colnames(bed_df))){
    stop("BED file must have at least chr, start, end columns")
  }
  GRanges(
    seqnames = bed_df$chr,
    ranges = IRanges(start = bed_df$start + 1, end = bed_df$end),
    strand = if("strand" %in% colnames(bed_df)) bed_df$strand else "*",
    name = if("name" %in% colnames(bed_df)) bed_df$name else NULL
  )
}

# 计算单个cluster的状态结果函数
process_cluster <- function(master_bed, bivalent_sets, cluster_label) {
  # Read master BED (must exist, can be empty)
  if (!file.exists(master_bed) || file.info(master_bed)$size == 0) {
    warning(paste("Master file missing or empty:", master_bed))
    return(data.frame())  # Return empty results
  }
  
  bed_df <- read.table(master_bed, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  colnames(bed_df)[1:ncol(bed_df)] <- c("chr","start","end","name","strand")[1:ncol(bed_df)]
  
  gr_master <- GRanges(
    seqnames = bed_df$chr,
    ranges   = IRanges(start = bed_df$start + 1, end = bed_df$end),
    name     = if("name" %in% colnames(bed_df)) bed_df$name else NA
  )
  
  # Initialize results table
  n <- length(gr_master)
  results <- data.frame(
    region = paste0(seqnames(gr_master), ":", start(gr_master), "-", end(gr_master)),
    stringsAsFactors = FALSE
  )
  
  # Loop over all sets
  for (setname in names(bivalent_sets)) {
    cat("Processing set:", setname, "for cluster", cluster_label, "\n")
    
    f_active <- bivalent_sets[[setname]][["active"]]
    f_inhib  <- bivalent_sets[[setname]][["inhib"]]
    
    # Safe read: empty GRanges if file missing/empty
    if (file.exists(f_active) && file.info(f_active)$size > 0) {
      gr_a <- read_bed_to_granges(f_active)
    } else {
      warning(paste("Active file missing or empty:", f_active))
      gr_a <- GRanges()
    }
    
    if (file.exists(f_inhib) && file.info(f_inhib)$size > 0) {
      gr_b <- read_bed_to_granges(f_inhib)
    } else {
      warning(paste("Inhib file missing or empty:", f_inhib))
      gr_b <- GRanges()
    }
    
    pres_a <- countOverlaps(gr_master, gr_a) > 0
    pres_b <- countOverlaps(gr_master, gr_b) > 0
    
    status <- ifelse(pres_a & pres_b, "both",
                     ifelse(pres_a, "active",
                            ifelse(pres_b, "inhibited", "none")))
    
    results[[setname]] <- status
  }
  
  results$cluster <- cluster_label
  results$region_index <- seq_len(n)
  results
}

# === 你两组数据 ===


clusters <- list(
  "Longread-transcribed" = list(
    master_bed = file.path(te, paste0(te, "_lr.bed")),
    bivalent_sets = list(
      "H3K4me3-H3K27me3" = c(active = file.path(te, "peak/E10.5", paste0(te, "_lr-H3K4me3.bed")),
                             inhib  = file.path(te, "peak/E10.5", paste0(te, "_lr-H3K27me3.bed"))),
      "H3K4me3-H3K9me3"  = c(active = file.path(te, "peak/E10.5", paste0(te, "_lr-H3K4me3.bed")),
                             inhib  = file.path(te, "peak/E10.5", paste0(te, "_lr-H3K9me3.bed"))),
      "H3K4me1-H3K27me3" = c(active = file.path(te, "peak/E10.5", paste0(te, "_lr-H3K4me1.bed")),
                             inhib  = file.path(te, "peak/E10.5", paste0(te, "_lr-H3K27me3.bed"))),
      "H3K4me1-H3K9me3"  = c(active = file.path(te, "peak/E10.5", paste0(te, "_lr-H3K4me1.bed")),
                             inhib  = file.path(te, "peak/E10.5", paste0(te, "_lr-H3K9me3.bed"))),
      "H3K27ac-H3K27me3" = c(active = file.path(te, "peak/E10.5", paste0(te, "_lr-H3K27ac.bed")),
                             inhib  = file.path(te, "peak/E10.5", paste0(te, "_lr-H3K27me3.bed"))),
      "H3K27ac-H3K9me3"  = c(active = file.path(te, "peak/E10.5", paste0(te, "_lr-H3K27ac.bed")),
                             inhib  = file.path(te, "peak/E10.5", paste0(te, "_lr-H3K9me3.bed")))
    )
  ),
  "Not-transcribed" = list(
    master_bed = file.path(te, paste0(te, "_nlr.bed")),
    bivalent_sets = list(
      "H3K4me3-H3K27me3" = c(active = file.path(te, "peak/E10.5", paste0(te, "_nlr-H3K4me3.bed")),
                             inhib  = file.path(te, "peak/E10.5", paste0(te, "_nlr-H3K27me3.bed"))),
      "H3K4me3-H3K9me3"  = c(active = file.path(te, "peak/E10.5", paste0(te, "_nlr-H3K4me3.bed")),
                             inhib  = file.path(te, "peak/E10.5", paste0(te, "_nlr-H3K9me3.bed"))),
      "H3K4me1-H3K27me3" = c(active = file.path(te, "peak/E10.5", paste0(te, "_nlr-H3K4me1.bed")),
                             inhib  = file.path(te, "peak/E10.5", paste0(te, "_nlr-H3K27me3.bed"))),
      "H3K4me1-H3K9me3"  = c(active = file.path(te, "peak/E10.5", paste0(te, "_nlr-H3K4me1.bed")),
                             inhib  = file.path(te, "peak/E10.5", paste0(te, "_nlr-H3K9me3.bed"))),
      "H3K27ac-H3K27me3" = c(active = file.path(te, "peak/E10.5", paste0(te, "_nlr-H3K27ac.bed")),
                             inhib  = file.path(te, "peak/E10.5", paste0(te, "_nlr-H3K27me3.bed"))),
      "H3K27ac-H3K9me3"  = c(active = file.path(te, "peak/E10.5", paste0(te, "_nlr-H3K27ac.bed")),
                             inhib  = file.path(te, "peak/E10.5", paste0(te, "_nlr-H3K9me3.bed")))
    )
  )
)

gap_rows_n <- 100  # number of gap rows between clusters
status_levels <- c("active", "inhibited", "both", "none")
status_colors <- c("active" = "#9E2127", "inhibited" = "#68A180", "both" = "black", "none" = "white")

# =======================
# Processing
# =======================
all_results <- list()
for(cluster_label in names(clusters)) {
  master_bed <- clusters[[cluster_label]]$master_bed
  bivalent_sets <- clusters[[cluster_label]]$bivalent_sets
  
  # Process cluster
  res <- process_cluster(master_bed, bivalent_sets, cluster_label = cluster_label)
  
  # Add bivalency column
  comb_cols <- names(bivalent_sets)
  res$bivalency <- apply(res[, comb_cols], 1, function(x) any(x == "both"))
  
  all_results[[cluster_label]] <- res
}

# Combine clusters with gap rows
gap_rows <- data.frame(
  region = paste0("gap", seq_len(gap_rows_n)),
  cluster = "Gap",
  region_index = NA
)

results_all_gap <- bind_rows(all_results[["Longread-transcribed"]],
                             gap_rows,
                             all_results[["Not-transcribed"]])

# Factor for plotting
results_all_gap$region_factor <- factor(results_all_gap$region, levels = unique(results_all_gap$region))

# Long format for ggplot
df_long <- results_all_gap %>%
  select(region, region_factor, cluster, all_of(names(clusters[["Longread-transcribed"]]$bivalent_sets))) %>%
  pivot_longer(cols = names(clusters[["Longread-transcribed"]]$bivalent_sets),
               names_to = "set", values_to = "status")

df_long$status <- factor(df_long$status, levels = status_levels)

# Compute upper and lower boundary rows for each cluster
cluster_boundaries <- results_all_gap %>%
  filter(cluster != "Gap") %>%
  group_by(cluster) %>%
  summarise(
    ymin = min(as.numeric(region_factor)),
    ymax = max(as.numeric(region_factor))
  )

# Plot heatmap with upper and lower boundaries
p <- ggplot(df_long, aes(x = set, y = region_factor, fill = status)) +
  geom_tile(width = 0.9, height = 1) +
  scale_fill_manual(values = status_colors, na.value = "white") +
  theme_minimal() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.margin = unit(c(1,1,1,4), "lines")) +
  labs(x = NULL, y = NULL, fill = "Status",
       title = "Bivalent sets: presence/absence heatmap") +
  coord_cartesian(clip = "off") +
  # Add dashed lines for upper and lower boundaries
  geom_hline(data = cluster_boundaries, aes(yintercept = ymin - 0.5), color = "black", linetype = "dashed") +
  geom_hline(data = cluster_boundaries, aes(yintercept = ymax + 0.5), color = "black", linetype = "dashed")

# Annotate cluster labels
cluster_labels <- cluster_boundaries$cluster
cluster_positions <- (cluster_boundaries$ymin + cluster_boundaries$ymax) / 2
for(i in seq_along(cluster_labels)){
  p <- p + annotate("text", x = 0.5 - 0.6, y = cluster_positions[i],
                    label = cluster_labels[i], hjust = 0.75, size = 3.5)
}

print(p)

# Save CSV
write.csv(all_results[["Longread-transcribed"]],
          file = file.path(te, paste0(te, "-lr-modification.csv")),
          row.names = FALSE)