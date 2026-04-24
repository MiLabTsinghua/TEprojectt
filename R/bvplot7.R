# =======================================================================
# Bivalent-loci transcript metrics for one TE
# =======================================================================
rm(list = ls())
library(rtracklayer)
library(GenomicRanges)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

te <- "MMETn-int"  # change this per TE

# ----------------------------
# Helper: coordinate fixer
# ----------------------------
fix_coords <- function(df, chr_col = "chr", start_col = "start", end_col = "end") {
  start_num <- suppressWarnings(as.numeric(df[[start_col]]))
  end_num   <- suppressWarnings(as.numeric(df[[end_col]]))
  
  keep <- !is.na(start_num) & !is.na(end_num)
  dropped <- sum(!keep)
  if (dropped > 0) {
    message("Dropped ", dropped, " rows with non-numeric coordinates.")
  }
  
  df <- df[keep, , drop = FALSE]
  start_num <- start_num[keep]
  end_num   <- end_num[keep]
  
  df[[start_col]] <- pmin(start_num, end_num)
  df[[end_col]]   <- pmax(start_num, end_num)
  
  if (chr_col %in% colnames(df)) {
    df[[chr_col]] <- as.character(df[[chr_col]])
    df[[chr_col]] <- ifelse(grepl("^chr", df[[chr_col]]),
                            df[[chr_col]],
                            paste0("chr", df[[chr_col]]))
  }
  
  df
}

read_bed_safe <- function(file, state) {
  if (!file.exists(file)) {
    message("File NOT found: ", file)
    return(NULL)
  }
  
  bed_df <- read.table(file, header = FALSE, stringsAsFactors = FALSE)
  if (ncol(bed_df) < 3) {
    message("  < 3 columns, skipping: ", file)
    return(NULL)
  }
  
  colnames(bed_df)[1:3] <- c("seqnames", "start", "end")
  
  # Coerce to numeric
  start_num <- suppressWarnings(as.numeric(bed_df$start))
  end_num   <- suppressWarnings(as.numeric(bed_df$end))
  
  good <- !is.na(start_num) & !is.na(end_num)
  dropped_na <- sum(!good)
  if (dropped_na > 0) {
    message("  Dropped ", dropped_na,
            " rows with non-numeric coords in ", basename(file))
  }
  if (!any(good)) {
    message("  No usable rows left in ", basename(file))
    return(NULL)
  }
  
  start_num <- start_num[good]
  end_num   <- end_num[good]
  seqnames_good <- bed_df$seqnames[good]
  
  # Fix reversed intervals instead of dropping them
  start_fix <- pmin(start_num, end_num)
  end_fix   <- pmax(start_num, end_num)
  
  n_reversed <- sum(end_num < start_num)
  message("  Reversed coords fixed in ", n_reversed, " rows in ", basename(file))
  
  gr <- GRanges(
    seqnames = seqnames_good,
    ranges   = IRanges(start = start_fix, end = end_fix)
  )
  gr$state <- state
  gr
}

# Optional helper, currently unused but kept for sanity
read_transcripts <- function(file, state) {
  if (!file.exists(file)) {
    message("File NOT found: ", file)
    return(NULL)
  }
  
  bed_df <- read.table(file, header = FALSE, stringsAsFactors = FALSE)
  if (nrow(bed_df) == 0 || ncol(bed_df) < 3) {
    message("No usable rows in ", file)
    return(NULL)
  }
  
  colnames(bed_df)[1:3] <- c("seqnames", "start", "end")
  bed_df <- fix_coords(bed_df, "seqnames","start","end")
  
  GRanges(
    seqnames = bed_df$seqnames,
    ranges   = IRanges(start = bed_df$start, end = bed_df$end),
    state    = state
  )
}

# ----------------------------
# Load transcripts (E10.5, E12.5)
# ----------------------------
timepoints_transcript <- c("E10.5", "E12.5")

all_gr <- GRanges()
for (tp in timepoints_transcript) {
  base_dir <- file.path("long_read_bed/merged_beds", tp, te)
  message("\n=== Timepoint: ", tp, " | base_dir: ", base_dir, " ===")
  
  files <- list(
    ac = file.path(base_dir, paste0(te,"-ac.bed")),
    p  = file.path(base_dir, paste0(te,"-p.bed")),
    s  = file.path(base_dir, paste0(te,"-s.bed"))
  )
  print(files)
  
  gr_list <- lapply(names(files), function(nm) read_bed_safe(files[[nm]], nm))
  gr_list <- Filter(Negate(is.null), gr_list)
  if (length(gr_list) > 0) {
    gr_tp <- suppressWarnings(do.call(c, gr_list))
    gr_tp$timepoint <- tp
    message("Total transcripts at ", tp, ": ", length(gr_tp))
    all_gr <- suppressWarnings(c(all_gr, gr_tp))
  } else {
    message("No valid transcripts at ", tp)
  }
}

message("\nTotal transcripts in all_gr: ", length(all_gr))
if (length(all_gr) == 0) {
  stop("No transcripts found for TE ", te, ". Cannot compute plots/metrics.")
}

table(all_gr$state, all_gr$timepoint)

# ----------------------------
# Read ALL loci from te/te.bed
# ----------------------------
loci_file <- file.path(te, paste0(te, ".bed"))
if (!file.exists(loci_file)) {
  stop("Locus BED not found: ", loci_file)
}

loci_df <- read.table(loci_file, header = FALSE, stringsAsFactors = FALSE)
if (ncol(loci_df) < 3) stop("Locus BED has fewer than 3 columns: ", loci_file)
colnames(loci_df)[1:3] <- c("chr", "start", "end")
loci_df <- fix_coords(loci_df, "chr","start","end")

loci_gr <- GRanges(
  seqnames = loci_df$chr,
  ranges   = IRanges(start = loci_df$start, end = loci_df$end)
)
loci_gr$locus_id <- seq_along(loci_gr)
message("Total loci in ", loci_file, ": ", length(loci_gr))

# ----------------------------
# Map transcripts to loci
# ----------------------------
hits <- findOverlaps(all_gr, loci_gr)
transcript_locus <- rep(NA_integer_, length(all_gr))
transcript_locus[queryHits(hits)] <- subjectHits(hits)

df_trans <- data.frame(
  transcript_id = seq_along(all_gr),
  locus_id      = transcript_locus,
  state         = as.character(all_gr$state),
  timepoint     = as.character(all_gr$timepoint),
  stringsAsFactors = FALSE
)

message("Transcripts before locus filter: ", nrow(df_trans))
df_trans <- df_trans[!is.na(df_trans$locus_id), ]
message("Transcripts mapped to loci: ", nrow(df_trans))

if (nrow(df_trans) == 0) {
  stop("No transcripts map back to loci in ", loci_file,
       ". Cannot compute metrics.")
}

# ----------------------------
# Aggregate counts per locus (optional summary)
# ----------------------------
locus_counts <- df_trans %>%
  group_by(locus_id) %>%
  summarise(
    n_ac    = sum(state == "ac"),
    n_s     = sum(state == "s"),
    n_p     = sum(state == "p"),
    total_n = n(),
    .groups = "drop"
  )

# ----------------------------
# Read histone modification peaks (only E10.5, E12.5)
# ----------------------------
mods <- c("H3K4me1","H3K4me3","H3K27ac","H3K27me3","H3K9me3")
histone_timepoints <- c("E10.5","E12.5")
peak_list <- list()

read_peak_bed_safe <- function(bedfile, tp, mod) {
  if (!file.exists(bedfile)) {
    message("Peak file not found: ", bedfile)
    return(NULL)
  }
  
  bed_df <- read.table(bedfile, header = TRUE, stringsAsFactors = FALSE)
  colnames(bed_df)[1:3] <- c("chr", "start", "end")
  bed_df <- fix_coords(bed_df, "chr","start","end")
  if (nrow(bed_df) == 0) {
    message("No usable peaks in ", bedfile)
    return(NULL)
  }
  
  GRanges(
    seqnames = bed_df$chr,
    ranges   = IRanges(start = bed_df$start, end = bed_df$end),
    mod      = mod,
    timepoint= tp
  )
}

for (tp in histone_timepoints) {
  for (mod in mods) {
    bedfile <- file.path("long_read_bed/peak", tp,
                         paste0(tp,"-",mod,"_mspc/ConsensusPeaks.bed"))
    gr <- read_peak_bed_safe(bedfile, tp, mod)
    if (!is.null(gr)) {
      peak_list[[paste(tp, mod, sep = "_")]] <- gr
    }
  }
}

# ----------------------------
# Define bivalent combinations
# ----------------------------
biv_combos <- list(
  c("H3K4me3","H3K27me3"),
  c("H3K4me3","H3K9me3"),
  c("H3K4me1","H3K27me3"),
  c("H3K4me1","H3K9me3"),
  c("H3K27ac","H3K27me3"),
  c("H3K27ac","H3K9me3")
)

# ----------------------------
# Compute bivalency per locus and timepoint
# ----------------------------
locus_biv <- matrix(
  FALSE,
  nrow = length(loci_gr),
  ncol = length(histone_timepoints),
  dimnames = list(as.character(seq_along(loci_gr)), histone_timepoints)
)

for (tp in histone_timepoints) {
  for (combo in biv_combos) {
    key1 <- paste(tp, combo[1], sep = "_")
    key2 <- paste(tp, combo[2], sep = "_")
    
    if (key1 %in% names(peak_list) && key2 %in% names(peak_list)) {
      pres1 <- countOverlaps(loci_gr, peak_list[[key1]]) > 0
      pres2 <- countOverlaps(loci_gr, peak_list[[key2]]) > 0
      locus_biv[, tp] <- locus_biv[, tp] | (pres1 & pres2)
    }
  }
}

# ----------------------------
# Compute metrics per timepoint (matching transcripts & histones)
# ----------------------------
metrics_list <- list()

for (tp in histone_timepoints) {
  # bivalent loci at this histone timepoint
  biv_idx <- which(locus_biv[, tp])
  
  # transcripts from THIS timepoint only
  df_trans_tp <- df_trans %>% filter(timepoint == tp)
  n_total_tp  <- nrow(df_trans_tp)
  
  # bivalent-loci–derived transcripts at THIS timepoint
  df_biv_trans_tp <- df_trans_tp %>% filter(locus_id %in% biv_idx)
  n_biv_transcripts <- nrow(df_biv_trans_tp)
  
  message("Timepoint ", tp,
          " | number of bivalent transcripts: ", n_biv_transcripts,
          "; number of total transcripts: ", n_total_tp,
          "; Proportion: ",
          ifelse(n_total_tp > 0, n_biv_transcripts / n_total_tp, NA_real_))
  
  # overall transcript counts per type (within this timepoint)
  type_all <- df_trans_tp %>%
    count(state, name = "n_all")
  
  # bivalent-derived transcript counts per type (within this timepoint)
  type_biv <- df_biv_trans_tp %>%
    count(state, name = "n_biv")
  
  total_biv_tp <- sum(type_biv$n_biv, na.rm = TRUE)
  
  df_tp <- full_join(type_all, type_biv, by = "state") %>%
    replace_na(list(n_all = 0L, n_biv = 0L)) %>%
    mutate(
      histone_timepoint = tp,
      # (1) per-type proportion of bivalent-loci–derived transcripts
      #     relative to all transcripts at this timepoint
      prop_biv_type = if (n_total_tp > 0) n_biv / n_total_tp else NA_real_,
      # proportion of each type among all transcripts at this timepoint
      prop_total    = if (n_total_tp > 0) n_all / n_total_tp else NA_real_,
      # (2) enrichment: P(type from bivalent) / P(type overall)
      enrichment    = ifelse(prop_total > 0, prop_biv_type / prop_total, NA_real_),
      # (3) preference among bivalent-derived transcripts at this timepoint
      pref          = if (total_biv_tp > 0) n_biv / total_biv_tp else 0
    )
  
  metrics_list[[tp]] <- df_tp
}

df_metrics <- bind_rows(metrics_list)

# nice labels
state_labels <- c(ac = "Active Chimeric",
                  s  = "Active Solo",
                  p  = "Passive")
df_metrics$state_name <- state_labels[df_metrics$state]

# ensure timepoint order matches histone_timepoints (E10.5, E12.5)
df_metrics$histone_timepoint <- factor(
  df_metrics$histone_timepoint,
  levels = histone_timepoints
)

# ----------------------------
# Plotting style
# ----------------------------
cols <- c("Active Chimeric" = "#F39B7FFF",
          "Active Solo"    = "#58A4C3",
          "Passive"        = "black")

lts  <- c("Active Chimeric" = "solid",
          "Active Solo"     = "solid",
          "Passive"         = "dotted")

base_theme <- theme_minimal(base_size = 14) +
  theme(
    panel.grid  = element_blank(),
    axis.line   = element_line(color = "black"),
    axis.ticks  = element_line(color = "black"),
    axis.text   = element_text(color = "black")
  )

# ----------------------------
# Plot (1) per-type proportion of bivalent-loci-derived transcripts
# ----------------------------
p1 <- ggplot(df_metrics,
             aes(x = histone_timepoint, y = prop_biv_type,
                 color = state_name, group = state_name,
                 linetype = state_name)) +
  geom_line(size = 1.2) +
  geom_point(size = 3) +
  scale_color_manual(values = cols) +
  scale_linetype_manual(values = lts) +
  scale_y_continuous(limits = c(0, 0.3)) +
  base_theme +
  labs(
    title = paste(te,"\nProportion of bivalent-loci–derived transcripts (per type)"),
    x     = "Timepoint",
    y     = "Proportion",
    color = "Transcription state",
    linetype = "Transcription state"
  )

# ----------------------------
# Plot (2) enrichment
# ----------------------------
p2 <- ggplot(df_metrics,
             aes(x = histone_timepoint, y = enrichment,
                 color = state_name, group = state_name,
                 linetype = state_name)) +
  geom_line(size = 1.2) +
  geom_point(size = 3) +
  scale_color_manual(values = cols) +
  scale_linetype_manual(values = lts) +
  scale_y_continuous(limits = c(0, 1)) +
  base_theme +
  labs(
    title = paste(te, "\nEnrichment of bivalent-loci–derived transcripts"),
    x     = "Timepoint",
    y     = "Enrichment",
    color = "Transcription state",
    linetype = "Transcription state"
  )

# ----------------------------
# Plot (3) type preference among bivalent-derived transcripts
# ----------------------------
p3 <- ggplot(df_metrics,
             aes(x = histone_timepoint, y = pref,
                 color = state_name, group = state_name,
                 linetype = state_name)) +
  geom_line(size = 1.2) +
  geom_point(size = 3) +
  scale_color_manual(values = cols) +
  scale_linetype_manual(values = lts) +
  scale_y_continuous(limits = c(0, 1)) +
  base_theme +
  labs(
    title = paste("Bivalent-loci–derived type preference"),
    x     = "Timepoint",
    y     = "Preference",
    color = "Transcription state",
    linetype = "Transcription state"
  )

# ----------------------------
# Plot (4) number of bivalent-derived transcripts
# ----------------------------
p4 <- ggplot(df_metrics,
             aes(x = histone_timepoint, y = n_biv,
                 color = state_name, group = state_name,
                 linetype = state_name)) +
  geom_line(size = 1.2) +
  geom_point(size = 3) +
  scale_color_manual(values = cols) +
  scale_linetype_manual(values = lts) +
  scale_y_continuous(limits = c(0, 3500)) +
  base_theme +
  labs(
    title   = te,
    x       = "Timepoint",
    y       = "Number of bivalent-loci–derived transcripts",
    color   = "Transcription state",
    linetype = "Transcription state"
  )

# Example: show p4 -> proportion; p2 -> number
p4
p2 

# Save metrics
#write.csv(df_metrics, paste0(te, "_bv_metrics.csv"), row.names = FALSE)

df_metrics